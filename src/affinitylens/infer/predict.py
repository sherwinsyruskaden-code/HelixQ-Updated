"""Score a (SMILES, protein sequence) pair with the registry-selected five-fold ensemble.

Only real checkpoints are used. The ensemble mean is the prediction; the spread across the five
fold models is shown as *disagreement*, which is not a calibrated uncertainty. The calibrated-ish
interval is the split-conformal half-width measured on the sealed test folds for the matching
regime, an empirical average and not a per-pair guarantee.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from affinitylens.features import drug as drug_features
from affinitylens.features import protein as protein_features
from affinitylens.features.store import PairFeatures
from affinitylens.models import MODEL_FAMILIES, TaskData

MAX_SMILES = 400
MAX_SEQUENCE = 5000
_VALID = set("ACDEFGHIKLMNPQRSTVWYXBZUO")


class QueryError(ValueError):
    """The user's input cannot be scored; the message is safe to show."""


def regime_for(drug_known: bool, protein_known: bool) -> str:
    """The evaluation design whose generalisation question matches the query."""
    if drug_known and protein_known:
        return "random_pair"
    if protein_known:
        return "cold_drug"
    if drug_known:
        return "cold_protein"
    return "cold_both"


def clean_inputs(smiles: str, sequence: str) -> tuple[str, str]:
    smiles, sequence = smiles.strip(), "".join(sequence.split()).upper()
    if not smiles or len(smiles) > MAX_SMILES:
        raise QueryError(f"SMILES must be 1-{MAX_SMILES} characters")
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        raise QueryError("RDKit cannot parse this SMILES")
    if not sequence or len(sequence) > MAX_SEQUENCE:
        raise QueryError(f"protein sequence must be 1-{MAX_SEQUENCE} residues")
    bad = sorted(set(sequence) - _VALID)
    if bad:
        raise QueryError(f"unsupported residue letters: {''.join(bad)}")
    return Chem.MolToSmiles(mol), sequence


@dataclass(frozen=True, slots=True)
class Prediction:
    value: float
    low: float
    high: float
    disagreement: float
    members: list[float]
    row: str
    design: str
    test_primary_ci: list[float]
    coverage: float


class Predictor:
    def __init__(self, registry: dict, runs_dir: Path, dataset: str, esm_loader=None) -> None:
        self.registry, self.runs_dir, self.dataset = registry, runs_dir, dataset
        self._esm_loader = esm_loader
        self._models: dict[str, list] = {}

    def _ensemble(self, design: str):
        entry = self.registry[self.dataset][design]
        if design not in self._models:
            cls = MODEL_FAMILIES[_family_of(entry["row"])]
            self._models[design] = [cls.load(self.runs_dir / p) for p in entry["checkpoints"]]
        return entry, self._models[design]

    def _protein_vector(self, sequence: str, uses_esm: bool) -> np.ndarray:
        if uses_esm:
            from affinitylens.features import esm

            return esm.esm2_embeddings([sequence], esm.SPECS["esm2_35m"])[0]
        return protein_features.sequence_features([sequence])[0]

    def predict(self, smiles: str, sequence: str, *, drug_known: bool, protein_known: bool):
        smiles, sequence = clean_inputs(smiles, sequence)
        design = regime_for(drug_known, protein_known)
        if design not in self.registry[self.dataset]:
            raise QueryError(f"no trained model for the {design} regime")
        entry, models = self._ensemble(design)
        drug_vec = np.hstack(
            [drug_features.morgan_counts([smiles])[0], drug_features.rdkit_descriptors([smiles])[0]]
        )
        protein_vec = self._protein_vector(sequence, entry["row"].endswith("_esm"))
        frame = pd.DataFrame({"drug_id": ["q"], "protein_id": ["q"], "pkd": [0.0]})
        features = PairFeatures(frame, ["q"], ["q"], [drug_vec[None, :]], [protein_vec[None, :]])
        task = TaskData(frame, features, "pkd")
        members = [float(m.predict(task, np.array([0]))[0]) for m in models]
        value, half = float(np.mean(members)), entry["conformal_half_width_90"]
        return Prediction(
            value, value - half, value + half, float(np.std(members)), members,
            entry["row"], design, entry["test_primary_ci"],
            entry["conformal_empirical_coverage_90"],
        )  # fmt: skip

    def scorers(self, smiles: str, sequence: str, *, drug_known: bool, protein_known: bool):
        """Ensemble-mean scoring callables for occlusion, plus the context they use.

        Returns ``(info, drug_vec, protein_vec, score_features, score_sequences)``. Nothing here
        changes the models; it only evaluates them on modified inputs.
        """
        smiles, sequence = clean_inputs(smiles, sequence)
        design = regime_for(drug_known, protein_known)
        if design not in self.registry[self.dataset]:
            raise QueryError(f"no trained model for the {design} regime")
        entry, models = self._ensemble(design)
        uses_esm = entry["row"].endswith("_esm")
        drug_vec = np.hstack(
            [drug_features.morgan_counts([smiles])[0], drug_features.rdkit_descriptors([smiles])[0]]
        )
        protein_vec = self._protein_vector(sequence, uses_esm)

        def score_features(drug_mat: np.ndarray, prot_mat: np.ndarray) -> np.ndarray:
            n = len(drug_mat)
            frame = pd.DataFrame(
                {
                    "drug_id": [f"v{i}" for i in range(n)],
                    "protein_id": [f"p{i}" for i in range(n)],
                    "pkd": 0.0,
                }
            )
            feats = PairFeatures(frame, list(frame.drug_id), list(frame.protein_id),
                                 [drug_mat], [prot_mat])  # fmt: skip
            task = TaskData(frame, feats, "pkd")
            idx = np.arange(n)
            return np.mean([m.predict(task, idx) for m in models], axis=0)

        def score_sequences(seqs) -> np.ndarray:
            prot = np.vstack([self._protein_vector(q, uses_esm) for q in seqs])
            return score_features(np.repeat(drug_vec[None, :], len(prot), axis=0), prot)

        info = {"row": entry["row"], "design": design, "uses_esm": uses_esm}
        return info, drug_vec, protein_vec, score_features, score_sequences

    def predict_many(
        self,
        smiles: list[str],
        sequence: str,
        *,
        drug_known: list[bool],
        protein_known: bool,
    ) -> tuple[pd.DataFrame, dict[int, str]]:
        """Score many candidate drugs against one protein.

        Returns ``(table, errors)``: ``table`` has one row per scorable input (``position`` is the
        index in ``smiles``), ``errors`` maps the position of each rejected input to a message. The
        protein is embedded once. Each candidate uses the model of its own regime.
        """
        if len(smiles) != len(drug_known):
            raise QueryError("drug_known must have one entry per SMILES")
        cleaned: dict[int, str] = {}
        errors: dict[int, str] = {}
        sequence_clean = ""
        for pos, smi in enumerate(smiles):
            try:
                cleaned[pos], sequence_clean = clean_inputs(smi, sequence)
            except QueryError as exc:
                if "protein" in str(exc) or "residue" in str(exc):
                    raise  # a bad protein invalidates the whole request
                errors[pos] = str(exc)
        rows = []
        for known in (True, False):
            group = [p for p in cleaned if bool(drug_known[p]) == known]
            if not group:
                continue
            design = regime_for(known, protein_known)
            if design not in self.registry[self.dataset]:
                raise QueryError(f"no trained model for the {design} regime")
            entry, models = self._ensemble(design)
            smi_group = [cleaned[p] for p in group]
            drug_vec = np.hstack(
                [drug_features.morgan_counts(smi_group), drug_features.rdkit_descriptors(smi_group)]
            )
            protein_vec = self._protein_vector(sequence_clean, entry["row"].endswith("_esm"))
            frame = pd.DataFrame(
                {"drug_id": [f"c{p}" for p in group], "protein_id": "q", "pkd": 0.0}
            )
            feats = PairFeatures(
                frame, [f"c{p}" for p in group], ["q"], [drug_vec], [protein_vec[None, :]]
            )
            task = TaskData(frame, feats, "pkd")
            idx = np.arange(len(group))
            members = np.vstack([m.predict(task, idx) for m in models])  # (5, n)
            half = entry["conformal_half_width_90"]
            for j, p in enumerate(group):
                value = float(members[:, j].mean())
                rows.append(
                    {
                        "position": p,
                        "smiles": cleaned[p],
                        "predicted": value,
                        "low": value - half,
                        "high": value + half,
                        "disagreement": float(members[:, j].std()),
                        "regime": design,
                        "model": entry["row"],
                    }
                )
        table = pd.DataFrame(rows).sort_values("position").reset_index(drop=True)
        return table, errors


def _family_of(row: str) -> str:
    base = row.removesuffix("_esm")
    return {"xgb": "xgboost"}.get(base, base)


def known_entities(drugs: pd.DataFrame, proteins: pd.DataFrame) -> tuple[set[str], set[str]]:
    """InChIKey connectivity blocks and exact sequences present in the prepared dataset."""
    return set(drugs["inchikey_block1"]), set(proteins["sequence"])


def drug_block(smiles: str) -> str:
    """First 14 characters of the InChIKey: the connectivity layer used to group drugs."""
    from rdkit import Chem

    return Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)).split("-")[0]
