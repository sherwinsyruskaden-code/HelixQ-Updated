"""Entity resolution: sequence groups, MMseqs2 clusters, InChIKey blocks and scaffolds."""

from __future__ import annotations

import shutil

import pandas as pd
import pytest

from affinitylens.data.entities import (
    ACYCLIC_SCAFFOLD_PREFIX,
    UNPARSEABLE,
    drug_entities,
    entity_summary,
    sequence_groups,
)

needs_mmseqs = pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs2 not installed")


def _drugs(*smiles: str) -> pd.DataFrame:
    return pd.DataFrame(
        {"drug_id": [f"d{i}" for i in range(len(smiles))], "smiles_canonical": list(smiles)}
    )


def test_sequence_groups_merge_identical_sequences_under_the_smallest_id() -> None:
    proteins = pd.DataFrame({"protein_id": ["B", "A", "C"], "sequence": ["MKV", "MKV", "MGG"]})
    groups = sequence_groups(proteins)
    assert list(groups) == ["A", "A", "C"]


def test_sequence_groups_do_not_depend_on_row_order() -> None:
    rows = [("X", "MKV"), ("Y", "MKV"), ("Z", "AAA")]
    forward = pd.DataFrame(rows, columns=["protein_id", "sequence"])
    backward = forward.iloc[::-1].reset_index(drop=True)
    assert dict(zip(forward["protein_id"], sequence_groups(forward), strict=True)) == dict(
        zip(backward["protein_id"], sequence_groups(backward), strict=True)
    )


def test_enantiomers_share_a_connectivity_block_but_not_a_full_inchikey() -> None:
    table = drug_entities(_drugs("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"))
    assert table["inchikey"].nunique() == 2
    assert table["inchikey_block1"].nunique() == 1


def test_stereoisomers_share_a_scaffold_group() -> None:
    # Regression: an isomeric scaffold SMILES differs between enantiomers whose stereocentre lies
    # inside the ring system, which would let a scaffold split separate them.
    table = drug_entities(_drugs("O=C(c1ccccc1)N1CCC[C@H]1C1CC1", "O=C(c1ccccc1)N1CCC[C@@H]1C1CC1"))
    assert table["inchikey_block1"].nunique() == 1
    assert table["scaffold"].nunique() == 1


def test_acyclic_molecules_get_singleton_scaffold_groups() -> None:
    table = drug_entities(_drugs("CCO", "CCN", "CCC"))
    assert table["is_acyclic"].all()
    assert table["scaffold"].str.startswith(ACYCLIC_SCAFFOLD_PREFIX).all()
    assert table["scaffold"].nunique() == 3  # never one shared "empty scaffold" bucket


def test_distinct_ring_molecules_with_the_same_scaffold_share_a_group() -> None:
    table = drug_entities(_drugs("Cc1ccccc1", "CCc1ccccc1"))
    assert table["scaffold"].nunique() == 1
    assert not table["is_acyclic"].any()


def test_unparseable_smiles_are_kept_and_counted_not_dropped() -> None:
    table = drug_entities(_drugs("CCO", "this is not smiles"))
    assert len(table) == 2
    assert table.loc[1, "inchikey"] == UNPARSEABLE


def test_entity_summary_counts_connectivity_groups_with_stereoisomers() -> None:
    drugs = drug_entities(
        _drugs("C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", "CCO", "O=C(c1ccccc1)N1CCC[C@H]1C1CC1")
    )
    proteins = pd.DataFrame(
        {
            "protein_id": ["A", "B"],
            "sequence_group": ["A", "A"],
            "cluster_id": ["A", "A"],
            "sequence_length": [3, 3],
        }
    )
    summary = entity_summary(drugs, proteins)
    # A count, not a boolean: exactly one connectivity group holds two stereoisomers.
    assert summary["drugs"]["n_connectivity_groups_with_stereoisomers"] == 1
    assert summary["drugs"]["n_acyclic"] == 3  # both alanines and ethanol
    assert summary["proteins"]["n_sequence_groups"] == 1


@needs_mmseqs
def test_mmseqs_clusters_identical_sequences_together_and_separates_unrelated_ones() -> None:
    from affinitylens.data.entities import cluster_sequences

    kinase_like = "MSGGHQLQLAALWPWLLMATLQAGFGRTGLVLAAAVEGPSSEDPIQCLNGLRMSTMGSRKPDLHHGAWNSLA"
    unrelated = "WWWWYYYYFFFFHHHHKKKKRRRRDDDDEEEENNNNQQQQCCCCPPPPGGGGAAAAVVVVLLLLIIIIMMMMTTTTSSSS"
    proteins = pd.DataFrame(
        {
            "protein_id": ["P1", "P1_mutant", "P2"],
            "sequence": [kinase_like, kinase_like, unrelated],
        }
    )
    result = cluster_sequences(proteins, min_seq_id=0.4, coverage=0.8)
    assert result.representative_of["P1"] == result.representative_of["P1_mutant"]
    assert result.representative_of["P1"] != result.representative_of["P2"]
    assert result.n_clusters == 2
    assert result.mmseqs_version


@needs_mmseqs
def test_mmseqs_clustering_is_deterministic_across_runs() -> None:
    from affinitylens.data.entities import cluster_sequences

    base = "MSGGHQLQLAALWPWLLMATLQAGFGRTGLVLAAAVEGPSSEDPIQCLNGLRMSTMGSRKPDLHHGAWNSLA"
    proteins = pd.DataFrame(
        {
            "protein_id": ["A", "B", "C", "D"],
            "sequence": [
                base,
                base[:-5] + "GGGGG",
                "KKKKRRRRDDDDEEEENNNNQQQQCCCCPPPPGGGG" * 2,
                base,
            ],
        }
    )
    first = cluster_sequences(proteins, min_seq_id=0.4, coverage=0.8)
    second = cluster_sequences(proteins, min_seq_id=0.4, coverage=0.8)
    assert dict(first.representative_of) == dict(second.representative_of)
