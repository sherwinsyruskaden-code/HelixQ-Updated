from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from affinitylens.discovery import chemcheck, curate, generate, novelty, rank, targets


def test_clean_sequence_accepts_fasta_and_rejects_bad_input() -> None:
    seq = "MKTAYIAKQRQISFVKSHFSRQ"
    assert targets.clean_sequence(f">sp|X|Y desc\n{seq[:10]}\n{seq[10:]}\n") == seq
    with pytest.raises(targets.SequenceError, match="Unsupported"):
        targets.clean_sequence("MKTAYIAKQRQISFVKSHFSRQ1")
    with pytest.raises(targets.SequenceError, match="Length"):
        targets.clean_sequence("MKT")
    with pytest.raises(targets.SequenceError):
        targets.clean_sequence("   ")


def test_verified_demo_targets_are_internally_consistent() -> None:
    import hashlib

    demos = targets.load_demos()
    assert {d.key for d in demos} >= {
        "covid19_mpro",
        "cancer_egfr",
        "hiv_protease",
        "alzheimers_ache",
    }
    for d in demos:
        assert hashlib.sha256(d.sequence.encode()).hexdigest() == d.sequence_sha256
        assert d.accession and d.organism and d.retrieved and d.source == "UniProtKB"
        assert d.sequence == targets.clean_sequence(d.sequence)
        if d.residues:
            assert d.residues[1] - d.residues[0] + 1 == d.length
    mpro = next(d for d in demos if d.key == "covid19_mpro")
    assert mpro.length == 306 and mpro.sequence.startswith("SGFRKMAFPS")  # nsp5 N-terminus


@pytest.mark.parametrize(
    ("smiles", "status", "text"),
    [
        ("CC(=O)Nc1ccc(O)cc1", "passed", ""),
        ("not a molecule", "failed", "invalid"),
        ("CCC", "failed", "size"),
        ("c1ccccc1[Hg]Cl", "failed", "unsupported element"),
        ("O=C(Nc1ccccc1)C=Cc1ccc(O)c(O)c1", "failed", "PAINS"),
    ],
)
def test_assess_gives_status_and_a_reason(smiles: str, status: str, text: str) -> None:
    r = chemcheck.assess(smiles)
    assert r["feasibility"] == status
    if status == "failed":
        assert text in " ".join(r["fail_reasons"])
    else:
        assert not r["fail_reasons"]


def test_standardise_strips_salts_and_charges() -> None:
    a = chemcheck.standardise("CC(=O)Nc1ccc(O)cc1")
    b = chemcheck.standardise("CC(=O)Nc1ccc(O)cc1.[Na+].[Cl-]")
    assert a is not None and b is not None and a.inchikey == b.inchikey
    c = chemcheck.standardise("CC(=O)[O-]")
    assert c is not None and c.smiles == "CC(=O)O"


def test_curate_keeps_one_value_per_compound_and_counts_exclusions() -> None:
    rec = lambda smi, v, **k: {  # noqa: E731
        "standard_type": "IC50", "canonical_smiles": smi, "pchembl_value": v,
        "molecule_chembl_id": "CHEMBL1", "assay_chembl_id": "A1", "assay_description": "enzyme", **k,
    }  # fmt: skip
    records = [
        rec("CC(=O)Nc1ccc(O)cc1", "6.0"),
        rec("CC(=O)Nc1ccc(O)cc1", "7.0"),
        rec("CC(=O)Nc1ccc(O)cc1", "9.0", data_validity_comment="Outside typical range"),
        rec("nonsense", "5.0"),
        rec("CCOc1ccccc1", "5.5", standard_type="Ki"),
        rec("CCOc1ccccc1", "5.5", assay_description="papain-like protease"),
    ]
    df, rep = curate.curate(records, "IC50", exclude="papain")
    assert len(df) == 1 and df.pact.iloc[0] == pytest.approx(6.5)
    assert df.n_measurements.iloc[0] == 2 and df.spread.iloc[0] == pytest.approx(1.0)
    assert rep["excluded_validity_flag"] == 1 and rep["excluded_invalid_smiles"] == 1
    assert rep["excluded_wrong_type"] == 1 and rep["excluded_assay_not_for_target"] == 1


def test_generation_has_provenance_and_is_deterministic() -> None:
    actives = pd.DataFrame(
        {
            "smiles": [
                "COc1cc2ncnc(Nc3cccc(Cl)c3)c2cc1OC",
                "CC(C)Oc1ccc(cc1)C(=O)Nc1ccc(F)cc1",
                "c1ccc2c(c1)ncn2C(=O)Nc1ccccc1",
            ],
            "pact": [8.0, 7.0, 6.0],
            "chembl_id": ["CHEMBL_A", "CHEMBL_B", "CHEMBL_C"],
        }
    )
    kw = {
        "seed": 3,
        "n_brics": 30,
        "analogue_parents": 3,
        "brics_parents": 3,
        "brics_fragments": 20,
    }
    a, b = generate.generate(actives, **kw), generate.generate(actives, **kw)
    assert len(a) > 10 and a.smiles.tolist() == b.smiles.tolist()
    assert {"candidate_id", "method", "parents", "seed", "settings", "generator"} <= set(a.columns)
    assert any(m.startswith("analogue") for m in a.method)
    known = {chemcheck.standardise(s).inchikey for s in actives.smiles}
    uniq, counts = generate.dedupe_against(a, known)
    assert counts["unique_valid"] == len(uniq) <= counts["generated"]
    assert uniq.inchikey.is_unique


def test_novelty_never_calls_a_search_that_did_not_run_novel() -> None:
    key = chemcheck.standardise("CCOc1ccccc1").inchikey
    ref = novelty.Reference("test set", {key})
    hit = novelty.classify(key, "CCOc1ccccc1", [ref], online=False)
    assert hit["novelty"] == "exact_known" and "test set" in hit["novelty_matches"]
    other = chemcheck.standardise("CCCOc1ccccc1")
    miss = novelty.classify(other.inchikey, other.smiles, [ref], online=False)
    assert miss["novelty"] == "insufficient_evidence"  # only local data were searched
    assert miss["novelty_not_checked"]


def test_novelty_with_all_searches_ok_is_potentially_novel_and_stereo_is_equivalent(
    monkeypatch,
) -> None:
    monkeypatch.setattr(novelty.chembl, "molecule_by_inchikey", lambda k, **kw: None)
    monkeypatch.setattr(novelty.chembl, "molecule_by_connectivity", lambda b, **kw: [])
    monkeypatch.setattr(novelty, "_pubchem", lambda k, s: ("none", None))
    s = chemcheck.standardise("C[C@H](N)c1ccccc1")
    r = novelty.classify(s.inchikey, s.smiles, [novelty.Reference("x", set())])
    assert r["novelty"] == "potentially_novel"
    assert {"x", "ChEMBL", "PubChem"} == set(r["novelty_checked"])
    mirror = chemcheck.standardise("C[C@@H](N)c1ccccc1")
    ref = novelty.Reference("x", {s.inchikey})
    r2 = novelty.classify(mirror.inchikey, mirror.smiles, [ref])
    assert r2["novelty"] == "equivalent_known"
    monkeypatch.setattr(
        novelty.chembl,
        "molecule_by_inchikey",
        lambda k, **kw: {"chembl_id": "CHEMBL25", "name": "ASPIRIN", "max_phase": 4},
    )
    r3 = novelty.classify(s.inchikey, s.smiles, [])
    assert r3["novelty"] == "known_drug" and r3["known_name"] == "ASPIRIN"


def _scored(n: int = 30) -> pd.DataFrame:
    rng = np.random.default_rng(0)
    base = ["c1ccccc1", "c1ccncc1", "C1CCNCC1", "c1ccc2ccccc2c1", "C1CCOC1"]
    return pd.DataFrame(
        {
            "candidate_id": [f"c{i}" for i in range(n)],
            "smiles": [f"{base[i % 5]}.C{'C' * (i // 5)}O" for i in range(n)],
            "pred": rng.uniform(5, 8, n),
            "spread": rng.uniform(0.05, 0.6, n),
            "low": 4.0, "high": 9.0,
            "n_warnings": 0, "warnings": [[] for _ in range(n)],
            "in_domain": True, "sa_score": 3.0,
        }
    )  # fmt: skip


def test_rank_score_penalises_uncertainty_warnings_and_domain() -> None:
    df = _scored(3)
    cfg = rank.RankConfig(kappa=1.0, warn_penalty=0.2, ad_penalty=0.5)
    df.loc[0, ["pred", "spread"]] = [7.0, 0.0]
    df.loc[1, ["pred", "spread"]] = [7.0, 0.5]
    df.loc[2, ["pred", "spread"]] = [7.0, 0.0]
    df.loc[2, "n_warnings"] = 2
    df["in_domain"] = [True, True, False]
    s = rank.score(df, cfg)
    assert s.tolist() == pytest.approx([7.0, 6.5, 7.0 - 0.4 - 0.5])


def test_select_returns_k_distinct_candidates_and_fewer_if_pool_is_small() -> None:
    sel, info = rank.select(_scored(30), rank.RankConfig(k=10, milp_seconds=5))
    assert len(sel) == 10 and sel.candidate_id.is_unique and info["proved_optimal"]
    assert list(sel["rank"]) == list(range(1, 11)) and sel.score.is_monotonic_decreasing
    few, _ = rank.select(_scored(4), rank.RankConfig(k=10, milp_seconds=5))
    assert len(few) == 4  # never padded
    none, _ = rank.select(_scored(0), rank.RankConfig())
    assert none.empty


# ---- structures and the diverse novelty pool (offline) -------------------------------------------


def test_structure_bonds_follow_covalent_distances():
    import numpy as np

    from affinitylens.discovery import structures

    xyz = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [5.0, 0.0, 0.0]])
    assert structures._bonds([6, 6, 6], xyz) == [[0, 1, 1]]


def test_pdb_parser_skips_hydrogens_and_alternate_locations():
    from affinitylens.discovery import structures

    line = "{:<6}{:>5} {:<4}{}{:>3} {}{:>4}    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          {:>2}"
    rows = [
        line.format("ATOM", 1, "CA", " ", "GLY", "A", 1, 1.0, 2.0, 3.0, "C"),
        line.format("ATOM", 2, "H", " ", "GLY", "A", 1, 1.0, 2.0, 3.0, "H"),
        line.format("ATOM", 3, "CB", "B", "ALA", "A", 2, 1.0, 2.0, 3.0, "C"),
        line.format("HETATM", 4, "O1", " ", "LIG", "A", 9, 4.0, 5.0, 6.0, "O"),
    ]
    atoms, het = structures._parse("\n".join(rows))
    assert [a["name"] for a in atoms] == ["CA"]
    assert het[0]["res"] == "LIG" and het[0]["z"] == 8


def test_every_demo_has_a_registered_reference_structure():
    from affinitylens.discovery import structures, targets

    assert {t.key for t in targets.load_demos()} <= set(structures.REFERENCE_PDB)


def test_diverse_head_does_not_let_one_series_fill_the_pool():
    import pandas as pd

    from affinitylens.discovery import pipeline

    smiles = ["c1ccccc1CC", "c1ccccc1CCC", "c1ccccc1CCCC", "CC(=O)NC1CCCCC1O", "OC1CCCC1N"]
    df = pd.DataFrame({"smiles": smiles})
    kept = pipeline._diverse_head(df, 3, max_sim=0.5)
    assert len(kept) <= 3
    assert not {"c1ccccc1CC", "c1ccccc1CCC"} <= set(kept.smiles)  # near-copies are not both kept


def test_stereo_variants_are_deduplicated():
    import pandas as pd

    from affinitylens.discovery import generate

    df = pd.DataFrame(
        {
            "smiles": ["C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", "CC(N)C(=O)O"],
            "method": ["a", "b", "c"],
        }
    )
    out, counts = generate.dedupe_against(df, set())
    assert len(out) == 1 and counts["duplicate"] == 2


# ---- accounts, protein profile and identification (offline) ---------------------------------------


def test_accounts_hash_passwords_and_reject_bad_input(tmp_path):
    from affinitylens.ui import auth

    db = tmp_path / "u.db"
    assert auth.sign_up("a@b.co", "Ann", "longenough", db) == "Ann"
    assert auth.sign_in("A@b.co", "longenough", db) == "Ann"
    assert auth.sign_in("a@b.co", "wrong-password", db) is None
    assert auth.sign_in("nobody@b.co", "longenough", db) is None
    with pytest.raises(ValueError, match="already exists"):
        auth.sign_up("a@b.co", "Ann", "longenough", db)
    with pytest.raises(ValueError, match="valid"):
        auth.sign_up("nope", "x", "longenough", db)
    with pytest.raises(ValueError, match="8"):
        auth.sign_up("c@d.co", "x", "short", db)
    assert b"longenough" not in db.read_bytes()


def test_demo_account_is_created_once(tmp_path):
    from affinitylens.ui import auth

    db = tmp_path / "u.db"
    auth.ensure_demo(db)
    auth.ensure_demo(db)
    assert auth.sign_in(auth.DEMO_EMAIL, auth.DEMO_PASSWORD, db) == auth.DEMO_NAME


def test_protein_profile_values_are_sensible():
    from affinitylens.discovery import protein, targets

    mpro = next(t for t in targets.load_demos() if t.key == "covid19_mpro")
    p = protein.profile(mpro.sequence)
    assert p["length"] == 306
    assert 32 < p["mass_kda"] < 35  # Mpro is about 33.8 kDa
    assert 4 < p["pi"] < 9
    assert abs(sum(p["groups"].values()) - 100) < 0.5


def test_identify_rejects_junk_and_short_sequences():
    from affinitylens.discovery import resolve

    assert resolve.identify("hello world 123").problem
    assert resolve.identify("MKT").problem


def test_domain_aware_intervals_use_their_own_width_and_old_models_fall_back() -> None:
    import numpy as np

    from affinitylens.discovery.targetmodel import TargetModel

    m = TargetModel([], [], np.array([]), {"conformal_half_width_90": 1.0})
    assert list(m.half_widths(np.array([True, False]))) == [1.0, 1.0]  # validated before the split
    m.metrics |= {
        "conformal_half_width_90_in_domain": 0.8,
        "conformal_half_width_90_out_of_domain": 1.6,
    }
    assert list(m.half_widths(np.array([True, False]))) == [0.8, 1.6]


def test_novelty_order_reserves_a_share_for_brics(monkeypatch) -> None:
    import pandas as pd

    from affinitylens.discovery import pipeline

    smi = ["C" * i + "O" for i in range(1, 41)] + ["c1ccccc1" + "C" * i + "N" for i in range(1, 41)]
    cand = pd.DataFrame(
        {"smiles": smi, "method": ["analogue: x"] * 40 + ["BRICS recombination"] * 40}
    )
    monkeypatch.setattr(pipeline, "_diverse_head", lambda c, n, **kw: c.head(n))
    order = pipeline._mixed_head(cand, 20, 0.2)
    share = order.method.str.startswith("BRICS").mean()
    assert len(order) == 20 and 0.1 <= share <= 0.3
    assert order.index.is_unique  # original row labels are kept for the join
    none = pipeline._mixed_head(cand[cand.method.str.startswith("analogue")], 10, 0.2)
    assert len(none) == 10
