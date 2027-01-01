"""Target support: can this protein receive a validated prediction, and why or why not?

The discovery model is a per-target, ligand-based XGBoost ensemble. A protein sequence only
*identifies* the target (and so selects which model to load); it is not an input to the model.
Accepting a sequence therefore says nothing about prediction quality. Support is decided from the
target's own measured data and its recorded validation, using fixed criteria:

* ``validated``: identity confirmed, enough curated measurements of one assay type, and the
  scaffold-grouped validation passed the pre-set rule
  (see ``targetmodel.cross_validate``).
* ``unvalidated``: the data may suffice, but validation has not been run, or it did not meet the
  rule. Predictions are exploratory.
* ``insufficient_data``: fewer than ``MIN_COMPOUNDS`` curated measurements.
* ``no_model``: no measured data source (no ChEMBL target) is linked to this protein.
* ``unresolved``: the protein could not be identified.

Nothing here trains a model or contacts a service; it reads files already on disk.
"""

from __future__ import annotations

import json
from typing import Any

from affinitylens.discovery import eligibility
from affinitylens.discovery.sources import ROOT
from affinitylens.discovery.targets import Target

DATA = ROOT / "data" / "processed" / "targets"
MODELS = ROOT / "runs" / "targets"
MIN_COMPOUNDS = eligibility.MIN_COMPOUNDS
MIN_SCAFFOLD_GROUPS = eligibility.MIN_SCAFFOLD_GROUPS
MAX_REPLICATE_DISAGREEMENT = 0.25  # above this a caution is shown; it does not gate validation

CRITERIA = (
    f"At least {MIN_COMPOUNDS} curated compounds of a single assay type; at least "
    f"{MIN_SCAFFOLD_GROUPS} scaffold groups; a model trained on the current data; scaffold-grouped "
    "5-fold validation whose lower 95 % Spearman bound is at least 0.30 and whose RMSE beats the "
    "train-mean baseline with a paired interval excluding zero. Replicate disagreement above "
    f"{MAX_REPLICATE_DISAGREEMENT:.0%} is shown as a caution and does not change the tier, because "
    "held-out validation is the test of the model itself."
)

LABELS = {
    "validated": "Validated model",
    "unvalidated": "Exploratory only",
    "insufficient_data": "Not enough measured data",
    "no_model": "No model available",
    "unresolved": "Target not identified",
}


def _read(path) -> dict[str, Any] | None:
    try:
        return json.loads(path.read_text(encoding="utf8"))
    except (OSError, json.JSONDecodeError):
        return None


def _check(name: str, ok: bool | None, detail: str, warn: bool = False) -> dict[str, Any]:
    return {"check": name, "ok": ok, "detail": detail, "warn": warn}


def _state(tier: str, extra: dict[str, Any]) -> str:
    """The lifecycle state shown to the user (see :data:`eligibility.STATES`)."""
    if tier == "validated":
        return "validated"
    if tier == "insufficient_data":
        return "insufficient_data"
    if tier in ("no_model", "unresolved"):
        return "unavailable"
    return (
        "exploratory" if extra.get("data_ready") and extra.get("trained") else "dataset_preparation"
    )


def _result(tier: str, summary: str, checks: list[dict[str, Any]], **extra: Any) -> dict[str, Any]:
    return {
        "tier": tier, "state": _state(tier, extra), "label": LABELS[tier], "summary": summary,
        "checks": checks,
        "predictions_ok": tier == "validated", "can_run": tier in {"validated", "unvalidated"},
        "criteria": CRITERIA, **extra,
    }  # fmt: skip


def _assess(target: Target | None, problem: str | None = None) -> dict[str, Any]:
    if target is None:
        return _result("unresolved", problem or "The protein could not be identified.", [])
    checks = [
        _check("Identity", True, f"{target.name} ({target.accession or 'no accession'})"),
    ]
    report = _read(DATA / f"{target.key}.report.json")
    if report is None:
        if not target.chembl_target:
            checks.append(_check("Measured data source", False, "No ChEMBL target is linked."))
            return _result(
                "no_model",
                "No measured activity data is linked to this protein, so no model can be built.",
                checks,
            )
        checks.append(
            _check("Measured data", None, f"ChEMBL {target.chembl_target}: not downloaded yet.")
        )
        return _result(
            "unvalidated",
            "Measured data has to be downloaded and a model trained and checked first. Until "
            "that finishes, nothing about this target is validated.",
            checks,
            data_ready=False,
        )

    n = int(report.get("compounds", 0))
    unit = "p" + str(report.get("measurement", "Activity"))
    try:
        import pandas as pd

        elig = report.get("eligibility") or eligibility.assess(
            report.get("quality")
            or eligibility.quality(pd.read_parquet(DATA / f"{target.key}.parquet"), report),
            report.get("measurement"),
        )
    except (OSError, ValueError):
        elig = {"eligible": n >= MIN_COMPOUNDS, "tests": [], "reasons": [], "failed": []}
    dataset = {
        k: report.get(k) for k in (
            "dataset_sha256", "retrieved_at", "chembl_release", "measurement",
            "endpoint_definition", "records_raw", "records_retained", "compounds", "quality",
        )
    }  # fmt: skip
    checks.append(
        _check(
            "Measured data",
            n >= MIN_COMPOUNDS,
            f"{n} curated compounds, {report.get('measurement')} values converted to {unit}.",
        )
    )
    for t in elig.get("tests", []):
        if t["test"] != "compounds":
            checks.append(_check(t["rule"].capitalize(), t["ok"], t["rule"]))
    rep, bad = (
        report.get("compounds_with_replicates", 0),
        report.get("compounds_replicates_disagree_over_1_log", 0),
    )
    share = (bad / rep) if rep else 0.0
    checks.append(
        _check(
            "Replicate agreement",
            True,
            f"{bad} of {rep} replicated compounds differ by more than 1 log unit ({share:.0%})."
            + (
                " Assays for this protein disagree often (for example different protein variants "
                "or conditions), which caps how accurate any model can be."
                if share > MAX_REPLICATE_DISAGREEMENT
                else ""
            ),
            warn=share > MAX_REPLICATE_DISAGREEMENT,
        )
    )
    if not elig["eligible"]:
        return _result(
            "insufficient_data",
            f"The measured data ({n} compounds) cannot support a model that can be checked: "
            + " ".join(elig["reasons"]),
            checks,
            n_compounds=n,
            unit=unit,
            dataset=dataset,
        )

    metrics = _read(MODELS / target.key / "metrics.json")
    if metrics is None:
        checks.append(_check("Validation", None, "No model has been trained for this target yet."))
        return _result(
            "unvalidated",
            "Enough data exists, but the model has not been trained and checked yet.",
            checks,
            n_compounds=n,
            unit=unit,
            data_ready=True,
            dataset=dataset,
        )
    meta = metrics.get("meta") or {}
    trained_on = meta.get("n_compounds")
    prov = meta.get("provenance") or {}
    want = report.get("dataset_sha256")
    same = (
        (prov.get("data_sha256") == want)
        if (want and prov.get("data_sha256"))
        else (trained_on in (None, n))
    )
    checks.append(
        _check(
            "Model matches the data",
            same,
            f"Trained on {trained_on} compounds"
            + (f" (dataset {prov['data_sha256'][:10]})" if prov.get("data_sha256") else "")
            + f"; the curated data now has {n}.",
        )
    )
    model = {
        "trained_at": prov.get("trained_at") or prov.get("recorded_at"),
        "recorded_after_training": prov.get("recorded_after_training"),
        "versions": prov.get("versions"), "code_commit": prov.get("code_commit"),
        "seed": prov.get("seed"), "n_members": prov.get("n_members"),
        "data_sha256": prov.get("data_sha256"),
        **{k: metrics.get(k) for k in (
            "status", "spearman", "spearman_ci", "rmse", "mae", "r2", "pearson",
            "rmse_train_mean_baseline", "rmse_nearest_neighbour_baseline",
            "mae_nearest_neighbour_baseline", "beats_nearest_neighbour",
            "performance_by_similarity", "interval_coverage_pooled", "share_out_of_domain",
            "spread_vs_error_spearman",
        )},
    }  # fmt: skip
    groups = int(metrics.get("n_scaffold_groups", 0))
    checks.append(
        _check("Scaffold groups", groups >= MIN_SCAFFOLD_GROUPS, f"{groups} distinct scaffolds.")
    )
    ci = metrics.get("spearman_ci") or [float("nan")] * 2
    checks.append(
        _check(
            "Scaffold-grouped validation",
            metrics.get("status") == "validated",
            f"Spearman {metrics.get('spearman', float('nan')):.2f} "
            f"(95 % interval {ci[0]:.2f} to {ci[1]:.2f}); {metrics.get('status')}.",
        )
    )
    ok = all(c["ok"] for c in checks if c["ok"] is not None)
    if ok:
        return _result(
            "validated",
            f"A model trained on {n} measured compounds passed the validation rule on held-out "
            "scaffolds. It predicts from chemical structure only.",
            checks,
            n_compounds=n,
            unit=unit,
            data_ready=True,
            trained=True,
            dataset=dataset,
            model=model,
        )
    failed = "; ".join(c["check"] for c in checks if c["ok"] is False)
    return _result(
        "unvalidated",
        f"The model did not meet every validation criterion ({failed}), so predictions are "
        "exploratory.",
        checks,
        n_compounds=n,
        unit=unit,
        data_ready=True,
        trained=True,
        dataset=dataset,
        model=model,
    )


BASIS_LABELS = {
    "exact_target": "Exact target",
    "variant_specific": "Variant-specific",
    "homology_assisted": "Homology-assisted",
    "unsupported": "Unsupported",
}


def assess(target: Target | None, problem: str | None = None) -> dict[str, Any]:
    """Support tier plus the *evidence basis*, so a variant never looks like its reference.

    * exact target: the sequence is the target's own; a validated tier is earned by its own data.
    * homology assisted: a close variant using the reference protein's measurements. It can pass
      the same statistical checks, but is never reported as validated for the variant.
    * unsupported: no usable model.
    """
    r = _assess(target, problem)
    ident = (target.identification if target else None) or {}
    basis = ident.get("basis") or "exact_target"
    if r["tier"] in ("insufficient_data", "no_model", "unresolved"):
        basis = "unsupported"
    if basis == "homology_assisted":
        ref = ident.get("reference_accession", "the reference protein")
        r["variant"] = {
            k: ident.get(k)
            for k in (
                "reference_accession",
                "identity",
                "coverage",
                "evalue",
                "changes",
                "site_check",
            )
        }
        r["checks"].insert(
            1,
            _check(
                "Evidence basis",
                None,
                f"Your sequence is a variant of {ref}. Its measurements are borrowed; binding may differ.",
                warn=True,
            ),
        )
        if r["tier"] in ("validated", "unvalidated"):
            passed = r["tier"] == "validated"
            r |= {
                "tier": "unvalidated", "state": "exploratory" if r.get("trained") else r["state"],
                "label": "Homology-assisted exploratory", "predictions_ok": False,
                "summary": (
                    "This model uses measurements for the reference protein "
                    f"{ref}. "
                    + ("It passed the statistical checks on that borrowed data, but those checks "
                       "do not describe your variant, so it is never counted as validated. " if passed else "")
                    + "Predictions are exploratory."
                ),
            }  # fmt: skip
    r["basis"] = basis
    r["basis_label"] = (
        "Exact-target validated" if basis == "exact_target" and r["tier"] == "validated"
        else "Exact target, exploratory" if basis == "exact_target" and r["tier"] == "unvalidated"
        else "Homology-assisted exploratory" if basis == "homology_assisted"
        else "Unsupported"
    )  # fmt: skip
    return r
