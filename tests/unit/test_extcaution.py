"""The independent-check line shown beside predictions must surface weak or failed evidence."""

from __future__ import annotations

import base64
import json
import shutil
import subprocess
from pathlib import Path

import pytest

MODULE = Path(__file__).resolve().parents[2] / "frontend/app/js/extcaution.js"
NODE = shutil.which("node") or shutil.which("node.exe")
pytestmark = pytest.mark.skipif(NODE is None, reason="node is not installed")


def _render(report: dict) -> dict | None:
    url = "data:text/javascript;base64," + base64.b64encode(MODULE.read_bytes()).decode()
    script = (
        f"const {{extCautionText}} = await import({json.dumps(url)});"
        f"console.log(JSON.stringify(extCautionText({json.dumps(report)})));"
    )
    out = subprocess.run(
        [NODE, "--input-type=module", "-e", script],
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    return json.loads(out.stdout)


def _rep(status, label, **m):
    base = {
        "spearman": 0.5,
        "rmse": 1.0,
        "r2": 0.3,
        "interval_coverage": 0.85,
        "baseline_train_mean": {"rmse": 1.5},
    }
    return {"status": status, "label": label, "n": 100, "metrics": {**base, **m}}


def test_ache_weak_evidence_is_flagged_with_negative_r2_and_coverage():
    r = _render(
        _rep(
            "independently_validated",
            "Independently validated",
            spearman=0.49,
            rmse=1.8,
            r2=-0.67,
            interval_coverage=0.56,
        )
    )
    assert r["bad"] is True
    for text in (
        "Weak independent evidence",
        "R² is negative (-0.67)",
        "covered only 56 %",
        "exploratory",
    ):
        assert text in r["html"]


def test_egfr_failed_external_is_labelled_exploratory():
    r = _render(
        _rep(
            "failed_external",
            "Failed independent check",
            spearman=0.21,
            r2=-0.24,
            interval_coverage=0.52,
        )
    )
    assert r["bad"] is True
    assert "Exploratory only" in r["html"] and "not independently validated" in r["html"]


def test_good_independent_result_has_no_caution():
    r = _render(_rep("independently_validated", "Independently validated"))
    assert r["bad"] is False
    assert "Caution" not in r["html"] and "Weak" not in r["html"]


def test_no_metrics_means_no_line():
    assert _render({"status": "not_externally_validated", "label": "x"}) is None
