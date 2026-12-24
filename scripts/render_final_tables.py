"""Render reports/final/*_test_results.json into Markdown tables (no numbers typed by hand)."""

from __future__ import annotations

import json
from pathlib import Path

SPLITS = ["random_pair", "cold_drug", "scaffold", "cold_protein", "cold_both"]


def main() -> None:
    lines: list[str] = []
    for dataset in ("davis", "kiba"):
        res = json.loads(Path(f"reports/final/{dataset}_test_results.json").read_text())
        rows = list(res["splits"]["random_pair"]["rows"])
        lines += [f"### {dataset.capitalize()}: `{res['primary_metric']}` on pooled test pairs, "
                  "estimate [95 % crossed entity-bootstrap CI]", "",
                  "| row | " + " | ".join(SPLITS) + " |", "|---|" + "---|" * len(SPLITS)]  # fmt: skip
        for row in rows:
            cells = []
            for s in SPLITS:
                v = res["splits"][s]["rows"].get(row)
                cells.append(
                    "" if v is None else "{:.3f} [{:.3f}, {:.3f}]".format(*v["primary_ci"])
                )
            lines.append(f"| {row} | " + " | ".join(cells) + " |")
        lines += ["", f"Pre-specified contrasts, {dataset} (RMSE difference A minus B, negative favours A; "
                  "* = interval excludes 0):", "",
                  "| contrast | " + " | ".join(SPLITS) + " |", "|---|" + "---|" * len(SPLITS)]  # fmt: skip
        names = list(res["splits"]["random_pair"]["contrasts"])
        for name in names:
            cells = []
            for s in SPLITS:
                c = res["splits"][s]["contrasts"].get(name)
                if c is None:
                    cells.append("")
                    continue
                d = c["rmse_a_minus_b"]
                star = " *" if c["interval_excludes_zero"] else ""
                cells.append(f"{d[0]:+.3f} [{d[1]:+.3f}, {d[2]:+.3f}]{star}")
            lines.append(f"| {name} | " + " | ".join(cells) + " |")
        lines += ["", f"Empirical coverage of 90 % split-conformal intervals, {dataset} "
                  "(calibrated on validation; coverage-weighted mean over 5 folds):", "",
                  "| row | " + " | ".join(SPLITS) + " |", "|---|" + "---|" * len(SPLITS)]  # fmt: skip
        for row in rows:
            cells = []
            for s in SPLITS:
                v = res["splits"][s]["rows"].get(row, {}).get("conformal_alpha0.1")
                cells.append(
                    ""
                    if v is None
                    else f"{v['mean_empirical_coverage']:.3f} (±{v['mean_half_width']:.2f})"
                )
            lines.append(f"| {row} | " + " | ".join(cells) + " |")
        lines.append("")
    Path("reports/final/tables.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines[:6]))


if __name__ == "__main__":
    main()
