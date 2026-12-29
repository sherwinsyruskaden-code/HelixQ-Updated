"""Results: the ranked shortlist, candidate detail, comparison, known compounds and exclusions."""

import json
from html import escape

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from affinitylens.discovery import chemcheck, evidence, structures
from affinitylens.optimize import tanimoto_matrix
from affinitylens.ui import charts, chem, discovery_ui, proteinviewer, theme, viewer

theme.apply()
res = st.session_state.get("discovery")
if res is None:
    theme.header("Results", "Run a discovery first; the shortlist appears here.")
    theme.page_link("views/discover.py", label="Go to Discover")
    st.stop()
if res.stopped_at:
    theme.header("Results", f"{res.target.name}")
    theme.callout("limit", f"The run stopped at '{res.stopped_at}': {res.message}")
    st.stop()

unit = res.unit
measurement = unit[1:] if unit.startswith("p") else unit
sl, cands = res.shortlist, res.candidates
theme.header(
    "Results", f"{res.target.disease.split(' (')[0] or 'Custom target'}: {res.target.name}"
)


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


gen = res.stages[3]
discovery_ui.funnel(
    [
        ("compounds made", gen.get("generated", 0)),
        ("valid and unique", gen.get("unique_valid", 0)),
        ("passed structure checks", len(cands)),
        ("searched for novelty", int((cands.novelty != "not_checked").sum())),
        ("not found in databases", int((cands.novelty == "potentially_novel").sum())),
        ("shortlisted", len(sl)),
    ]
)
if res.message:
    theme.callout("note", res.message)
label, kind, explain = discovery_ui.model_quality(res.model_metrics)
st.markdown(
    f"**Prediction model for this target:** {theme.chip(label, kind)} &nbsp; {escape(explain)}",
    unsafe_allow_html=True,
)
theme.callout(
    "caution",
    "Potency values are model estimates, not measurements. \u201cNot found\u201d means not found in "
    "the databases listed for each compound, not that the compound is new to science. The 3D "
    "shapes are computed conformers of the molecule alone, not binding poses.",
)

tab_list, tab_cmp, tab_known, tab_rej, tab_tgt, tab_exp, tab_how = st.tabs(
    [
        "Shortlist",
        "Compare",
        "Known compounds",
        "Excluded and why",
        "Target structure",
        "Export",
        "How this was chosen",
    ]
)

if sl.empty:
    with tab_list:
        theme.callout(
            "limit",
            "No candidate passed every filter. Nothing is shown rather than padding the list. "
            "See 'Excluded and why' for the reasons, and the Known compounds tab for references.",
        )
else:
    ids = sl.candidate_id.tolist()
    if st.session_state.get("inspect") not in ids:
        st.session_state["inspect"] = ids[0]

    with tab_list:
        left, right = st.columns([5, 6], gap="large")
        with left:
            for row in sl.itertuples():
                a, b = st.columns([6, 1.2], vertical_alignment="center")
                a.markdown(discovery_ui.candidate_row(row, unit), unsafe_allow_html=True)
                chosen = row.candidate_id == st.session_state["inspect"]
                if b.button(
                    "Viewing" if chosen else "Inspect",
                    key=f"ins_{row.candidate_id}",
                    disabled=chosen,
                ):
                    st.session_state["inspect"] = row.candidate_id
                    st.rerun()
        with right:
            c = sl[sl.candidate_id == st.session_state["inspect"]].iloc[0]
            st.markdown(f"#### Rank {c['rank']}: {c.candidate_id}")
            t2d, t3d = st.tabs(["2D structure", "3D shape"])
            with t2d:
                uri = chem.svg_data_uri(chem.depiction_svg(c.smiles, (520, 340)))
                st.markdown(
                    f'<img src="{uri}" style="width:100%;max-width:520px">', unsafe_allow_html=True
                )
            with t3d:
                shape = conformers(c.smiles)
                if shape is None:
                    theme.callout("note", "A 3D shape could not be computed for this molecule.")
                else:
                    components.html(
                        viewer.scene_html(
                            [
                                {
                                    "name": c.candidate_id,
                                    "detail": f"predicted {unit} {c.pred:.2f}",
                                    **shape,
                                }
                            ],
                            height=380,
                            aria=f"3D shape of {c.candidate_id}",
                        ),
                        height=396,
                    )
                    st.caption(viewer.NOTE)
            st.markdown(f"**Why it ranked here.** {c.why}")
            conf, _ = discovery_ui.confidence(c.spread, bool(c.in_domain))
            nl, _ = discovery_ui.NOVELTY_LABEL.get(
                c.novelty, discovery_ui.NOVELTY_LABEL["not_checked"]
            )
            theme.key_values(
                [
                    (
                        "Predicted " + unit,
                        f"{c.pred:.2f} (90% interval {c.low:.2f} to {c.high:.2f})",
                    ),
                    ("In plain terms", discovery_ui.potency_text(c.pred, measurement)),
                    ("How sure", f"{conf}; model spread {c.spread:.2f}"),
                    (
                        "Closest training compound",
                        f"similarity {c.nearest_training_similarity:.2f}",
                    ),
                    ("Novelty", f"{nl}. Searched: {', '.join(c.novelty_checked)}"),
                    (
                        "Structure checks",
                        f"passed; synthetic accessibility {c.sa_score:.1f} of 10"
                        + (f"; warnings: {'; '.join(c.warnings)}" if len(c.warnings) else ""),
                    ),
                    (
                        "Size and polarity",
                        f"MW {c.mol_weight:.0f}, logP {c.logp:.1f}, TPSA {c.tpsa:.0f}, "
                        f"{c.hbd:.0f} H-donors, {c.hba:.0f} H-acceptors, QED {c.qed:.2f}",
                    ),
                    (
                        "Diversity",
                        f"nearest other shortlisted compound {c.nearest_shortlisted_id}, "
                        f"similarity {c.nearest_shortlisted_similarity:.2f}",
                    ),
                    ("Origin", f"{c.method}; seed {c.seed}; {c.generator}"),
                ]
            )
            st.markdown("**Canonical SMILES**")
            st.code(c.smiles, language=None)

    with tab_cmp:
        pick = st.multiselect(
            "Choose two to four candidates", ids, default=ids[: min(3, len(ids))], max_selections=4
        )
        if len(pick) < 2:
            st.info("Choose at least two candidates.")
        else:
            sub = sl[sl.candidate_id.isin(pick)].set_index("candidate_id").loc[pick]
            cols = st.columns(len(pick))
            for col, (cid, r) in zip(cols, sub.iterrows(), strict=True):
                with col:
                    st.markdown(f"**Rank {r['rank']}: {cid}**")
                    st.image(chem.png_data_uri(r.smiles, (360, 250)))
                    st.caption(
                        f"{unit} {r.pred:.2f} ({r.low:.1f} to {r.high:.1f})  \n"
                        f"{discovery_ui.potency_text(r.pred, measurement)}  \n"
                        f"MW {r.mol_weight:.0f}, logP {r.logp:.1f}, SA {r.sa_score:.1f}"
                    )
            sim = tanimoto_matrix(sub.smiles.tolist())
            st.markdown("**How alike they are** (1 means identical structure fingerprints)")
            st.altair_chart(charts.similarity_heatmap(sim, pick), width="stretch")
            items = []
            for cid, r in sub.iterrows():
                shape = conformers(r.smiles)
                if shape:
                    items.append(
                        {
                            "name": cid,
                            "detail": f"predicted {unit} {r.pred:.2f}",
                            "badge": int(r["rank"]),
                            **shape,
                        }
                    )
            if items:
                components.html(
                    viewer.scene_html(items, height=440, aria="3D comparison"), height=456
                )
                st.caption(viewer.NOTE)

with tab_known:
    st.markdown(
        "Compounds that are already known are kept here as references, not discarded. They show "
        "whether the model ranks real, measured compounds sensibly."
    )
    kg = res.known_group
    st.markdown(f"**Candidates that turned out to be known** ({len(kg)})")
    if kg.empty:
        st.write("None of the searched candidates matched a known compound.")
    else:
        view = kg[
            ["candidate_id", "smiles", "pred", "novelty", "novelty_matches", "known_name"]
        ].copy()
        view["structure"] = [chem.png_data_uri(s, (240, 170)) for s in view.smiles]
        view["novelty_matches"] = view.novelty_matches.apply(lambda m: ", ".join(m))
        st.dataframe(
            view[["structure", "candidate_id", "pred", "novelty", "novelty_matches", "known_name"]],
            hide_index=True, width="stretch", row_height=70,
            column_config={"structure": st.column_config.ImageColumn("Structure"),
                           "pred": st.column_config.NumberColumn(f"Predicted {unit}", format="%.2f")},
        )  # fmt: skip
    st.markdown("**Most potent measured compounds for this target (reference controls)**")
    if evidence.available(res.target):
        data = pd.read_parquet(evidence.DATA / f"{res.target.key}.parquet").nlargest(12, "pact")
        data["structure"] = [chem.png_data_uri(s, (240, 170)) for s in data.smiles]
        st.dataframe(
            data[["structure", "chembl_id", "pact", "n_measurements"]],
            hide_index=True, width="stretch", row_height=70,
            column_config={"structure": st.column_config.ImageColumn("Structure"),
                           "pact": st.column_config.NumberColumn(f"Measured {unit}", format="%.2f"),
                           "n_measurements": st.column_config.NumberColumn("Measurements")},
        )  # fmt: skip
        st.caption(
            "These are experimental values from ChEMBL, shown for comparison. They are not predictions."
        )

with tab_rej:
    rej = res.rejected
    st.markdown(
        f"{len(rej)} generated structures were rejected by the documented structure checks. "
        "Every rejection has a reason."
    )
    if len(rej):
        why = (
            rej.reason.str.split("; ")
            .explode()
            .str.split(":")
            .str[0]
            .str.replace(r"\(.*\)", "", regex=True)
        )
        st.dataframe(
            why.value_counts().rename("compounds").rename_axis("reason").reset_index(),
            hide_index=True,
            width="stretch",
        )
        st.dataframe(rej.head(300), hide_index=True, width="stretch")
    st.markdown("**The rules and why they were chosen**")
    for name, rule in chemcheck.RULES.items():
        st.markdown(f"- **{name.replace('_', ' ')}.** {rule['why']}")
    if len(cands):
        st.markdown(
            f"**Searched for novelty but not selected:** {int((cands.novelty != 'not_checked').sum() - len(sl))}"
        )

with tab_exp:
    cols = ["rank", "candidate_id", "smiles", "pred", "low", "high", "spread", "novelty",
            "novelty_checked", "feasibility", "sa_score", "mol_weight", "logp", "qed",
            "nearest_shortlisted_similarity", "method", "seed", "generator", "why"]  # fmt: skip
    if len(sl):
        out = sl[[c for c in cols if c in sl.columns]].copy()
        out["novelty_checked"] = out.novelty_checked.apply(lambda x: "; ".join(x))
        st.download_button(
            "Download shortlist (CSV)",
            out.to_csv(index=False),
            "affinitylens_shortlist.csv",
            "text/csv",
        )
    meta = {
        "target": {"name": res.target.name, "accession": res.target.accession,
                   "organism": res.target.organism, "source": res.target.source,
                   "retrieved": res.target.retrieved, "sha256": res.target.sequence_sha256},
        "created": res.created, "config": res.config, "stages": res.stages,
        "selection": res.selection, "model_validation": res.model_metrics,
        "note": "Predictions are model estimates; novelty is relative to the databases listed.",
    }  # fmt: skip
    st.download_button(
        "Download run record (JSON)",
        json.dumps(meta, indent=1, default=str),
        "affinitylens_run.json",
        "application/json",
    )
    st.download_button(
        "Download every scored candidate (CSV)",
        cands.drop(
            columns=[
                "warnings",
                "novelty_checked",
                "novelty_matches",
                "novelty_not_checked",
                "also_made_by",
                "fail_reasons",
                "parents",
                "settings",
            ],
            errors="ignore",
        ).to_csv(index=False),
        "affinitylens_all_candidates.csv",
        "text/csv",
    )


@st.cache_data(show_spinner="Reading the experimental structure")
def _structure(key: str, sequence: str, accession: str):
    tgt = res.target
    try:
        return structures.load(tgt), ""
    except (structures.StructureError, RuntimeError, OSError) as exc:
        return None, str(exc)


with tab_tgt:
    st.markdown("**Experimental structure of the target with a known ligand**")
    s, why = _structure(res.target.key, res.target.sequence_sha256, res.target.accession)
    if s is None:
        theme.callout(
            "limit",
            "No verified experimental structure is shown for this target. "
            + (why or "None is registered for it.")
            + " Candidates are therefore shown on their own, without a protein.",
        )
    else:
        components.html(proteinviewer.scene_html(s, height=470), height=486)
        theme.key_values(
            [
                ("PDB entry", f"{s['pdb_id']} ({s['method'].title()}, {s['resolution']} \u00c5)"),
                ("Ligand in the crystal", f"{s['ligand_name']} ({s['ligand_id']})"),
                (
                    "Chain checked against the target",
                    f"{s['chain']}: {s['identity']:.0%} identical, "
                    f"{s['coverage']:.0%} of the chain covered",
                ),
                ("Residues within 5 \u00c5 of the ligand", str(s["n_pocket_residues"])),
            ]
        )
        st.caption(proteinviewer.NOTE + " No docking was run.")

with tab_how:
    st.markdown(
        "**Ranking.** Each candidate's score is its predicted potency, minus a penalty for model "
        "disagreement, minus a small penalty per structural warning, minus a penalty if it is "
        "unlike every compound the model learned from. A high prediction cannot rescue a "
        "structure that failed the checks: those never reach ranking."
    )
    cfg = res.config["rank"]
    theme.key_values(
        [("Distrust of uncertainty", f"{cfg['kappa']}"), ("Warning penalty", f"{cfg['warn_penalty']}"),
         ("Outside-domain penalty", f"{cfg['ad_penalty']}"), ("Preference for variety", f"{cfg['lam']}"),
         ("Similarity counted as redundant above", f"{cfg['tau']}"),
         ("Potency floor (median known active)", f"{res.selection.get('floor', float('nan')):.2f} {unit}")]
    )  # fmt: skip
    st.markdown(
        "**What the QUBO step does.** From the scored, novel candidates it chooses the subset that "
        "best balances high scores against redundancy, by solving a quadratic binary optimisation "
        "problem exactly (a mixed-integer solver, HiGHS). It does not generate molecules and it "
        "does not predict anything. Simulated quantum annealing exists in the lab section as a "
        "classical simulation; no quantum hardware is used and no advantage is claimed."
    )
    comp = res.selection.get("comparison")
    if comp:
        st.dataframe(pd.DataFrame(comp), hide_index=True, width="stretch")
        st.caption("Same pool, different selection methods: objective is lower-is-better.")
    m = res.model_metrics or {}
    if "spearman" in m:
        theme.key_values(
            [("Measured compounds", f"{m['n_compounds']:,} in {m['n_scaffold_groups']:,} scaffold groups"),
             ("Out-of-fold Spearman", f"{m['spearman']:.2f} ({m['spearman_ci'][0]:.2f} to {m['spearman_ci'][1]:.2f})"),
             ("RMSE (model / train mean / nearest neighbour)", f"{m['rmse']:.2f} / {m['rmse_train_mean_baseline']:.2f} / {m['rmse_nearest_neighbour_baseline']:.2f}"),
             ("Beats nearest-neighbour baseline", "yes" if m["beats_nearest_neighbour"] else "no"),
             ("90% interval half-width", f"{m['conformal_half_width_90']:.2f}"),
             ("Interval coverage by fold", ", ".join(f"{c:.2f}" for c in m["conformal_coverage_by_fold"]))]
        )  # fmt: skip
        st.caption("Validation rule: " + m["status_rule"])
