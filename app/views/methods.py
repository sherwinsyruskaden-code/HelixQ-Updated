"""Methods: how the system works, in plain language, with the documents that define the numbers."""

import streamlit as st

from affinitylens.ui import data, theme

theme.apply()
theme.header(
    "Methods",
    "How a prediction is made, how it was evaluated, what the optimiser encodes, and what is not "
    "established.",
)

PIPE = """
<svg viewBox="0 0 880 150" role="img" aria-label="Prediction pipeline" style="width:100%;max-width:880px">
<defs><marker id="a" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#465565"/></marker></defs>
<g font-family="Segoe UI, system-ui, sans-serif" font-size="14" fill="#14202B">
<rect x="4" y="12" width="150" height="46" fill="#fff" stroke="#14202B"/><text x="79" y="40" text-anchor="middle">Drug SMILES</text>
<rect x="4" y="92" width="150" height="46" fill="#fff" stroke="#14202B"/><text x="79" y="120" text-anchor="middle">Protein sequence</text>
<rect x="214" y="12" width="190" height="46" fill="#E1F0EF" stroke="#0B6A6A"/><text x="309" y="32" text-anchor="middle">RDKit</text><text x="309" y="50" text-anchor="middle" font-size="12.5">Morgan counts + descriptors</text>
<rect x="214" y="92" width="190" height="46" fill="#E1F0EF" stroke="#0B6A6A"/><text x="309" y="112" text-anchor="middle">AAC/DPC or ESM-2</text><text x="309" y="130" text-anchor="middle" font-size="12.5">frozen, windowed, mean-pooled</text>
<rect x="464" y="52" width="180" height="46" fill="#fff" stroke="#14202B" stroke-width="2"/><text x="554" y="72" text-anchor="middle">Two towers + head</text><text x="554" y="90" text-anchor="middle" font-size="12.5">MLP per entity, joined</text>
<rect x="704" y="52" width="172" height="46" fill="#fff" stroke="#14202B"/><text x="790" y="72" text-anchor="middle">Mean of 5 folds</text><text x="790" y="90" text-anchor="middle" font-size="12.5">+ conformal interval</text>
</g>
<g stroke="#465565" stroke-width="1.6" fill="none" marker-end="url(#a)">
<path d="M154 35 H214"/><path d="M154 115 H214"/><path d="M404 35 H430 V65 H464"/><path d="M404 115 H430 V85 H464"/><path d="M644 75 H704"/></g>
</svg>
"""

tab_how, tab_eval, tab_opt, tab_limits, tab_docs = st.tabs(
    ["Prediction", "Evaluation", "Optimisation", "Limits", "Documents"]
)

with tab_how:
    st.markdown(PIPE, unsafe_allow_html=True)
    st.subheader("Representations")
    st.markdown(
        "* **Drug.** RDKit parses the SMILES. The model sees a 1,024-bit Morgan *count* "
        "fingerprint (radius 2, log-compressed) plus RDKit 2-D descriptors.\n"
        "* **Protein.** Either amino-acid and dipeptide composition with length, or the mean of "
        "frozen **ESM-2** residue embeddings (35M or 150M parameters). ESM-2 is a protein language "
        "model trained to predict masked residues; here it is not fine-tuned. Long sequences are "
        "embedded in overlapping windows and averaged.\n"
        "* **Two-tower network.** One small MLP per entity maps its features to a hidden vector; "
        "the vectors are concatenated and a head outputs the affinity. A plain MLP on the "
        "concatenated features and a gated GNN were also tried; the GNN failed its pre-set "
        "validation gate and is not offered."
    )
    st.subheader("Uncertainty")
    st.markdown(
        "Two quantities are reported, and neither is a probability of being right. The "
        "**interval** is a split-conformal half-width measured on held-out folds and averaged per "
        "regime, so it has roughly 90 % empirical coverage on average but no per-pair guarantee. "
        "The **checkpoint disagreement** is the spread across five fold models; the Results page "
        "tests whether it tracks error (it does on KIBA and barely on Davis)."
    )
    st.subheader("Explanations")
    st.markdown(
        "The Predict page can show *occlusion* attributions: how the output changes when a "
        "fingerprint bit or a segment of the sequence is removed. They describe the model's "
        "behaviour. They are statistical associations in a trained model, not evidence of a "
        "binding site, a mechanism or biological importance, and they are not experimentally "
        "validated."
    )
    st.subheader("Execution device")
    st.markdown(
        "Neural models and ESM-2 can run on a CUDA GPU; RDKit, the exact MILP and the annealers "
        "always run on the CPU. The sidebar shows the device in use and never falls back "
        "silently. Speedups are measured, not assumed (see Overview)."
    )

with tab_eval:
    st.subheader("Splits and leakage")
    st.markdown(
        "Five designs, five folds each: **random pair**, **cold drug**, **scaffold**, "
        "**cold protein** (clustered at 40 % sequence identity) and **cold both**. Whole entities "
        "or groups are held out, and an audit checks that no entity crosses a boundary. Test data "
        "were sealed until one pre-specified evaluation; hyperparameters and the model per regime "
        "are chosen from validation scores only."
    )
    st.markdown(
        "Intervals come from a **crossed bootstrap** that resamples drug groups and protein "
        "groups, because pairs sharing a drug or protein are not independent. Davis is evaluated "
        "with a censoring-aware error (`c_rmse`); KIBA with RMSE."
    )
    theme.callout(
        "caution",
        "Random-pair error mostly measures how well drug and protein averages "
        "predict. Only the cold-start designs say anything about new entities.",
    )

with tab_opt:
    st.subheader("QUBO selection")
    st.markdown("Choosing k compounds is written as minimising")
    st.latex(r"E(x)=-\sum_i a_i x_i+\lambda\sum_{i<j} w_{ij}x_ix_j+P\Big(\sum_i x_i-k\Big)^2")
    st.markdown(
        "with utility `a` (prediction minus kappa times uncertainty), redundancy `w` (Tanimoto "
        "similarity above a threshold) and a penalty `P` proved large enough to force exactly k "
        "compounds. Solvers: exact enumeration (small pools), exact MILP via HiGHS, greedy and "
        "swap search, single-flip and swap simulated annealing, and **simulated quantum "
        "annealing**, a classical path-integral simulation."
    )
    theme.callout(
        "limit",
        "No quantum hardware is used and no quantum advantage is claimed. In the "
        "benchmark the simulated quantum annealer was the weakest solver.",
    )

with tab_limits:
    st.markdown(
        "* Davis rests on 68 drugs; KIBA's transformation is unrecoverable, so KIBA scores are "
        "not affinities.\n"
        "* Davis censoring (pKd below 5.0) means some labels are bounds, not values.\n"
        "* Unmeasured pairs are unknown. They are never treated as negatives.\n"
        "* Davis and KIBA labels are different quantities and are not merged.\n"
        "* No external validation set was used; there is no out-of-distribution evidence.\n"
        "* Redundancy-aware selection reduces near-duplicates but did not find more top compounds "
        "than top-k.\n"
        "* Nothing here is experimental validation, and the software is not for decisions about "
        "real compounds."
    )

with tab_docs:
    DOCS = {
        "QUBO formulation": "QUBO.md",
        "Evaluation protocol and results": "FINAL_RESULTS.md",
        "v2 results": "V2_RESULTS.md",
        "Splits and leakage audit": "SPLITS.md",
        "Data audit and provenance": "DATA_AUDIT.md",
        "Research review": "RESEARCH_REVIEW.md",
        "Handover": "V2_HANDOVER.md",
    }
    choice = st.selectbox("Document", list(DOCS))
    path = data.ROOT / "docs" / DOCS[choice]
    if not path.is_file():
        theme.callout("limit", f"{path.relative_to(data.ROOT)} is not part of this checkout.")
    else:
        st.markdown(path.read_text(encoding="utf-8"))
