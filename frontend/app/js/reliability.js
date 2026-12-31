import { f1, f2, esc, molSVG } from "./charts.js";
import { basisBadge } from "./panels.js";

/** Plain statement of how much to trust one prediction, and the closest measured compound. */
export function reliability(c, unit) {
  const m = c.nearest_measured;
  const hw = c.half_width ?? (c.high - c.low) / 2;
  const level = c.in_domain
    ? "This molecule is similar to compounds with measured activity for this target, so the model is working inside the chemistry it learned from."
    : "This molecule is unlike the measured compounds for this target. The estimate is an extrapolation and the interval is wider and less reliable.";
  return `<div class="reli ${c.in_domain ? "" : "reli--out"}">
    <p><b>${c.in_domain ? "Inside" : "Outside"} the model's known chemistry.</b> ${level}</p>
    <p class="hint">Interval: predicted ${esc(unit)} ${f1(c.pred)} &plusmn; ${f2(hw)}. Across validation compounds of this kind about 90&nbsp;% of true values fell inside such an interval. That is a long-run average, not a guarantee for this molecule.</p>
    ${m ? `<div class="nm"><div class="mol mol--bg nm__fig">${molSVG(m.svg)}</div>
      <p><b>Closest measured compound.</b> Experimentally measured ${esc(unit)} <b>${f1(m.pact)}</b>, structural similarity ${f2(m.similarity)}.
      Measured values come from laboratory assays in ChEMBL. The number above for this candidate is a prediction, not a measurement.</p></div>` : ""}
  </div>`;
}

/** Banner shown when the target's model has not passed the validation gate. */
export function supportBanner(s) {
  if (!s) return "";
  if (s.tier === "validated" && s.basis !== "homology_assisted") return `<p class="msg ok">${basisBadge(s)}</p>`;
  return `<p class="msg bad">${basisBadge(s)} <b>${esc(s.label)}.</b> ${esc(s.summary)}</p>`;
}

/** Where the model came from and how it performed on held-out scaffolds (a collapsible block). */
export function provenancePanel(s, unit) {
  const m = s && s.model, d = s && s.dataset;
  if (!m && !d) return "";
  const v = m?.versions || {};
  const base = m && m.rmse != null
    ? `RMSE ${f2(m.rmse)} (predicting the mean: ${f2(m.rmse_train_mean_baseline)}; copying the nearest measured compound: ${f2(m.rmse_nearest_neighbour_baseline)}). ${m.beats_nearest_neighbour ? "The model is better than copying the nearest compound." : "The model is not clearly better than copying the nearest measured compound."}`
    : "";
  const bins = (m?.performance_by_similarity || []).map((b) => `<tr><th scope="row">${b.similarity}</th><td>${b.n}</td><td>${f2(b.mae)}</td><td>${f2(b.rmse)}</td><td>${Math.round(b.coverage * 100)} %</td></tr>`).join("");
  return `<details class="reli" style="margin-top:22px"><summary><b>Model and data provenance</b></summary>
    ${d ? `<p><b>Dataset.</b> ${esc(d.measurement || "")} measurements, ${d.compounds ?? "?"} compounds from ${d.records_raw ?? "?"} ChEMBL records, retrieved ${esc((d.retrieved_at || "").slice(0, 10))} (ChEMBL ${esc(String(d.chembl_release || "n/a"))}). Hash ${esc((d.dataset_sha256 || "").slice(0, 12))}. ${esc(d.endpoint_definition || "")}</p>` : ""}
    ${m ? `<p><b>Model.</b> Five-member XGBoost ensemble, trained ${esc((m.trained_at || "").slice(0, 10))}${m.recorded_after_training ? " (provenance recorded after training)" : ""}; seed ${m.seed}; RDKit ${esc(v.rdkit || "")}, XGBoost ${esc(v.xgboost || "")}; code ${esc(m.code_commit || "n/a")}.</p>
    <p><b>Held-out check (grouped by scaffold).</b> Spearman ${f2(m.spearman)}, MAE ${f2(m.mae)}, R&sup2; ${f2(m.r2)}. ${base}</p>
    ${bins ? `<table class="dtable"><thead><tr><th scope="col">Similarity to training</th><th scope="col">n</th><th scope="col">MAE (${esc(unit)})</th><th scope="col">RMSE</th><th scope="col">Interval coverage</th></tr></thead><tbody>${bins}</tbody></table><p class="hint">Error rises as compounds become less similar to the measured ones. Coverage is the share of held-out compounds inside the stated interval.</p>` : ""}` : ""}</details>`;
}
