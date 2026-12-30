import { f1, f2, esc, molSVG } from "./charts.js";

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
  if (!s || s.tier === "validated") return "";
  return `<p class="msg bad"><b>${esc(s.label)}.</b> ${esc(s.summary)}</p>`;
}
