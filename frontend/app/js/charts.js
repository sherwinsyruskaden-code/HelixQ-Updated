// Figure builders: molecule plates, validation intervals, dumbbell intervals, funnel ribbon.
export const D = window.AL_DATA;
export const T = (k) => D.targets.find((t) => t.key === k);
export const f1 = (x) => (+x).toFixed(1);
export const f2 = (x) => (+x).toFixed(2);
export const nf = (x) => Number(x).toLocaleString("en-GB");
export const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
export const NOVELTY = { potentially_novel: "Not found in checked databases", exact_known: "Exact match found", known_drug: "Known drug", equivalent_known: "Equivalent compound known", insufficient_evidence: "Insufficient evidence", not_checked: "Not checked" };

/** Recolour the RDKit depiction into the engraved ink palette; make bonds drawable. */
export function molSVG(svg) {
  const map = { "#000000": "#16130f", "#FF0000": "#d63a1f", "#0000FF": "#2e5b84", "#00CC00": "#4f7a45", "#CCCC00": "#a08a14", "#33CCCC": "#3f8d8d", "#7F4C19": "#7f4c19", "#FF7F00": "#c46a12" };
  return svg
    .replace(/<\?xml[^>]*\?>/, "")
    .replace(/width='[\d.]+px'\s+height='[\d.]+px'\s+viewBox/, "viewBox")
    .replace(/#[0-9A-F]{6}/g, (m) => map[m] || m)
    .replace(/<path class='bond-/g, "<path pathLength='1' class='bond-")
    .replace(/<path class='atom-/g, "<path class='a atom-");
}
/** Scroll-linked draw-on for a molecule svg (p in 0..1). */
export function drawMol(root, p) {
  const bonds = root.querySelectorAll("path[class^='bond-']");
  const n = bonds.length;
  bonds.forEach((b, i) => {
    const q = Math.min(1, Math.max(0, p * 1.5 - (i / n) * 0.5));
    b.style.strokeDasharray = "1";
    b.style.strokeDashoffset = String(1 - q);
  });
  root.querySelectorAll("path.a").forEach((a) => (a.style.opacity = String(Math.min(1, Math.max(0, (p - 0.55) * 3)))));
}

const svg = (w, h, inner, cls = "chart", label = "") => `<svg class="${cls}" viewBox="0 0 ${w} ${h}" role="img" aria-label="${esc(label)}">${inner}</svg>`;

/* ---------- 1. validation intervals, small multiples ---------- */
export function validationChart() {
  const W = 880, rowH = 96, top = 54, H = top + rowH * D.targets.length + 40;
  const lx = 0, aL = 230, aR = 470, bL = 560, bR = 860; // two panels
  const sx = (v) => aL + ((v - 0.5) / 0.5) * (aR - aL);
  const rx = (v) => bL + ((v - 0.5) / 1.1) * (bR - bL);
  let s = `<text x="${aL}" y="18" class="lab" style="font-weight:600;letter-spacing:.12em;font-size:10px">RANK CORRELATION (SPEARMAN, 95% CI)</text><text x="${bL}" y="18" class="lab" style="font-weight:600;letter-spacing:.12em;font-size:10px">ERROR (RMSE) WITH BASELINES</text>`;
  [0.5, 0.6, 0.7, 0.8, 0.9, 1.0].forEach((v) => (s += `<line class="grid" x1="${sx(v)}" x2="${sx(v)}" y1="${top - 8}" y2="${H - 36}"/><text class="lab" x="${sx(v)}" y="${H - 18}" text-anchor="middle">${v.toFixed(1)}</text>`));
  [0.5, 0.75, 1.0, 1.25, 1.5].forEach((v) => (s += `<line class="grid" x1="${rx(v)}" x2="${rx(v)}" y1="${top - 8}" y2="${H - 36}"/><text class="lab" x="${rx(v)}" y="${H - 18}" text-anchor="middle">${v.toFixed(2)}</text>`));
  D.targets.forEach((t, i) => {
    const m = t.model, y = top + i * rowH + rowH / 2;
    s += `<g class="row"><line class="hair" x1="0" x2="${W}" y1="${y - rowH / 2}" y2="${y - rowH / 2}" stroke="rgba(22,19,15,.25)"/>`;
    s += `<text x="${lx}" y="${y - 6}" style="font-size:15px;font-weight:600;fill:#16130f">${esc(t.disease)}</text><text x="${lx}" y="${y + 12}" class="lab">${esc(t.name.replace(/\s*\(.*$/, "").slice(0, 34))}</text><text x="${lx}" y="${y + 28}" class="lab" style="fill:#7b7364">n = ${nf(m.n_compounds)} measured compounds</text>`;
    // spearman
    s += `<line class="dr" pathLength="1" style="--d:${i}" x1="${sx(m.spearman_ci[0])}" x2="${sx(m.spearman_ci[1])}" y1="${y}" y2="${y}" stroke="#2e5b84" stroke-width="7" stroke-linecap="butt" opacity=".28"/>`;
    s += `<line class="dr" pathLength="1" style="--d:${i}" x1="${sx(m.spearman_ci[0])}" x2="${sx(m.spearman_ci[1])}" y1="${y}" y2="${y}" stroke="#2e5b84" stroke-width="1.5"/>`;
    s += `<circle class="pop" style="--d:${i}" cx="${sx(m.spearman)}" cy="${y}" r="5.5" fill="#16130f"/><text class="pop num" style="--d:${i}" x="${sx(m.spearman)}" y="${y - 14}" text-anchor="middle" font-size="13" font-weight="600" fill="#16130f">${f2(m.spearman)}</text>`;
    s += `<text class="lab" x="${sx(m.spearman_ci[1]) + 8}" y="${y + 4}">[${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}]</text>`;
    // rmse
    s += `<line class="dr" pathLength="1" style="--d:${i}" x1="${rx(m.rmse_ci[0])}" x2="${rx(m.rmse_ci[1])}" y1="${y}" y2="${y}" stroke="#2e5b84" stroke-width="7" opacity=".28"/><line class="dr" pathLength="1" style="--d:${i}" x1="${rx(m.rmse_ci[0])}" x2="${rx(m.rmse_ci[1])}" y1="${y}" y2="${y}" stroke="#2e5b84" stroke-width="1.5"/>`;
    s += `<circle class="pop" style="--d:${i}" cx="${rx(m.rmse)}" cy="${y}" r="5.5" fill="#16130f"/><text class="pop num" style="--d:${i}" x="${rx(m.rmse)}" y="${y - 14}" text-anchor="middle" font-size="13" font-weight="600" fill="#16130f">${f2(m.rmse)}</text>`;
    const nn = m.rmse_nearest_neighbour_baseline, tm = m.rmse_train_mean_baseline;
    s += `<path class="pop" style="--d:${i}" d="M${rx(nn)} ${y + 12} l5 8 l-5 8 l-5 -8z" fill="none" stroke="#d63a1f" stroke-width="1.6"/><text class="lab pop" style="--d:${i}" x="${rx(nn)}" y="${y + 41}" text-anchor="middle" fill="#a82b14">${f2(nn)}</text>`;
    s += `<path class="pop" style="--d:${i}" d="M${rx(tm) - 5} ${y - 5} l10 10 m0 -10 l-10 10" stroke="#7b7364" stroke-width="1.6" fill="none"/><text class="lab pop" style="--d:${i}" x="${rx(tm)}" y="${y + 20}" text-anchor="middle">${f2(tm)}</text>`;
    s += `<text class="lab" x="${lx}" y="${y + 46}" style="font-size:11px;fill:${m.beats_nearest_neighbour ? "#2e5b84" : "#a82b14"};font-weight:600">${m.beats_nearest_neighbour ? "Beats the nearest-neighbour baseline" : "Does not beat the nearest-neighbour baseline"}</text></g>`;
  });
  return svg(W, H, s, "chart", "Validation of the per-target models: Spearman correlation and RMSE with 95 percent confidence intervals against baselines");
}
export const validationLegend = `<div class="legend"><span><i class="sw"></i>95 % confidence interval, dot = estimate</span><span><svg width="14" height="14" viewBox="0 0 14 14" style="vertical-align:-3px;margin-right:6px"><path d="M1 1l12 12M13 1L1 13" stroke="#7b7364" stroke-width="1.6"/></svg>Predict-the-mean baseline</span><span><svg width="14" height="14" viewBox="0 0 14 14" style="vertical-align:-3px;margin-right:6px"><path d="M7 1l5 6l-5 6l-5 -6z" fill="none" stroke="#d63a1f" stroke-width="1.6"/></svg>Nearest-neighbour baseline</span></div>`;

/* ---------- 2. dumbbell: prediction interval per candidate ---------- */
export function dumbbell(t, list = t.candidates, opts = {}) {
  const W = opts.w || 880, rowH = opts.rowH || 40, top = 38, left = 150, right = 80;
  const all = list.flatMap((c) => [c.low, c.high]).concat(t.evidence.median_pact);
  const lo = Math.floor(Math.min(...all) - 0.4), hi = Math.ceil(Math.max(...all) + 0.4);
  const x = (v) => left + ((v - lo) / (hi - lo)) * (W - left - right);
  const H = top + rowH * list.length + 34;
  let s = "";
  for (let v = lo; v <= hi; v++) s += `<line class="grid" x1="${x(v)}" x2="${x(v)}" y1="${top - 10}" y2="${H - 30}"/><text class="lab" x="${x(v)}" y="${H - 12}" text-anchor="middle">${v}</text>`;
  s += `<text class="lab" x="${left}" y="${H}" style="font-size:10px;letter-spacing:.1em" dy="2" fill="#7b7364"></text>`;
  const mx = x(t.evidence.median_pact);
  s += `<line x1="${mx}" x2="${mx}" y1="${top - 12}" y2="${H - 30}" stroke="#d63a1f" stroke-width="1.2" stroke-dasharray="3 3"/><text class="lab" x="${mx}" y="${top - 18}" text-anchor="middle" fill="#a82b14" style="font-weight:600;font-size:10.5px">median measured active ${t.evidence.median_pact}</text>`;
  s += `<text class="lab" x="${W - right + 14}" y="${top - 18}" style="font-size:10px;letter-spacing:.1em;fill:#7b7364">${esc(t.unit)}</text>`;
  list.forEach((c, i) => {
    const y = top + i * rowH + rowH / 2;
    s += `<g class="row"><a href="#/candidate/${c.id}" aria-label="Candidate ${c.id}, predicted ${c.pred}, interval ${c.low} to ${c.high}"><rect class="hl" x="0" y="${y - rowH / 2 + 2}" width="${W}" height="${rowH - 4}" fill="transparent"/>`;
    s += `<text x="0" y="${y + 5}" style="font:300 24px var(--f-display);fill:#16130f;font-variation-settings:'opsz' 100">${c.rank}</text><text x="34" y="${y + 4}" class="lab" style="font-size:11.5px">${c.id}</text>`;
    s += `<line class="dr" pathLength="1" style="--d:${i}" x1="${x(c.low)}" x2="${x(c.high)}" y1="${y}" y2="${y}" stroke="#bad3e6" stroke-width="10"/><line class="dr" pathLength="1" style="--d:${i}" x1="${x(c.low)}" x2="${x(c.high)}" y1="${y}" y2="${y}" stroke="#2e5b84" stroke-width="1.3"/>`;
    s += `<circle class="pop" style="--d:${i}" cx="${x(c.low)}" cy="${y}" r="3.4" fill="#f3efe4" stroke="#2e5b84" stroke-width="1.4"/><circle class="pop" style="--d:${i}" cx="${x(c.high)}" cy="${y}" r="3.4" fill="#f3efe4" stroke="#2e5b84" stroke-width="1.4"/>`;
    s += `<path class="pop" style="--d:${i}" d="M${x(c.pred)} ${y - 8} l6 8 l-6 8 l-6 -8z" fill="#d63a1f"/>`;
    s += `<text class="lab num" x="${W - right + 14}" y="${y + 4}" style="font-weight:600;fill:#16130f">${f1(c.pred)}</text><text class="lab" x="${W - right + 40}" y="${y + 4}" style="font-size:10.5px">[${f1(c.low)}, ${f1(c.high)}]</text></a></g>`;
  });
  return svg(W + 50, H + 6, s, "chart", `Predicted ${t.unit} for each shortlisted candidate with 90 percent prediction interval`);
}
export const dumbbellLegend = `<div class="legend"><span><svg width="14" height="14" viewBox="0 0 14 14" style="vertical-align:-3px;margin-right:6px"><path d="M7 1l5 6l-5 6l-5 -6z" fill="#d63a1f"/></svg>Model estimate</span><span><i class="sw" style="width:22px"></i>90 % prediction interval</span><span><svg width="18" height="10" viewBox="0 0 18 10" style="vertical-align:-1px;margin-right:6px"><path d="M0 5h18" stroke="#d63a1f" stroke-dasharray="3 3"/></svg>Median of the measured actives</span></div>`;

/** Tiny single-candidate interval strip. */
export function strip(t, c, w = 300) {
  const lo = Math.floor(Math.min(c.low, t.evidence.median_pact) - 0.6), hi = Math.ceil(c.high + 0.6);
  const x = (v) => 6 + ((v - lo) / (hi - lo)) * (w - 12);
  return `<svg class="mini" viewBox="0 0 ${w} 30" role="img" aria-label="Predicted ${c.pred}, 90 percent interval ${c.low} to ${c.high}"><line x1="${x(lo)}" x2="${x(hi)}" y1="20" y2="20" stroke="rgba(22,19,15,.25)"/>${Array.from({ length: hi - lo + 1 }, (_, i) => `<line x1="${x(lo + i)}" x2="${x(lo + i)}" y1="17" y2="23" stroke="rgba(22,19,15,.35)"/><text x="${x(lo + i)}" y="30" font-size="8" text-anchor="middle" fill="#7b7364" font-family="Instrument Sans">${lo + i}</text>`).join("")}<line x1="${x(t.evidence.median_pact)}" x2="${x(t.evidence.median_pact)}" y1="6" y2="24" stroke="#d63a1f" stroke-dasharray="2 2"/><rect x="${x(c.low)}" y="14" width="${x(c.high) - x(c.low)}" height="9" fill="#bad3e6"/><line x1="${x(c.low)}" x2="${x(c.high)}" y1="18.5" y2="18.5" stroke="#2e5b84"/><path d="M${x(c.pred)} 8 l5 7 l-5 7 l-5 -7z" fill="#d63a1f"/></svg>`;
}

/* ---------- 3. funnel as a ribbon ---------- */
export function funnelNodes(t) {
  const S = (name) => t.stages.find((s) => s.stage.startsWith(name));
  const g = S("Generate"), v = S("Validate"), n = S("Check novelty"), r = S("Rank");
  const m = v.detail.match(/(\d+) pass, (\d+) rejected/);
  const pass = +m[1], rej = +m[2];
  const checked = Object.values(n.counts).reduce((a, b) => a + b, 0);
  return [
    { label: "Candidates made", n: g.generated, drop: g.generated - g.unique_valid, why: [`${nf(g.invalid)} invalid,`, `${nf(g.duplicate)} duplicates`] },
    { label: "Unique valid structures", n: g.unique_valid, drop: rej, why: ["rejected by structure", "and feasibility rules"] },
    { label: "Passed rules and scored", n: pass, drop: pass - checked, why: ["below the top 60,", "not novelty checked"] },
    { label: "Novelty checked", n: checked, drop: checked - r.pool, why: [`${nf(n.counts.exact_known || 0)} exact match,`, `${nf(n.counts.insufficient_evidence || 0)} insufficient evidence`] },
    { label: "Potentially novel pool", n: r.pool, drop: r.pool - r.k, why: ["not selected,", "to keep the list varied"] },
    { label: "Shortlist", n: r.k, drop: 0, why: [] },
  ];
}
export function funnel(t) {
  const nodes = funnelNodes(t);
  const W = 1040, H = 390, y0 = 92, nodeW = 14, left = 8, step = (W - 2 * left - nodeW - 150) / (nodes.length - 1);
  const hh = (n) => 10 + 62 * (Math.log10(n) - 1) / 1 * 0.95; // log scale: 10 -> 10 px
  const hts = nodes.map((n) => hh(n.n));
  let s = `<defs><pattern id="hatch" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="5" stroke="#16130f" stroke-opacity=".35" stroke-width="1"/></pattern></defs>`;
  nodes.forEach((nd, i) => {
    const x = left + i * step, h = hts[i];
    if (i < nodes.length - 1) {
      const x2 = left + (i + 1) * step, h2 = hts[i + 1];
      const xa = x + nodeW, xb = x2, mx = (xa + xb) / 2;
      s += `<path d="M${xa} ${y0} C${mx} ${y0} ${mx} ${y0} ${xb} ${y0} L${xb} ${y0 + h2} C${mx} ${y0 + h2} ${mx} ${y0 + h2} ${xa} ${y0 + h2}Z" fill="#bad3e6"/>`;
      if (nd.drop > 0) {
        const ty = y0 + h2 + 40 + i * 6;
        s += `<path d="M${xa} ${y0 + h2} L${xa} ${y0 + h} C${mx} ${y0 + h} ${xb - 30} ${ty - 6} ${xb + 6} ${ty} L${xb + 6} ${ty + 3} C${xb - 30} ${ty + 4} ${mx} ${y0 + h2} ${xb - 4} ${y0 + h2 + 2}Z" fill="url(#hatch)" stroke="#16130f" stroke-opacity=".3" stroke-width=".8"/>`;
        s += `<text class="lab num" x="${xb + 12}" y="${ty + 3}" style="font-weight:600;fill:#16130f">&minus;${nf(nd.drop)}</text>${nd.why.map((l, q) => `<text class="lab" x="${xb + 12}" y="${ty + 17 + q * 13}" style="font-size:10.5px;fill:#7b7364">${esc(l)}</text>`).join("")}`;
      }
    }
    s += `<rect x="${x}" y="${y0}" width="${nodeW}" height="${h}" fill="#16130f"/>`;
    s += `<text x="${x}" y="${y0 - 30}" class="num" style="font:300 34px var(--f-display);fill:#16130f;font-variation-settings:'opsz' 144,'SOFT' 40;letter-spacing:-.03em">${nf(nd.n)}</text>`;
    s += `<text x="${x}" y="${y0 - 8}" class="lab" style="font-size:11px;font-weight:600">${esc(nd.label)}</text>`;
    s += `<text x="${x}" y="${y0 + h + 16}" class="lab" style="font:italic 400 14px var(--f-ital);fill:#d63a1f">${["a","b","c","d","e","f"][i]}</text>`;
  });
  return svg(W, H, s, "chart", `Funnel of candidate counts for ${t.name}, logarithmic widths`);
}
