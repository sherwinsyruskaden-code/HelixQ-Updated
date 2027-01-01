// Shared helpers: data access, formatting, small DOM utilities.
export const D = window.AL_DATA;
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];
export const reduced = window.matchMedia('(prefers-reduced-motion: reduce)');
export const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
export const fmt = (n, d = 2) => Number(n).toFixed(d);
export const int = (n) => Number(n).toLocaleString('en-GB');
export const clamp = (v, a, b) => Math.min(b, Math.max(a, v));
export const lerp = (a, b, t) => a + (b - a) * t;

export const target = (key) => D.targets.find((t) => t.key === key);
export function findCandidate(id) {
  for (const t of D.targets) {
    const i = t.candidates.findIndex((c) => c.id === id);
    if (i >= 0) return { t, c: t.candidates[i], i };
  }
  return null;
}
export function hash(str) {
  let h = 2166136261;
  for (let i = 0; i < str.length; i++) { h ^= str.charCodeAt(i); h = Math.imul(h, 16777619); }
  return (h >>> 0);
}
// Irregular organic border radius, deterministic per key.
export function blobRadius(key, lo = 24, hi = 46) {
  let h = hash(key);
  const v = () => { h = Math.imul(h ^ (h >>> 15), 2246822507) >>> 0; return lo + (h % (hi - lo)); };
  return `${v()}% ${v()}% ${v()}% ${v()}% / ${v()}% ${v()}% ${v()}% ${v()}%`;
}
export function cleanSvg(svg) {
  return svg.replace(/<\?xml[^>]*\?>/, '').replace(/width='\d+px' height='\d+px' viewBox/, 'viewBox');
}
export function download(name, mime, text) {
  const url = URL.createObjectURL(new Blob([text], { type: mime }));
  const a = Object.assign(document.createElement('a'), { href: url, download: name });
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

export const NOVELTY = {
  potentially_novel: 'Potentially novel: not found in the databases searched',
  insufficient_evidence: 'Insufficient evidence for a novelty call',
  exact_known: 'Already known',
};
export const noveltyShort = (n) => ({ potentially_novel: 'Potentially novel', insufficient_evidence: 'Novelty unclear', exact_known: 'Already known' }[n] || n);
export const warnings = (c) => { const m = /Structural warnings: ([^.]*(?:\.\d)?[^.]*)\./.exec(c.why); return m ? m[1] : ''; };

// Real counts for each pipeline stage, taken from target.stages.
export function pipe(t) {
  const st = (p) => t.stages.find((s) => s.stage.startsWith(p)) || {};
  const ev = st('Load'), gen = st('Generate'), val = st('Validate'), pr = st('Predict'), nov = st('Check novelty'), sel = st('Rank');
  const rej = /(\d+) rejected/.exec(val.detail || '');
  const pass = /(\d+) pass/.exec(val.detail || '');
  const sc = /(\d+) compounds scored; (\d+)/.exec(pr.detail || '');
  const nc = nov.counts || {};
  return {
    compounds: ev.compounds, records: ev.records, median: ev.median_pact,
    generated: gen.generated, unique: gen.unique_valid, dup: gen.duplicate,
    passed: pass ? +pass[1] : null, rejected: rej ? +rej[1] : null,
    scored: sc ? +sc[1] : null, aboveMedian: sc ? +sc[2] : null,
    checked: Object.values(nc).reduce((a, b) => a + b, 0), novel: nc.potentially_novel || 0,
    insufficient: nc.insufficient_evidence || 0, known: nc.exact_known || 0,
    pool: sel.pool, k: sel.k, solver: sel.solver, optimal: sel.proved_optimal, config: sel.config,
  };
}
// Potency axis for a target (from real lows/highs).
export function axis(t) {
  const lo = Math.floor(Math.min(t.evidence.median_pact, ...t.candidates.map((c) => c.low)) * 2) / 2 - 0.5;
  const hi = Math.ceil(Math.max(...t.candidates.map((c) => c.high)) * 2) / 2 + 0.5;
  return { lo, hi };
}
export function rangeBar(t, c, big = false) {
  const { lo, hi } = axis(t); const p = (v) => ((v - lo) / (hi - lo)) * 100;
  return `<div class="range ${big ? 'big' : ''}" role="img" aria-label="Predicted ${t.unit} ${fmt(c.pred)}, 90 percent interval ${fmt(c.low)} to ${fmt(c.high)}">
    <div class="range-track"><i class="range-med" style="left:${p(t.evidence.median_pact)}%" title="Median known active ${t.evidence.median_pact}"></i>
    <b class="range-int" style="left:${p(c.low)}%;width:${p(c.high) - p(c.low)}%"></b><u class="range-dot" style="left:${p(c.pred)}%"></u></div>
    <div class="range-ax"><span>${lo}</span><span class="range-medlab" style="left:${Math.min(78, Math.max(22, p(t.evidence.median_pact)))}%">median known active ${t.evidence.median_pact}</span><span>${hi}</span></div></div>`;
}
export function toast(msg) {
  const t = Object.assign(document.createElement('div'), { className: 'toast', textContent: msg, role: 'status' });
  document.body.appendChild(t); requestAnimationFrame(() => t.classList.add('on'));
  setTimeout(() => { t.classList.remove('on'); setTimeout(() => t.remove(), 500); }, 2400);
}
