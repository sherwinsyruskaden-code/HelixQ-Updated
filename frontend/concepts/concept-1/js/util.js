// Shared helpers. All numbers shown in the UI come from window.AL_DATA.
export const D = window.AL_DATA;
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));
export const reducedQuery = matchMedia('(prefers-reduced-motion: reduce)');
export const reduced = () => reducedQuery.matches;
export const isMobile = () => innerWidth < 760;

export const fmt = (n, d = 0) =>
  Number(n).toLocaleString('en-GB', { minimumFractionDigits: d, maximumFractionDigits: d });

export const esc = (s) =>
  String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

export const target = (key) => D.targets.find((t) => t.key === key) || D.targets[0];

export function findCandidate(id) {
  for (const t of D.targets) {
    const c = t.candidates.find((x) => x.id === id);
    if (c) return { t, c };
  }
  return null;
}

export const NOVELTY = {
  potentially_novel: 'Potentially novel',
  insufficient_evidence: 'Insufficient evidence',
  exact_known: 'Exact match found in a database',
};
export const noveltyText = (k) => NOVELTY[k] || k.replace(/_/g, ' ');
export const NOVELTY_LONG = 'Not found in the databases searched (ChEMBL, PubChem). That is not proof of novelty.';

/** Count up a real number inside an element. Only used for values read from data. */
export function countUp(el, to, { dur = 1500, dec = 0, prefix = '', suffix = '' } = {}) {
  const set = (v) => (el.textContent = prefix + fmt(v, dec) + suffix);
  if (reduced()) return set(to);
  const t0 = performance.now();
  const step = (t) => {
    const k = Math.min(1, (t - t0) / dur);
    set(to * (1 - Math.pow(1 - k, 4)));
    if (k < 1 && el.isConnected) requestAnimationFrame(step);
    else set(to);
  };
  set(0);
  requestAnimationFrame(step);
}

/** Reveal elements when they scroll into view; count real numbers once. */
export function observeReveals(root) {
  const io = new IntersectionObserver(
    (entries) => {
      for (const e of entries) {
        if (!e.isIntersecting) continue;
        e.target.classList.add('in');
        e.target.querySelectorAll('[data-count]').forEach((n) => {
          if (n.dataset.done) return;
          n.dataset.done = 1;
          countUp(n, parseFloat(n.dataset.count), { dec: +(n.dataset.dec || 0), dur: 1600 });
        });
        if (e.target.dataset.count && !e.target.dataset.done) {
          e.target.dataset.done = 1;
          countUp(e.target, parseFloat(e.target.dataset.count), { dec: +(e.target.dataset.dec || 0), dur: 1600 });
        }
        io.unobserve(e.target);
      }
    },
    { threshold: 0.18, rootMargin: '0px 0px -6% 0px' }
  );
  root.querySelectorAll('.rv, [data-count]').forEach((n) => io.observe(n));
  return () => io.disconnect();
}

export function download(name, mime, text) {
  const url = URL.createObjectURL(new Blob([text], { type: mime }));
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}

const csvCell = (v) => {
  const s = String(v ?? '');
  return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
};

export function exportCSV(t, cands) {
  const head = ['rank', 'id', 'smiles', `predicted_${t.unit}`, 'interval_low_90', 'interval_high_90', 'novelty', 'feasibility',
    'sa_score', 'qed', 'mw', 'logp', 'tpsa', 'nearest_training_similarity', 'nearest_shortlisted_similarity', 'generated_by', 'why'];
  const rows = cands.map((c) => [c.rank, c.id, c.smiles, c.pred, c.low, c.high, c.novelty, c.feasibility, c.sa, c.qed, c.mw, c.logp,
    c.tpsa, c.nearest_training_similarity, c.nearest_shortlisted_similarity, c.method, c.why]);
  const text = [`# AffinityLens ${t.name}; run ${t.run}; predictions are model estimates, not efficacy`, head.join(','),
    ...rows.map((r) => r.map(csvCell).join(','))].join('\n');
  download(`affinitylens-${t.key}.csv`, 'text/csv', text);
}

export function exportJSON(t, cands) {
  const out = {
    note: D.note,
    target: { key: t.key, name: t.name, accession: t.accession, chembl: t.chembl, organism: t.organism },
    run: t.run,
    unit: t.unit,
    model: t.model,
    candidates: cands.map((c) => ({ id: c.id, rank: c.rank, smiles: c.smiles, predicted: c.pred, interval_90: [c.low, c.high],
      novelty: c.novelty, feasibility: c.feasibility, sa: c.sa, qed: c.qed, mw: c.mw, logp: c.logp, tpsa: c.tpsa,
      nearest_training_similarity: c.nearest_training_similarity, nearest_shortlisted_similarity: c.nearest_shortlisted_similarity,
      generated_by: c.method, why: c.why })),
  };
  download(`affinitylens-${t.key}.json`, 'application/json', JSON.stringify(out, null, 2));
}

/** Split a headline into masked rising lines. */
export const lines = (arr, d = 0) =>
  arr.map((l, i) => `<span class="ln" style="--i:${i};--d:${d}s"><span>${l}</span></span>`).join('');

/** Interval bar markup: scale lo..hi, marker for the prediction, band for the 90% interval. */
export function intervalBar(c, lo, hi) {
  const p = (v) => ((v - lo) / (hi - lo)) * 100;
  return `<span class="ibar" role="img" aria-label="Predicted ${c.pred}, 90 percent interval ${c.low} to ${c.high}">
    <i class="iv" style="left:${p(c.low)}%;width:${p(c.high) - p(c.low)}%"></i><i class="pt" style="left:${p(c.pred)}%"></i></span>`;
}

export function scaleOf(t) {
  let lo = Infinity, hi = -Infinity;
  for (const c of t.candidates) { lo = Math.min(lo, c.low); hi = Math.max(hi, c.high); }
  return [Math.floor(lo * 2) / 2, Math.ceil(hi * 2) / 2];
}

const AA_MASS = { A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, E: 129.1155, Q: 128.1307, G: 57.0519, H: 137.1411,
  I: 113.1594, L: 113.1594, K: 128.1741, M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132, Y: 163.1760, V: 99.1326 };

/** Validate a pasted protein sequence (FASTA header allowed). */
export function parseSequence(raw) {
  const text = raw.split(/\r?\n/).filter((l) => !l.startsWith('>')).join('').replace(/\s+/g, '').toUpperCase();
  if (!text) return { ok: false, msg: 'Paste a protein sequence in one-letter codes.' };
  const bad = [...new Set(text.replace(/[ACDEFGHIKLMNPQRSTVWY]/g, '').split(''))];
  if (bad.length) return { ok: false, msg: `Not amino acid letters: ${bad.slice(0, 6).join(' ')}. Use the 20 standard one-letter codes.` };
  if (text.length < 30) return { ok: false, msg: `Only ${text.length} residues. A target needs at least 30.` };
  if (text.length > 5000) return { ok: false, msg: `${fmt(text.length)} residues is above the 5,000 limit.` };
  let mass = 18.015;
  const comp = {};
  for (const ch of text) { mass += AA_MASS[ch]; comp[ch] = (comp[ch] || 0) + 1; }
  return { ok: true, length: text.length, mass_kda: mass / 1000, comp, seq: text };
}
