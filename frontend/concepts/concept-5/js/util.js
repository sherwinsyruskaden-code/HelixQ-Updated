export const D = window.AL_DATA;
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];
export const clamp = (v, a = 0, b = 1) => Math.min(b, Math.max(a, v));
export const lerp = (a, b, t) => a + (b - a) * t;
export const smooth = (t) => t * t * (3 - 2 * t);
export const reduced = () => matchMedia('(prefers-reduced-motion: reduce)').matches;
export const coarse = () => matchMedia('(pointer: coarse)').matches;
export const esc = (s) => String(s).replace(/[&<>"']/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
export const fmt = (n, d = 0) => Number(n).toLocaleString('en-GB', { minimumFractionDigits: d, maximumFractionDigits: d });
export const f2 = (n) => Number(n).toFixed(2);
export const f1 = (n) => Number(n).toFixed(1);

export const targets = D.targets;
export const byKey = (k) => targets.find((t) => t.key === k);
export const findCandidate = (id) => {
  for (const t of targets) { const c = t.candidates.find((x) => x.id === id); if (c) return { t, c }; }
  return null;
};
export const pad2 = (n) => String(n).padStart(2, '0');

export const state = {
  key: sessionStorage.getItem('al5.key') || 'covid19_mpro',
  compare: JSON.parse(sessionStorage.getItem('al5.cmp') || '[]'),
};
export function setKey(k) { state.key = k; sessionStorage.setItem('al5.key', k); }
export function setCompare(a) { state.compare = a; sessionStorage.setItem('al5.cmp', JSON.stringify(a)); }

export const NOVELTY = {
  potentially_novel: 'Potentially novel: not found in the databases searched',
  insufficient_evidence: 'Insufficient evidence',
  exact_known: 'Exact match: already known',
};
export const noveltyShort = (n) => (n === 'potentially_novel' ? 'Not found in ChEMBL/PubChem' : n.replace(/_/g, ' '));
export const FEAS = { passed: 'Passed structure rules' };

/* real counts parsed from each stage's own detail text */
export function stageCounts(t) {
  const S = t.stages;
  const num = (s, re) => { const m = s.match(re); return m ? Number(m[1]) : null; };
  const gen = S[3];
  const filt = S[4];
  const pred = S[5];
  const nov = S[6];
  const sel = S[7];
  const unique = gen.unique_valid;
  const pass = num(filt.detail, /(\d+) pass/);
  const rejected = num(filt.detail, /(\d+) rejected/);
  const scored = num(pred.detail, /(\d+) compounds scored/);
  const checked = num(nov.detail, /(\d+) top candidates checked/);
  return {
    evidence: t.model.n_compounds, generated: gen.generated, duplicate: gen.duplicate, unique,
    pass, rejected, scored, checked, pool: sel.pool, shortlisted: sel.k,
  };
}

/* element tables */
export const ELEM = {
  1: ['H', 'hydrogen'], 6: ['C', 'carbon'], 7: ['N', 'nitrogen'], 8: ['O', 'oxygen'], 9: ['F', 'fluorine'],
  15: ['P', 'phosphorus'], 16: ['S', 'sulfur'], 17: ['Cl', 'chlorine'], 35: ['Br', 'bromine'],
};
export const ELEM_COL = { 6: 0xece7d6, 7: 0xd7ff3a, 8: 0xff3b1f, 9: 0x7fe9ff, 15: 0xffa63a, 16: 0xffd83a, 17: 0x45f0a0, 35: 0xc48a5a };
export const ELEM_R = { 6: 0.36, 7: 0.34, 8: 0.33, 9: 0.3, 15: 0.46, 16: 0.46, 17: 0.44, 35: 0.52 };

export function download(name, text, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = Object.assign(document.createElement('a'), { href: url, download: name });
  document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}
export function csvCell(v) { const s = String(v ?? ''); return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s; }
export function candidateRow(t, c) {
  return {
    target: t.name, target_key: t.key, rank: c.rank, id: c.id, smiles: c.smiles,
    [`predicted_${t.unit}`]: c.pred, interval_90_low: c.low, interval_90_high: c.high, ensemble_spread: c.spread,
    novelty: c.novelty, feasibility: c.feasibility, synthetic_accessibility: c.sa, qed: c.qed,
    mw: c.mw, logp: c.logp, tpsa: c.tpsa, method: c.method,
    nearest_training_similarity: c.nearest_training_similarity, nearest_shortlisted_similarity: c.nearest_shortlisted_similarity,
    why: c.why,
  };
}
export function exportData(t, list, kind) {
  const rows = list.map((c) => candidateRow(t, c));
  const stamp = t.run;
  if (kind === 'json') {
    download(`affinitylens_${t.key}.json`, JSON.stringify({
      note: D.note, run: t.run, target: { key: t.key, name: t.name, organism: t.organism, accession: t.accession, chembl: t.chembl },
      model: t.model, candidates: rows,
      caveats: ['Predicted potency is a model estimate, not efficacy.', 'Intervals are 90 % prediction intervals.', 'Potentially novel = not found in the databases searched.'],
    }, null, 2), 'application/json');
  } else {
    const cols = Object.keys(rows[0]);
    const head = `# ${D.note} Run ${stamp}. Intervals are 90 %.`;
    download(`affinitylens_${t.key}.csv`, head + '\n' + cols.join(',') + '\n' + rows.map((r) => cols.map((k) => csvCell(r[k])).join(',')).join('\n') + '\n', 'text/csv');
  }
}
