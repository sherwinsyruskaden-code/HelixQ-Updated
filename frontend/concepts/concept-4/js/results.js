import { D, $, $$, esc, fmt, int, pipe, target, cleanSvg, blobRadius, rangeBar, download, toast, noveltyShort, NOVELTY, warnings } from './util.js';

const sel = new Set();
export const modelNote = (t) => {
  const m = t.model;
  return `Spearman ${fmt(m.spearman)} [${fmt(m.spearman_ci[0])}, ${fmt(m.spearman_ci[1])}] and RMSE ${fmt(m.rmse)} [${fmt(m.rmse_ci[0])}, ${fmt(m.rmse_ci[1])}] on held-out scaffold groups (${int(m.n_compounds)} compounds). Mean-only baseline RMSE ${fmt(m.rmse_train_mean_baseline)}; nearest-neighbour baseline ${fmt(m.rmse_nearest_neighbour_baseline)}. ${m.beats_nearest_neighbour ? 'The model beats the nearest-neighbour baseline.' : 'The model does not beat the nearest-neighbour baseline, so treat its ranking with caution.'}`;
};
function exportCsv(t) {
  const cols = ['rank', 'id', 'smiles', `predicted_${t.unit}`, 'low_90', 'high_90', 'novelty', 'feasibility', 'sa_score', 'qed', 'mw', 'logp', 'tpsa', 'method', 'why'];
  const q = (v) => `"${String(v).replace(/"/g, '""')}"`;
  const rows = t.candidates.map((c) => [c.rank, c.id, c.smiles, c.pred, c.low, c.high, c.novelty, c.feasibility, c.sa, c.qed, c.mw, c.logp, c.tpsa, c.method, c.why].map(q).join(','));
  download(`affinitylens_${t.key}_shortlist.csv`, 'text/csv', [cols.join(','), ...rows].join('\n'));
}
function exportJson(t) {
  const out = { note: D.note, target: { key: t.key, disease: t.disease, name: t.name, accession: t.accession, chembl: t.chembl, unit: t.unit }, run: t.run, model: t.model, candidates: t.candidates.map(({ svg, conformer, ...c }) => c) };
  download(`affinitylens_${t.key}_shortlist.json`, 'application/json', JSON.stringify(out, null, 2));
}

export function mount(root, key) {
  const t = target(key);
  if (!t) { root.innerHTML = '<div class="wrap-n"><h1>Target not found</h1><a class="btn btn-coral" href="#/">Home</a></div>'; return {}; }
  const unit = t.unit; const tray = $('#tray');
  const card = (c) => `<article class="pebble" data-r style="--rad:${blobRadius(c.id)}" id="p-${c.id}">
    <div class="pb-top"><span class="rank mono">#${c.rank}</span><span class="mono pid">${esc(c.id)}</span></div>
    <a class="mol" href="#/candidate/${c.id}" aria-label="Open details for ${c.id}">${cleanSvg(c.svg)}</a>
    <div class="pot"><div class="pot-n"><b>${fmt(c.pred, 1)}</b><span class="mono">predicted ${unit}</span></div><p class="mono small">90 % interval ${fmt(c.low)} to ${fmt(c.high)}</p>${rangeBar(t, c)}</div>
    <div class="chips"><span class="chip good" title="${esc(NOVELTY[c.novelty])}">${noveltyShort(c.novelty)}</span><span class="chip ${c.feasibility === 'passed' ? 'good' : 'warn'}">${c.feasibility === 'passed' ? 'Passed structure rules' : esc(c.feasibility)}</span>${warnings(c) ? `<span class="chip warn">Warnings: ${esc(warnings(c))}</span>` : ''}<span class="chip lil">${esc(c.method.replace('analogue: ', ''))}</span></div>
    <p class="why">${esc(c.why)}</p>
    <div class="pb-foot"><a class="link" href="#/candidate/${c.id}">Open details</a><label class="cmp"><input type="checkbox" data-id="${c.id}" ${sel.has(c.id) ? 'checked' : ''}><span>Compare</span></label></div></article>`;
  root.innerHTML = `<div class="wrap results">
    <nav class="crumbs mono" aria-label="Breadcrumb"><a href="#/">Home</a> / <a href="#/discover/${t.key}">Discover</a> / Shortlist</nav>
    <header class="r-head">
      <p class="eyebrow mono">Shortlist from a real run, ${esc(t.run)}</p>
      <h1>${esc(t.disease)}: ten candidates</h1>
      <p class="lede">${esc(t.name)}. Higher ${unit} means stronger predicted binding. A value of 9 corresponds to about 1 nM. These are model estimates, not measurements.</p>
      <div class="seg" role="group" aria-label="Choose target" id="rseg">${D.targets.map((x) => `<a class="seg-b ${x.key === t.key ? 'on' : ''}" href="#/results/${x.key}" ${x.key === t.key ? 'aria-current="page"' : ''}>${esc(x.disease)}</a>`).join('')}<i class="seg-thumb" aria-hidden="true"></i></div>
    </header>
    <aside class="honest-box" style="--rad:${blobRadius('hb', 14, 24)}"><h2>How far to trust this model</h2><p>${modelNote(t)}</p></aside>
    <div class="toolbar"><p class="small mono" id="selinfo">Select 2 to 4 pebbles to compare.</p><div class="row"><button class="btn btn-ghost btn-sm" id="cmp-open" disabled>Compare selected</button><button class="btn btn-ghost btn-sm" id="csv">Export CSV</button><button class="btn btn-ghost btn-sm" id="json">Export JSON</button></div></div>
    <div class="masonry">${t.candidates.map(card).join('')}</div>
    <p class="legend small mono"><i class="lg-int"></i> 90 % interval <i class="lg-dot"></i> predicted <i class="lg-med"></i> median known active (${t.evidence.median_pact}). Potentially novel means not found in the databases searched.</p>
  </div>
  <dialog class="cmp-dlg" id="cmp-dlg" aria-labelledby="cmp-h"><form method="dialog"><button class="x" aria-label="Close comparison">Close</button></form><h2 id="cmp-h">Comparison</h2><div class="cmp-scroll" id="cmp-body"></div></dialog>`;

  const seg = $('#rseg', root), thumb = $('.seg-thumb', seg);
  const mv = () => { const b = $('.seg-b.on', seg); thumb.style.cssText = `width:${b.offsetWidth}px;transform:translateX(${b.offsetLeft}px)`; };
  requestAnimationFrame(mv); document.fonts?.ready.then(mv);

  const open = $('#cmp-open', root), info = $('#selinfo', root);
  const mine = () => [...sel].filter((id) => t.candidates.some((c) => c.id === id));
  function refresh() {
    const ids = mine(); open.disabled = ids.length < 2;
    info.textContent = ids.length ? `${ids.length} selected (max 4).` : 'Select 2 to 4 pebbles to compare.';
    $$('.pebble', root).forEach((p) => p.classList.toggle('picked', ids.includes(p.id.slice(2))));
    tray.hidden = ids.length === 0; tray.innerHTML = ids.length ? `<span class="mono">${ids.length} to compare</span><button class="btn btn-coral btn-sm" id="tray-go" ${ids.length < 2 ? 'disabled' : ''}>Compare</button><button class="btn btn-ghost btn-sm" id="tray-clear">Clear</button>` : '';
  }
  root.addEventListener('change', (e) => {
    const cb = e.target.closest('input[data-id]'); if (!cb) return;
    if (cb.checked && mine().length >= 4) { cb.checked = false; toast('You can compare up to four candidates.'); return; }
    cb.checked ? sel.add(cb.dataset.id) : sel.delete(cb.dataset.id); refresh();
  });
  const dlg = $('#cmp-dlg', root);
  function openCmp() {
    const cs = mine().map((id) => t.candidates.find((c) => c.id === id)); if (cs.length < 2) return;
    const row = (l, f) => `<tr><th scope="row">${l}</th>${cs.map((c) => `<td>${f(c)}</td>`).join('')}</tr>`;
    $('#cmp-body', root).innerHTML = `<table class="cmp-t"><thead><tr><td></td>${cs.map((c) => `<th scope="col"><a href="#/candidate/${c.id}" class="mono">${c.id}</a></th>`).join('')}</tr></thead><tbody>
      ${row('Structure', (c) => `<div class="mol sm">${cleanSvg(c.svg)}</div>`)}${row('Rank', (c) => '#' + c.rank)}${row(`Predicted ${unit}`, (c) => `<b>${fmt(c.pred, 2)}</b>`)}${row('90 % interval', (c) => `${fmt(c.low)} to ${fmt(c.high)}${rangeBar(t, c)}`)}
      ${row('Novelty', (c) => noveltyShort(c.novelty))}${row('Structure rules', (c) => esc(c.feasibility))}${row('MW / logP / TPSA', (c) => `${c.mw} / ${c.logp} / ${c.tpsa}`)}${row('QED / SA score', (c) => `${c.qed} / ${c.sa}`)}${row('Similarity to nearest training compound', (c) => c.nearest_training_similarity)}${row('Similarity to nearest shortlisted', (c) => c.nearest_shortlisted_similarity)}${row('Method', (c) => esc(c.method))}</tbody></table>
      <p class="small">Overlapping intervals mean the model cannot separate those candidates on potency.</p>`;
    dlg.showModal();
  }
  const trayHandler = (e) => { if (e.target.id === 'tray-go') openCmp(); if (e.target.id === 'tray-clear') { sel.clear(); $$('input[data-id]', root).forEach((c) => (c.checked = false)); refresh(); } };
  tray.addEventListener('click', trayHandler);
  open.onclick = openCmp; $('#csv', root).onclick = () => { exportCsv(t); toast('CSV downloaded.'); }; $('#json', root).onclick = () => { exportJson(t); toast('JSON downloaded.'); };
  dlg.addEventListener('click', (e) => { if (e.target === dlg) dlg.close(); });
  refresh();
  return { destroy() { tray.removeEventListener('click', trayHandler); tray.hidden = true; tray.innerHTML = ''; if (dlg.open) dlg.close(); } };
}
