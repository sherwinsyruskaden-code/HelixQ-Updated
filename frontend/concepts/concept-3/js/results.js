import { D, h, $, $$, icon, log, nf, segmented, splitter, targetByKey, cleanSvg, NOV, feasLabel, nodeCounts, parseNeighbour, intervalBar, download, reduced } from './util.js';
import { setCrumbs } from './main.js';
import { createNetwork } from './network.js';

export const workspace = true;

export function mount(root, arg) {
  let T, view = 'table', sel = null, hov = null, cmp = []; let net = null, viewer = null, insMode = '2d';
  const grid = h('div', { class: 'ws-grid', 'data-k': 'res' });
  const left = h('section', { class: 'panel', 'aria-label': 'Run tree' }), mid = h('section', { class: 'panel', 'aria-label': 'Shortlist' }), right = h('section', { class: 'panel', 'aria-label': 'Inspector' });
  const g1 = h('div', { class: 'gut' }), g2 = h('div', { class: 'gut' });
  grid.append(left, g1, mid, g2, right); root.append(grid);
  splitter(g1, grid, '--a', 'left', 190, 400); splitter(g2, grid, '--b', 'right', 280, 560);

  // ---- left: run tree ----
  const lb = h('div', { class: 'pb' }); left.append(h('div', { class: 'ph' }, h('h2', {}, 'Run')), lb);
  function paintLeft() {
    const m = T.model, nc = nodeCounts(T); lb.textContent = '';
    lb.append(h('div', { class: 'lbl' }, 'Recorded run'), h('div', { class: 'mono', style: 'font-size:11px;word-break:break-all;margin:4px 0 12px' }, T.run),
      h('div', { class: 'lbl sec' }, 'Pipeline'), h('ul', { class: 'tree' }, T.stages.map((s, i) => h('li', { title: s.detail }, h('span', { class: 'i' }, i + 1), h('span', {}, nc[i].short), h('span', { class: 'n' }, nc[i].n != null ? nf(nc[i].n) : nc[i].text ? nf(m.spearman, 2) : '')))),
      h('div', { class: 'lbl sec', style: 'margin-top:14px' }, 'Model quality'),
      h('dl', { class: 'kv' }, h('dt', {}, 'Compounds'), h('dd', {}, nf(m.n_compounds)), h('dt', {}, 'Spearman'), h('dd', {}, `${nf(m.spearman, 2)} [${nf(m.spearman_ci[0], 2)}, ${nf(m.spearman_ci[1], 2)}]`), h('dt', {}, 'RMSE'), h('dd', {}, `${nf(m.rmse, 2)} [${nf(m.rmse_ci[0], 2)}, ${nf(m.rmse_ci[1], 2)}]`), h('dt', {}, 'Mean baseline'), h('dd', {}, nf(m.rmse_train_mean_baseline, 2)), h('dt', {}, 'Nearest-nbr baseline'), h('dd', {}, nf(m.rmse_nearest_neighbour_baseline, 2))),
      h('div', { class: m.beats_nearest_neighbour ? 'note' : 'note warn', style: 'margin-top:10px' }, m.beats_nearest_neighbour ? 'The model beats the nearest-neighbour baseline on RMSE.' : 'The nearest-neighbour baseline is as good as the model on RMSE here. Treat ranking differences as modest.'));
  }

  // ---- centre ----
  const seg = segmented([{ v: 'table', label: 'Table' }, { v: 'net', label: 'Network' }], view, (v) => { view = v; paintMid(); log('sel', `view: ${v}`); }, 'Results view');
  const sel1 = h('select', { class: 'btn sm', 'aria-label': 'Choose recorded run', onchange: (e) => { location.hash = '#/results/' + e.target.value; } }, D.targets.map((t) => h('option', { value: t.key }, t.disease)));
  const cmpBtn = h('button', { class: 'btn sm', type: 'button', onclick: () => toggleDrawer(true) }, 'Compare (0)');
  const body = h('div', { style: 'display:flex;flex-direction:column;flex:1;min-height:0;position:relative' });
  const drawer = h('div', { class: 'drawer', role: 'region', 'aria-label': 'Compare candidates' });
  mid.append(h('div', { class: 'ph' }, seg, sel1, h('span', { class: 'spacer' }), cmpBtn, h('button', { class: 'btn sm', type: 'button', onclick: () => exp('csv') }, icon('dl', 13), 'CSV'), h('button', { class: 'btn sm', type: 'button', onclick: () => exp('json') }, icon('dl', 13), 'JSON')), body);
  mid.append(drawer);

  function setSel(id, from) { sel = id; log('sel', `${id} selected${from ? ' (' + from + ')' : ''}`); sync(); paintInspector(); }
  function setHov(id) { if (hov === id) return; hov = id; sync(); }
  function sync() { $$('tbody tr', body).forEach((r) => { r.classList.toggle('hv', r.dataset.id === hov); r.classList.toggle('sel', r.dataset.id === sel); }); net?.setHover(hov); net?.setSelect(sel); net?.setCompare(new Set(cmp)); cmpBtn.textContent = `Compare (${cmp.length})`; cmpBtn.disabled = cmp.length < 2; }
  function toggleCmp(id, on) {
    const i = cmp.indexOf(id); if (on && i < 0) { if (cmp.length >= 4) { log('warn', 'compare is limited to 4 candidates'); sync(); return false; } cmp.push(id); } else if (!on && i >= 0) cmp.splice(i, 1);
    log('sel', `compare set: ${cmp.join(', ') || 'empty'}`); sync(); if (cmp.length < 2) toggleDrawer(false); else if (drawer.classList.contains('open')) paintDrawer(); return true;
  }
  function paintMid() {
    net?.destroy(); net = null; body.querySelectorAll('.tbl-wrap,.netw,.axis-note').forEach((e) => e.remove());
    const lo = Math.floor(Math.min(...T.candidates.map((c) => c.low)) * 2) / 2, hi = Math.ceil(Math.max(...T.candidates.map((c) => c.high)) * 2) / 2, med = T.evidence.median_pact;
    if (view === 'table') {
      const tb = h('tbody');
      T.candidates.forEach((c) => tb.append(h('tr', { 'data-id': c.id, tabindex: 0, onpointerenter: () => setHov(c.id), onpointerleave: () => setHov(null), onclick: () => setSel(c.id, 'table'), onkeydown: (e) => { if (e.key === 'Enter') setSel(c.id, 'table'); } },
        h('td', {}, h('input', { class: 'cb', type: 'checkbox', 'aria-label': `Compare ${c.id}`, checked: cmp.includes(c.id), onclick: (e) => { e.stopPropagation(); if (!toggleCmp(c.id, e.target.checked)) e.target.checked = false; } })),
        h('td', { class: 'mono' }, c.rank), h('td', {}, h('span', { class: 'thumb mol', html: cleanSvg(c.svg) })), h('td', { class: 'mono' }, c.id),
        h('td', { class: 'mono' }, h('b', {}, nf(c.pred, 1)), h('span', { class: 'faint' }, ` ${nf(c.low, 1)}\u2013${nf(c.high, 1)}`)), h('td', {}, intervalBar(c, lo, hi, med)),
        h('td', {}, h('div', { class: 'stk' }, h('span', { class: 'badge ' + (c.novelty === 'potentially_novel' ? 'ok' : 'warn') }, NOV[c.novelty] || c.novelty), h('span', { class: 'badge ' + (c.feasibility === 'passed' ? 'ok' : 'warn') }, feasLabel(c.feasibility)))),
        h('td', { class: 'mono' }, nf(c.sa, 1)), h('td', { class: 'mono' }, nf(c.qed, 2)))));
      body.append(h('div', { class: 'res-head axis-note faint mono', style: 'font-size:11px' }, `${T.unit}: bar = 90% prediction interval, bar tick = prediction, dashed line = median known active (${nf(med, 2)}). Axis ${lo} to ${hi}.`),
        h('div', { class: 'tbl-wrap' }, h('table', { class: 'dt' }, h('thead', {}, h('tr', {}, ['', '#', 'Structure', 'ID', `Pred. ${T.unit} [90%]`, 'Interval', 'Status', 'SA', 'QED'].map((x) => h('th', { scope: 'col' }, x)))), tb)));
    } else {
      const seen = new Set(), edges = [];
      T.candidates.forEach((c) => { const n = parseNeighbour(c); if (!n) return; const k = [c.id, n.id].sort().join('|'); if (seen.has(k)) return; seen.add(k); edges.push({ a: c.id, b: n.id, sim: n.sim }); });
      const host = h('div', { class: 'netw' }); host.append(h('div', { class: 'net-leg' }, h('span', {}, 'Node size = predicted potency'), h('span', {}, 'Edge = most similar other shortlisted candidate, labelled with the reported structural similarity'), h('span', {}, 'Distances are schematic: only these nearest-neighbour values are available'), h('span', {}, 'Dashed lime ring = in compare set')));
      body.append(host); net = createNetwork(host, { nodes: T.candidates, edges }, { onHover: setHov, onSelect: (id) => setSel(id, 'network') });
    }
    sync();
  }

  // compare drawer
  function toggleDrawer(on) { if (on) paintDrawer(); drawer.classList.toggle('open', on && cmp.length >= 2); }
  function paintDrawer() {
    const cs = cmp.map((id) => T.candidates.find((c) => c.id === id)); drawer.textContent = '';
    drawer.append(h('div', { class: 'ph' }, h('h3', {}, `Compare ${cs.length} candidates`), h('span', { class: 'spacer' }), h('button', { class: 'ibtn', type: 'button', 'aria-label': 'Close compare drawer', onclick: () => toggleDrawer(false) }, icon('x'))),
      h('div', { class: 'cmp', style: 'flex:1;min-height:0' }, cs.map((c) => { const nb = parseNeighbour(c); return h('div', {}, h('div', { class: 'mono', style: 'font-weight:500' }, `#${c.rank} ${c.id}`), h('div', { class: 'mol', html: cleanSvg(c.svg) }),
        h('dl', { class: 'kv' }, h('dt', {}, 'Predicted'), h('dd', {}, `${nf(c.pred, 1)} [${nf(c.low, 1)}, ${nf(c.high, 1)}]`), h('dt', {}, 'SA / QED'), h('dd', {}, `${nf(c.sa, 1)} / ${nf(c.qed, 2)}`), h('dt', {}, 'MW / logP'), h('dd', {}, `${c.mw} / ${nf(c.logp, 1)}`), h('dt', {}, 'Novelty'), h('dd', {}, NOV[c.novelty] || c.novelty), h('dt', {}, 'Nearest shortlisted'), h('dd', {}, nb ? `${nb.id.slice(-5)} \u00b7 ${nf(nb.sim, 2)}` : '\u2013')),
        h('a', { class: 'btn sm', style: 'margin-top:10px', href: '#/candidate/' + c.id }, 'Open detail')); })));
    requestAnimationFrame(() => drawer.classList.add('open'));
  }

  function exp(kind) {
    const rows = T.candidates.map((c) => ({ rank: c.rank, id: c.id, smiles: c.smiles, [`predicted_${T.unit}`]: c.pred, interval_90_low: c.low, interval_90_high: c.high, novelty: c.novelty, feasibility: c.feasibility, sa_score: c.sa, qed: c.qed, mw: c.mw, logp: c.logp, tpsa: c.tpsa, method: c.method, nearest_training_similarity: c.nearest_training_similarity, nearest_shortlisted_similarity: c.nearest_shortlisted_similarity }));
    if (kind === 'json') download(`${T.key}-shortlist.json`, JSON.stringify({ run: T.run, target: T.name, unit: T.unit, note: D.note, model: T.model, candidates: rows }, null, 2), 'application/json');
    else { const cols = Object.keys(rows[0]); const esc = (v) => /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : v; download(`${T.key}-shortlist.csv`, [cols.join(','), ...rows.map((r) => cols.map((c) => esc(r[c])).join(','))].join('\n'), 'text/csv'); }
    log('sys', `exported ${T.key}-shortlist.${kind} (${rows.length} rows, built in the browser)`);
  }

  // ---- inspector ----
  const ib = h('div', { class: 'pb' }); const insSeg = segmented([{ v: '2d', label: '2D' }, { v: '3d', label: '3D' }], insMode, (v) => { insMode = v; paintInspector(); }, 'Structure view');
  right.append(h('div', { class: 'ph' }, h('h2', {}, 'Inspector'), h('span', { class: 'spacer' }), insSeg), ib);
  function paintInspector() {
    const c = T.candidates.find((x) => x.id === sel); const keep3d = viewer && insMode === '3d' && ib.querySelector('.insp-mol[data-v]');
    if (!c) { ib.textContent = ''; ib.append(h('div', { class: 'empty' }, 'Select a candidate in the table or network.')); return; }
    const nb = parseNeighbour(c);
    if (!keep3d) { viewer?.destroy(); viewer = null; ib.textContent = ''; }
    const box = keep3d ? ib.querySelector('.insp-mol') : h('div', { class: 'insp-mol' + (insMode === '2d' ? ' mol' : ''), 'data-v': insMode });
    if (!keep3d) {
      if (insMode === '2d') box.innerHTML = cleanSvg(c.svg); else { viewer = createViewer3(box); }
      ib.append(h('div', { style: 'display:flex;align-items:baseline;gap:10px;margin-bottom:10px' }, h('span', { class: 'lbl' }, `Rank ${c.rank}`), h('b', { class: 'mono', id: 'ins-id' }, c.id)), box, h('div', { id: 'ins-body' }));
    }
    if (insMode === '3d' && viewer) { viewer.showMolecule(c.conformer, 0); }
    const b = $('#ins-body', ib); b.textContent = '';
    b.append(insMode === '3d' ? h('div', { class: 'note', style: 'margin-top:8px' }, h('b', {}, 'Computed shape, not a binding pose. '), `${c.conformer.method} conformer; no protein is involved.`) : '',
      h('div', { style: 'display:flex;align-items:flex-end;gap:12px;margin:14px 0 4px' }, h('span', { class: 'big-num' }, nf(c.pred, 1)), h('span', { class: 'mono dim', style: 'padding-bottom:3px' }, `${T.unit} predicted`)),
      h('div', { class: 'mono dim', style: 'font-size:12px;margin-bottom:10px' }, `90% interval ${nf(c.low, 2)} to ${nf(c.high, 2)}`),
      h('div', { style: 'display:flex;gap:6px;flex-wrap:wrap;margin-bottom:12px' }, h('span', { class: 'badge ' + (c.novelty === 'potentially_novel' ? 'ok' : 'warn') }, NOV[c.novelty] || c.novelty), h('span', { class: 'badge ' + (c.feasibility === 'passed' ? 'ok' : 'warn') }, feasLabel(c.feasibility))),
      h('dl', { class: 'kv' }, h('dt', {}, 'Method'), h('dd', {}, c.method), h('dt', {}, 'SA score'), h('dd', {}, nf(c.sa, 1)), h('dt', {}, 'QED'), h('dd', {}, nf(c.qed, 2)), h('dt', {}, 'MW / logP / TPSA'), h('dd', {}, `${c.mw} / ${nf(c.logp, 1)} / ${c.tpsa}`), h('dt', {}, 'Nearest training'), h('dd', {}, nf(c.nearest_training_similarity, 2)), h('dt', {}, 'Nearest shortlisted'), h('dd', {}, nb ? `${nb.id.slice(-5)} \u00b7 ${nf(nb.sim, 2)}` : nf(c.nearest_shortlisted_similarity, 2))),
      h('p', { class: 'dim', style: 'margin:14px 0' }, c.why), h('div', { class: 'ctrl-row' }, h('a', { class: 'btn pri sm', href: '#/candidate/' + c.id }, 'Open detail'), h('button', { class: 'btn sm', type: 'button', onclick: () => { const on = !cmp.includes(c.id); toggleCmp(c.id, on); $$('input.cb', body).forEach((x) => { x.checked = cmp.includes(x.closest('tr').dataset.id); }); } }, cmp.includes(c.id) ? 'Remove from compare' : 'Add to compare')));
    $('#ins-id', ib).textContent = c.id; ib.querySelector('.lbl').textContent = `Rank ${c.rank}`;
  }
  let createViewer3 = () => null;

  function load(key) {
    T = targetByKey(key); view = view; cmp = []; sel = T.candidates[0].id; sel1.value = T.key;
    setCrumbs([{ label: 'AffinityLens', href: '#/' }, { label: 'Results', href: '#/results/' + T.key }, { label: T.name.replace(/ \(.*/, '') }]);
    paintLeft(); paintMid(); toggleDrawer(false); viewer?.destroy(); viewer = null; paintInspector(); log('sys', `results: ${T.run} · ${T.candidates.length} candidates`);
  }
  import('./viewer.js').then((m) => { createViewer3 = (box) => m.createViewer(box); if (insMode === '3d') paintInspector(); });
  load(arg || D.targets[0].key);
  return { destroy() { net?.destroy(); viewer?.destroy(); }, update(a) { if (a && a !== T.key) load(a); } };
}
