import { D, h, $, $$, icon, log, nf, segmented, splitter, findCandidate, cleanSvg, NOV, feasLabel, nodeCounts, parseNeighbour, intervalBar, reduced } from './util.js';
import { setCrumbs } from './main.js';

export const workspace = true;

export function mount(root, arg) {
  let T, c, mode = '3d', conf = 0, viewer = null, vmod = null, protLoaded = false;
  const grid = h('div', { class: 'ws-grid', 'data-k': 'cand' });
  const left = h('section', { class: 'panel', 'aria-label': 'Facts' }), mid = h('section', { class: 'panel', 'aria-label': 'Structure viewer' }), right = h('section', { class: 'panel', 'aria-label': 'Provenance and reasoning' });
  const g1 = h('div', { class: 'gut' }), g2 = h('div', { class: 'gut' }); grid.style.setProperty('--a', '290px'); grid.style.setProperty('--b', '350px');
  grid.append(left, g1, mid, g2, right); root.append(grid);
  splitter(g1, grid, '--a', 'left', 230, 440); splitter(g2, grid, '--b', 'right', 280, 520);

  const lb = h('div', { class: 'pb' }), rb = h('div', { class: 'pb' });
  left.append(h('div', { class: 'ph' }, h('h2', {}, 'Facts')), lb); right.append(h('div', { class: 'ph' }, h('h2', {}, 'Provenance and why')), rb);
  const vwr = h('div', { class: 'vwr' }), cap = h('div', { class: 'vcap' }), tools = h('div', { class: 'vtools' });
  mid.append(tools, vwr); vwr.append(cap);
  const mol2d = h('div', { class: 'mol2d mol' }); vwr.append(mol2d);

  const modeSeg = () => segmented([{ v: '2d', label: '2D' }, { v: '3d', label: '3D conformer' }, ...(T.structure ? [{ v: 'prot', label: 'Target protein' }] : [])], mode, (v) => { mode = v; paintViewer(); log('sel', `viewer: ${v}`); }, 'Viewer mode');
  let segEl = null;

  function paintTools() {
    tools.textContent = ''; segEl = modeSeg(); tools.append(segEl);
    if (mode === '3d') {
      const n = c.conformer.confs.length; tools.append(h('div', { class: 'seg', role: 'group', 'aria-label': 'Conformer' }, ...c.conformer.confs.map((_, i) => h('button', { type: 'button', class: 'seg-b', 'aria-selected': i === conf, title: `relative energy ${nf(c.conformer.rel_energy[i], 2)}`, onclick: () => { conf = i; viewer.showMolecule(c.conformer, i); paintTools(); paintCap(); log('sel', `conformer ${i + 1} of ${n}`); } }, `Conf ${i + 1}`))));
    }
    if (mode !== '2d') tools.append(h('span', { class: 'spacer' }), h('button', { class: 'btn sm', type: 'button', onclick: () => viewer?.setAuto(!viewer.auto) }, 'Spin'), h('button', { class: 'btn sm', type: 'button', onclick: () => viewer?.reset() }, 'Reset'));
  }
  function paintCap() {
    cap.textContent = '';
    if (mode === '2d') cap.append(h('div', { class: 'note' }, 'Two-dimensional depiction of the SMILES. Atom positions are drawn for readability, not measured.'));
    else if (mode === '3d') cap.append(h('div', { class: 'note warn' }, h('b', {}, 'Computed shape, not a binding pose. '), `${c.conformer.method} conformer ${conf + 1} of ${c.conformer.confs.length} (relative energy ${nf(c.conformer.rel_energy[conf], 2)}). It was generated in isolation and has not been confirmed experimentally.`));
    else { const s = T.structure; cap.append(h('div', { class: 'note warn' }, h('b', {}, 'Experimental structure of the target with a known ligand. '), `PDB ${s.pdb_id} (${s.method.toLowerCase()}, ${nf(s.resolution, 1)} \u00c5), chain ${s.chain}; the bright molecule is the crystallised ligand ${s.ligand_id}, not a candidate. Candidates were not docked.`)); }
  }
  async function ensureViewer() { if (viewer) return; vmod ||= await import('./viewer.js'); viewer = vmod.createViewer(vwr); }
  async function paintViewer() {
    paintTools(); paintCap(); mol2d.style.display = mode === '2d' ? '' : 'none'; if (mode === '2d') { mol2d.innerHTML = cleanSvg(c.svg); viewer?.destroy(); viewer = null; return; }
    viewer?.destroy(); viewer = null; await ensureViewer(); vwr.querySelector('canvas').style.display = '';
    if (mode === '3d') viewer.showMolecule(c.conformer, conf); else viewer.showProtein(T.structure);
  }

  function prop(label, val, hint) { return h('div', { class: 'prop' }, h('span', {}, label), h('span', { class: 'v' }, val), hint ? h('span', { class: 'h' }, hint) : null); }
  function paintLeft() {
    const lo = Math.floor(Math.min(...T.candidates.map((x) => x.low))), hi = Math.ceil(Math.max(...T.candidates.map((x) => x.high))), med = T.evidence.median_pact, w = c.high - c.low;
    lb.textContent = ''; lb.append(
      h('div', { class: 'lbl' }, 'Shortlist rank'), h('div', { class: 'rank-strip', style: 'margin:6px 0 14px' }, T.candidates.map((x) => h('button', { class: 'rk', type: 'button', 'aria-current': x.id === c.id, title: x.id, onclick: () => { location.hash = '#/candidate/' + x.id; } }, x.rank))),
      h('div', { class: 'mono', style: 'font-size:13px' }, c.id), h('div', { style: 'display:flex;align-items:flex-end;gap:10px;margin:8px 0 2px' }, h('span', { class: 'big-num', style: 'font-size:48px' }, nf(c.pred, 1)), h('span', { class: 'mono dim', style: 'padding-bottom:5px' }, T.unit)),
      h('div', { class: 'mono dim', style: 'font-size:12px' }, `90% prediction interval ${nf(c.low, 2)} to ${nf(c.high, 2)} (width ${nf(w, 1)})`), h('div', { style: 'margin:10px 0 4px;overflow:hidden' }, intervalBar(c, lo, hi, med)),
      h('div', { class: 'faint mono', style: 'font-size:11px;margin-bottom:12px' }, `axis ${lo} to ${hi} \u00b7 dashed = median known active ${nf(med, 2)}`),
      h('div', { style: 'display:flex;gap:6px;flex-wrap:wrap;margin-bottom:10px' }, h('span', { class: 'badge ' + (c.novelty === 'potentially_novel' ? 'ok' : 'warn') }, NOV[c.novelty] || c.novelty), h('span', { class: 'badge ' + (c.feasibility === 'passed' ? 'ok' : 'warn') }, feasLabel(c.feasibility))),
      prop('Synthetic accessibility', nf(c.sa, 1), '1 easy to 10 hard; runs reject above 6'), prop('QED', nf(c.qed, 2), 'Drug-likeness, 0 to 1'), prop('Molecular weight', c.mw), prop('logP', nf(c.logp, 1)), prop('TPSA', c.tpsa), prop('Generated by', c.method), prop('Ensemble spread', nf(c.spread, 2), 'Disagreement between model members'));
  }
  function paintRight() {
    const nb = parseNeighbour(c), nc = nodeCounts(T); const m = T.model; rb.textContent = '';
    rb.append(h('div', { class: 'lbl' }, 'Provenance'), h('ul', { class: 'prov', style: 'margin-top:10px' },
      h('li', {}, h('b', {}, 'Target'), ' ', T.name.replace(/ \(.*/, ''), h('div', { class: 'faint mono' }, `${T.accession} \u00b7 ${T.chembl}`)),
      h('li', {}, h('b', {}, 'Evidence'), ' ', h('span', { class: 'm' }, nf(nc[1].n)), ' measured compounds (ChEMBL)'),
      h('li', {}, h('b', {}, 'Model'), ` ${m.status}; Spearman `, h('span', { class: 'm' }, `${nf(m.spearman, 2)} [${nf(m.spearman_ci[0], 2)}, ${nf(m.spearman_ci[1], 2)}]`)),
      h('li', {}, h('b', {}, 'Generated'), ` as ${c.method}; one of `, h('span', { class: 'm' }, nf(nc[3].n)), ' structures made in this run'),
      h('li', {}, h('b', {}, 'Filtered'), ' passed structure rules (', h('span', { class: 'm' }, nf(nc[4].n)), ' passed)'),
      h('li', {}, h('b', {}, 'Novelty'), ` ${NOV[c.novelty] || c.novelty}; one of `, h('span', { class: 'm' }, nf(nc[6].n)), ' top candidates checked against ChEMBL and PubChem'),
      h('li', {}, h('b', {}, 'Selected'), ' by the diversity selector as one of ', h('span', { class: 'm' }, nc[7].n)),
      h('li', {}, h('b', {}, 'Run'), h('div', { class: 'faint mono', style: 'word-break:break-all' }, T.run))),
      h('div', { class: 'lbl', style: 'margin-top:8px' }, 'Why it ranked here'), h('p', { class: 'dim', style: 'margin:8px 0' }, c.why),
      h('dl', { class: 'kv' }, h('dt', {}, 'Nearest training compound'), h('dd', {}, nf(c.nearest_training_similarity, 2)), h('dt', {}, 'Nearest shortlisted'), h('dd', {}, nb ? h('a', { href: '#/candidate/' + nb.id }, `${nb.id.slice(-5)} \u00b7 ${nf(nb.sim, 2)}`) : nf(c.nearest_shortlisted_similarity, 2))),
      h('div', { class: 'lbl', style: 'margin-top:18px' }, 'Limitations'), h('ul', { class: 'dim', style: 'padding-left:18px;margin:8px 0 0' },
        h('li', {}, `The potency is a model estimate. The interval spans ${nf(c.high - c.low, 1)} ${T.unit} units; the true value could lie anywhere in it, or outside it.`),
        h('li', {}, m.beats_nearest_neighbour ? 'The model beats a nearest-neighbour baseline on RMSE, but this is still validation on known compounds, not on this molecule.' : `A nearest-neighbour baseline (RMSE ${nf(m.rmse_nearest_neighbour_baseline, 2)}) is as good as the model (${nf(m.rmse, 2)}).`),
        h('li', {}, 'Predicted affinity does not establish efficacy, selectivity or safety.'),
        h('li', {}, 'The 3D shape is computed, not an experimental structure or a binding pose.'),
        h('li', {}, '"Potentially novel" means not found in the databases searched; it does not prove the compound is unknown.')),
      h('div', { class: 'ctrl-row', style: 'margin-top:16px' }, h('a', { class: 'btn sm', href: '#/results/' + T.key }, 'Back to shortlist')));
  }
  function setCand(id) {
    const f = findCandidate(id) || { t: D.targets[0], c: D.targets[0].candidates[0] }; const prevT = T; T = f.t; c = f.c; conf = 0;
    if (prevT !== T && mode === 'prot' && !T.structure) mode = '3d';
    setCrumbs([{ label: 'AffinityLens', href: '#/' }, { label: 'Results', href: '#/results/' + T.key }, { label: `${c.id} \u00b7 rank ${c.rank}` }]);
    paintLeft(); paintRight(); log('sel', `candidate ${c.id} (rank ${c.rank}, ${nf(c.pred, 1)} ${T.unit})`);
  }
  setCand(arg);
  paintViewer();
  return {
    destroy() { viewer?.destroy(); },
    async update(a) {
      const prev = c; setCand(a); if (c === prev) return;
      if (mode === '2d') { mol2d.style.opacity = 0; setTimeout(() => { mol2d.innerHTML = cleanSvg(c.svg); mol2d.style.opacity = 1; }, 160); paintTools(); paintCap(); }
      else if (mode === '3d') { paintTools(); paintCap(); viewer?.showMolecule(c.conformer, 0); } else paintTools();
    },
  };
}
