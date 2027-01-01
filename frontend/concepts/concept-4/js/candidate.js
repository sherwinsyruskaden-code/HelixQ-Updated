import { D, $, $$, esc, fmt, int, findCandidate, cleanSvg, blobRadius, rangeBar, NOVELTY, noveltyShort, warnings, toast } from './util.js';
import { MolViewer, ProteinStem } from './mol3d.js';
import { modelNote } from './results.js';

export function mount(root, id) {
  const f = findCandidate(id);
  if (!f) { root.innerHTML = '<div class="wrap-n"><h1>Candidate not found</h1><a class="btn btn-coral" href="#/">Home</a></div>'; return {}; }
  const { t, c, i } = f, unit = t.unit, cf = c.conformer, prev = t.candidates[i - 1], next = t.candidates[i + 1];
  const span = c.high - c.low, fold = Math.pow(10, span);
  const nConf = cf.confs.length;
  root.innerHTML = `<div class="wrap cand">
    <nav class="crumbs mono" aria-label="Breadcrumb"><a href="#/">Home</a> / <a href="#/results/${t.key}">${esc(t.disease)} shortlist</a> / ${c.id}</nav>
    <header class="c-head"><p class="eyebrow mono">Rank ${c.rank} of ${t.candidates.length} for ${esc(t.disease)}</p><h1>${c.id}</h1>
      <div class="chips"><span class="chip good" title="${esc(NOVELTY[c.novelty])}">${noveltyShort(c.novelty)}</span><span class="chip ${c.feasibility === 'passed' ? 'good' : 'warn'}">${c.feasibility === 'passed' ? 'Passed structure rules' : esc(c.feasibility)}</span><span class="chip lil">${esc(c.method)}</span></div></header>
    <div class="c-grid">
      <section class="viewer-card" aria-label="Molecule viewer">
        <div class="viewer-bar"><div class="seg" role="group" aria-label="View mode" id="vm"><button class="seg-b on" data-m="3d" aria-pressed="true">3D</button><button class="seg-b" data-m="2d" aria-pressed="false">2D</button><i class="seg-thumb"></i></div>
          <div class="confs" id="confs">${cf.confs.map((_, k) => `<button class="chip-b ${k ? '' : 'on'}" data-k="${k}" aria-pressed="${!k}">Conformer ${k + 1}<small class="mono">${k ? '+' + fmt(cf.rel_energy[k]) : 'lowest'}</small></button>`).join('')}</div></div>
        <div class="viewer" style="--rad:${blobRadius('vw' + id, 30, 48)}"><div class="v3d" id="v3d"></div><div class="v2d" id="v2d" hidden>${cleanSvg(c.svg)}</div></div>
        <p class="viewer-note"><b>Computed shape, not a binding pose.</b> This ${esc(cf.method)} conformer is a generated geometry. It is not experimentally confirmed and does not show how the molecule would sit in a protein. ${nConf} conformers kept; energies are relative.</p>
        <p class="mono small">Drag to rotate, arrow keys when focused, double-click to reset.</p>
      </section>
      <section class="c-side">
        <div class="paper"><h2>Predicted potency</h2>
          <p class="big-n"><b>${fmt(c.pred, 2)}</b><span class="mono">${unit}</span></p>
          <p class="mono">90 % interval ${fmt(c.low)} to ${fmt(c.high)}</p>
          ${rangeBar(t, c, true)}
          <p class="small">The interval is ${fmt(span, 1)} log units wide, about a ${Math.round(fold)}-fold range in concentration.</p></div>
        <div class="paper"><h2>Molecular facts</h2><dl class="facts tight">
          <div><dt>Molecular weight</dt><dd class="mono">${c.mw}</dd></div><div><dt>logP</dt><dd class="mono">${c.logp}</dd></div><div><dt>TPSA</dt><dd class="mono">${c.tpsa}</dd></div><div><dt>QED</dt><dd class="mono">${c.qed}</dd></div><div><dt>SA score (1 easy, 10 hard)</dt><dd class="mono">${c.sa}</dd></div><div><dt>Heavy atoms</dt><dd class="mono">${cf.atoms.length}</dd></div></dl>
          <div class="smiles"><code class="mono" id="smi">${esc(c.smiles)}</code><button class="btn btn-ghost btn-sm" id="copy">Copy SMILES</button></div></div>
      </section>
    </div>
    <section class="mean two">
      <div class="paper" data-r><h2>What this means</h2><ul>
        <li>The model estimates a ${unit} of ${fmt(c.pred, 1)} for this structure, likely between ${fmt(c.low, 1)} and ${fmt(c.high, 1)}.</li>
        <li>That is ${c.pred > t.evidence.median_pact ? 'above' : 'below'} the median of the ${int(t.evidence.compounds)} measured compounds for this target (${t.evidence.median_pact}).</li>
        <li>It passed the structure rules and was ${c.novelty === 'potentially_novel' ? 'not found in the databases searched' : esc(noveltyShort(c.novelty).toLowerCase())}.</li></ul></div>
      <div class="paper warm" data-r data-i="2"><h2>What it does not mean</h2><ul>
        <li>It does not show the compound works. A predicted potency is not efficacy, selectivity or safety.</li>
        <li>Not found in the databases searched is not proof that nobody has made it.</li>
        <li>The 3D shape is not a binding pose. Nothing here has been made or tested.</li></ul></div>
    </section>
    <section class="why-sec paper" data-r><h2>Why it ranked here</h2><p>${esc(c.why)}</p>
      <dl class="facts tight"><div><dt>Origin</dt><dd>${esc(c.method)}</dd></div><div><dt>Nearest training compound</dt><dd class="mono">similarity ${c.nearest_training_similarity}</dd></div><div><dt>Nearest shortlisted compound</dt><dd class="mono">similarity ${c.nearest_shortlisted_similarity}</dd></div><div><dt>Structural warnings</dt><dd>${warnings(c) ? esc(warnings(c)) : 'None flagged'}</dd></div></dl>
      <p class="small"><b>Model quality for this target.</b> ${modelNote(t)}</p></section>
    ${t.structure ? `<section class="prot"><div><p class="eyebrow mono">The target</p><h2>Experimental structure of ${esc(t.structure.pdb_id)}</h2><p>${esc(t.structure.title)}. Resolved by ${esc(t.structure.method.toLowerCase())} at ${t.structure.resolution} Å, chain ${esc(t.structure.chain)}. The coral molecule is the ligand <b>${esc(t.structure.ligand_id)}</b> that was crystallised with the protein, not this candidate. Lilac dots mark atoms of the ${t.structure.n_pocket_residues} pocket residues. The backbone is the alpha-carbon trace as exported (${t.structure.ca.length} points).</p></div><figure class="stem-fig big"><canvas id="stem" aria-label="Rotating alpha-carbon trace of ${esc(t.structure.pdb_id)}. Drag to turn."></canvas></figure></section>` : `<section class="prot none paper"><h2>Target structure</h2><p>No experimental structure of this target was exported for the preview. Candidates are never shown docked into a protein.</p></section>`}
    <section class="limits paper"><h2>Limitations</h2><ul><li>Predictions come from a model trained on ${int(t.model.n_compounds)} measured compounds and apply best to chemistry similar to them.</li><li>No docking, free-energy or wet-lab result supports this candidate.</li><li>Synthetic accessibility and PAINS checks are computational screens, not proof of makeability.</li></ul></section>
    <nav class="c-nav" aria-label="Neighbouring candidates">${prev ? `<a class="btn btn-ghost" href="#/candidate/${prev.id}">Previous: ${prev.id}</a>` : '<span></span>'}<a class="btn btn-ghost" href="#/results/${t.key}">All ten</a>${next ? `<a class="btn btn-coral" href="#/candidate/${next.id}">Next: ${next.id}</a>` : '<span></span>'}</nav>
  </div>`;

  let gl = null, stem = null, conf = 0, mode = '3d';
  const v3 = $('#v3d', root), v2 = $('#v2d', root), vm = $('#vm', root), thumb = $('.seg-thumb', vm);
  const mv = () => { const b = $('.seg-b.on', vm); thumb.style.cssText = `width:${b.offsetWidth}px;transform:translateX(${b.offsetLeft}px)`; };
  function setMode(m) {
    mode = m; $$('.seg-b', vm).forEach((b) => { const on = b.dataset.m === m; b.classList.toggle('on', on); b.setAttribute('aria-pressed', on); });
    mv(); v3.hidden = m !== '3d'; v2.hidden = m !== '2d'; $('#confs', root).style.visibility = m === '3d' ? 'visible' : 'hidden';
    if (m === '3d') { if (!gl) { gl = new MolViewer(v3); gl.setMolecule(cf.atoms, cf.bonds, cf.confs, conf); } else gl.resize(); }
    else if (gl) { gl.dispose(); gl = null; }
    v2.classList.remove('flip'); void v2.offsetWidth; v2.classList.add('flip');
  }
  vm.addEventListener('click', (e) => { const b = e.target.closest('.seg-b'); if (b) setMode(b.dataset.m); });
  $('#confs', root).addEventListener('click', (e) => {
    const b = e.target.closest('.chip-b'); if (!b || !gl) return; conf = +b.dataset.k;
    $$('.chip-b', root).forEach((x) => { x.classList.toggle('on', x === b); x.setAttribute('aria-pressed', x === b); }); gl.setConformer(conf);
  });
  $('#copy', root).onclick = () => { navigator.clipboard?.writeText(c.smiles).then(() => toast('SMILES copied.'), () => toast('Copy not available here.')); };
  setMode('3d'); document.fonts?.ready.then(mv);
  if (t.structure) stem = new ProteinStem($('#stem', root), t.structure);
  return { destroy() { gl?.dispose(); stem?.dispose(); } };
}
