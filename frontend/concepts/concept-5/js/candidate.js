import { $, $$, esc, f1, f2, fmt, findCandidate, state, NOVELTY, pad2, reduced, clamp, ELEM, exportData } from './util.js';
import { THREE, mount, gl, wake, setVisible, disposeObject } from './gl.js';
import { buildMolecule, conformerAt, frameOf, lights, makeOrbit } from './mol.js';
import { cur, fit, hub, splitLetters } from './fx.js';
import { protFrame } from './story.js';
import { intervalBar } from './results.js';

export function candidate(root, params, nav) {
  const hit = findCandidate(params.id);
  if (!hit) { root.innerHTML = `<div class="nf"><h1 class="giant sm">NOT FOUND</h1><p class="mono">No candidate ${esc(params.id)}. <a href="#/results/${state.key}">Back to the shortlist</a></p></div>`; return {}; }
  const { t, c } = hit;
  const i = t.candidates.indexOf(c);
  const prev = t.candidates[(i + t.candidates.length - 1) % t.candidates.length], next = t.candidates[(i + 1) % t.candidates.length];
  const cf = c.conformer, nconf = cf.confs.length;
  const hasProt = !!t.structure;
  let view = '3d', what = 'cand', keyboard = false, tconf = 0, playing = false;

  root.innerHTML = `
  <div class="cand">
    <div class="c-bar">
      <a class="linkish mono" href="#/results/${t.key}" data-cursor="BACK">Shortlist ${esc(t.disease)}</a>
      <span class="mono sp"></span>
      <a class="linkish mono" href="#/candidate/${prev.id}" data-cursor="PREVIOUS">Prev ${pad2(prev.rank)}</a>
      <a class="linkish mono" href="#/candidate/${next.id}" data-cursor="NEXT">Next ${pad2(next.rank)}</a>
    </div>
    <section class="c-stage" id="stage" aria-label="Interactive molecule viewer">
      <div class="c-cols">
        <h1 class="cid kin" id="cid" aria-label="${esc(c.id)}">${splitLetters(c.id)}</h1>
        <div class="c-col l"><i class="halo" aria-hidden="true"></i>
          <p class="rk mono">Rank ${pad2(c.rank)} of ${t.candidates.length} / ${esc(t.disease)}</p>
          <p class="pred"><b>${c.pred.toFixed(1)}</b><span class="mono">${esc(t.unit)}, 90 % interval ${c.low.toFixed(1)} to ${c.high.toFixed(1)}</span></p>
          <p class="why">${esc(c.why)}</p>
          <p class="mono smt">Origin: ${esc(c.method)}. ${esc(NOVELTY[c.novelty] || c.novelty)}.</p>
        </div>
        <div class="c-col r"><i class="halo" aria-hidden="true"></i>
          <p class="lbl mono">Read this as</p>
          <ul class="lim">
            <li>A model estimate with an interval, not a measurement and not efficacy.</li>
            <li>The 3D shape is a computed ${esc(cf.method)} conformer, not a binding pose. It is not placed in any protein.</li>
            <li>${c.novelty === 'potentially_novel' ? 'Not found in ChEMBL or PubChem, which does not prove it is new.' : esc(NOVELTY[c.novelty] || '')}</li>
            <li>Synthetic accessibility ${c.sa} of 10 is a heuristic, not a synthesis plan.</li>
          </ul>
        </div>
        <div class="void" id="void" data-lens="DRAG TO ROTATE" tabindex="0" role="application" aria-label="Molecule viewer. Drag to rotate. Press K for keyboard mode."></div>
        <div class="card2d" id="card2d" hidden><div class="b2">${c.svg}</div></div>
      </div>
      <div class="c-ctrl" role="group" aria-label="Viewer controls">
        <div class="seg" role="group" aria-label="Dimension">
          <button type="button" data-v="2d" aria-pressed="false" class="mag">2D</button><button type="button" data-v="3d" aria-pressed="true" class="mag">3D</button>
        </div>
        ${hasProt ? `<div class="seg" role="group" aria-label="Subject"><button type="button" data-w="cand" aria-pressed="true" class="mag">Candidate</button><button type="button" data-w="prot" aria-pressed="false" class="mag">Target structure</button></div>` : ''}
        <div class="scrub" id="scrubw"><label for="scrub" class="mono">Conformer ${nconf > 1 ? '' : '(1 computed)'}</label><input id="scrub" type="range" min="0" max="1" step="0.001" value="0" ${nconf > 1 ? '' : 'disabled'}><button type="button" id="play" class="linkish mono" ${nconf > 1 ? '' : 'disabled'}>Play</button></div>
        <button type="button" id="kbd" class="seg-b mag" aria-pressed="false">Keyboard mode <kbd>K</kbd></button>
      </div>
      <p class="cap mono" id="cap" role="status"></p>
      <div class="keys mono" id="keys" hidden>
        <b>Keyboard mode</b>
        <span><kbd>Arrows</kbd> rotate</span><span><kbd>,</kbd> <kbd>.</kbd> scrub conformer</span><span><kbd>Space</kbd> spin on/off</span><span><kbd>2</kbd> <kbd>3</kbd> view</span><span><kbd>T</kbd> target structure</span><span><kbd>[</kbd> <kbd>]</kbd> prev / next candidate</span><span><kbd>Esc</kbd> leave</span>
      </div>
    </section>

    <section class="c-facts" aria-labelledby="fh">
      <h2 id="fh" class="giant sm">Facts</h2>
      <div class="f-split">
        <div class="f-2d"><div class="b2">${c.svg}</div><p class="mono smt">2D depiction. SMILES: <code>${esc(c.smiles)}</code></p></div>
        <dl class="fgrid mono">
          <div><dt>Predicted ${esc(t.unit)}</dt><dd>${c.pred.toFixed(1)}</dd></div>
          <div><dt>90 % interval</dt><dd>${c.low.toFixed(1)} to ${c.high.toFixed(1)}</dd></div>
          <div><dt>Ensemble spread</dt><dd>${c.spread}</dd></div>
          <div><dt>Novelty</dt><dd>${esc(NOVELTY[c.novelty] || c.novelty)}</dd></div>
          <div><dt>Feasibility</dt><dd>${esc(c.feasibility)}</dd></div>
          <div><dt>Synthetic accessibility</dt><dd>${c.sa} / 10</dd></div>
          <div><dt>QED</dt><dd>${c.qed}</dd></div>
          <div><dt>Mol. weight</dt><dd>${c.mw}</dd></div>
          <div><dt>logP</dt><dd>${c.logp}</dd></div>
          <div><dt>TPSA</dt><dd>${c.tpsa}</dd></div>
          <div><dt>Nearest training compound</dt><dd>similarity ${c.nearest_training_similarity}</dd></div>
          <div><dt>Nearest shortlisted</dt><dd>similarity ${c.nearest_shortlisted_similarity}</dd></div>
          <div><dt>Conformers</dt><dd>${nconf} (${esc(cf.method)}), relative energy ${cf.rel_energy.map((e) => e.toFixed(1)).join(' / ')}</dd></div>
          <div><dt>Heavy atoms</dt><dd>${cf.atoms.length}</dd></div>
        </dl>
      </div>
      <div class="f-model mono"><p><b>Model quality for this target.</b> Spearman ${f2(t.model.spearman)} [${f2(t.model.spearman_ci[0])}, ${f2(t.model.spearman_ci[1])}], RMSE ${f2(t.model.rmse)}; nearest-neighbour baseline RMSE ${f2(t.model.rmse_nearest_neighbour_baseline)}${t.model.beats_nearest_neighbour ? '' : ', so the model is not clearly better than a simple look-up'}.</p></div>
      <div class="f-act"><button type="button" class="btn sm mag" id="d-json">Download this candidate (JSON)</button><button type="button" class="btn sm mag" id="d-csv">Download CSV</button></div>
      ${hasProt ? `<div class="prot-note"><h3>Target protein</h3><p>${esc(t.structure.title)}. PDB ${esc(t.structure.pdb_id)}, ${esc(t.structure.method.toLowerCase())}, ${esc(t.structure.resolution)} A, chain ${esc(t.structure.chain)}, with its own crystallised ligand ${esc(t.structure.ligand_id)}. Use the Target structure switch above. It is an experimental structure of the target with a known ligand, never a pose of this candidate.</p></div>` : `<div class="prot-note"><h3>Target protein</h3><p>No experimental structure is exported for ${esc(t.name)} in this prototype.</p></div>`}
    </section>
  </div>`;

  // ---------- GL scene ----------
  const stage = $('#stage'), voidEl = $('#void'), capEl = $('#cap');
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(36, 1, 0.1, 60);
  camera.position.set(0, 0, 11);
  lights(scene);
  const holder = new THREE.Group(); scene.add(holder);
  const rot = new THREE.Group(); holder.add(rot);

  const fr = frameOf(cf.confs[0], 2.2);
  const mol = buildMolecule({ atoms: cf.atoms, bonds: cf.bonds }, cf.confs[0], fr);
  const molGroup = new THREE.Group(); molGroup.add(mol.group);
  rot.add(molGroup);

  let prot = null;
  if (hasProt) {
    const s = t.structure, pf = protFrame(s.ca);
    prot = new THREE.Group();
    const pts = s.ca.map((p) => new THREE.Vector3((p[0] - pf.c[0]) * pf.s, (p[1] - pf.c[1]) * pf.s, (p[2] - pf.c[2]) * pf.s));
    const tube = new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts, false, 'centripetal'), 500, 0.055, 6), new THREE.MeshLambertMaterial({ color: 0xece7d6 }));
    prot.add(tube);
    const pk = new THREE.BufferGeometry().setFromPoints(s.pocket.xyz.map((p) => new THREE.Vector3((p[0] - pf.c[0]) * pf.s, (p[1] - pf.c[1]) * pf.s, (p[2] - pf.c[2]) * pf.s)));
    prot.add(new THREE.Points(pk, new THREE.PointsMaterial({ color: 0xd7ff3a, size: 0.05, sizeAttenuation: true })));
    const lig = buildMolecule({ atoms: s.ligand.atoms, bonds: s.ligand.bonds }, s.ligand.xyz, pf, { atomScale: 1.0, small: true });
    lig.group.scale.setScalar(1);
    prot.add(lig.group); prot.userData.lig = lig;
    prot.scale.setScalar(2.2 / 4.6); prot.visible = false; rot.add(prot);
  }
  const orbit = makeOrbit(voidEl, rot, { onDrag: () => wake(), onMove: (e) => hoverAtom(e) });
  if (reduced()) orbit.auto = false;
  const ray = new THREE.Raycaster();
  let lastHover = -2;
  function hoverAtom(e) {
    if (view !== '3d' || what !== 'cand') return;
    ray.setFromCamera(new THREE.Vector2((e.clientX / gl.w) * 2 - 1, -(e.clientY / gl.h) * 2 + 1), camera);
    mol.group.updateWorldMatrix(true, true);
    const h = ray.intersectObject(mol.atoms)[0];
    const id = h ? h.instanceId : -1;
    if (id === lastHover) return; lastHover = id;
    if (id < 0) cur.set('lens', 'COMPUTED SHAPE, DRAG');
    else { const [sym, name] = ELEM[cf.atoms[id]] || ['?', 'element']; cur.set('lens', `${sym} ${name}, atom ${id + 1}`); }
  }

  let R = 280;
  const layout = () => {
    if (!$('#cid')) return;
    const vb = voidEl.getBoundingClientRect();
    R = vb.width / 2;
    fit($('#cid'), $('#cid').parentElement.clientWidth - (innerWidth < 760 ? 28 : 56));
    const ppu = gl.h / (2 * Math.tan((camera.fov * Math.PI) / 360) * camera.position.z);
    const want = (R * 1.0) / ppu;
    holder.scale.setScalar(want / 2.2);
    wake();
  };
  const voidCenter = () => { const r = voidEl.getBoundingClientRect(); return [r.left + r.width / 2, r.top + r.height / 2]; };

  const m = mount({
    resize(w, h) { camera.aspect = w / h; camera.updateProjectionMatrix(); layout(); },
    frame(time, dt) {
      const live = orbit.step(dt);
      if (playing) { tconf = (tconf + dt * 0.18) % 1; scrub.value = tconf; setConf(); }
      const [cx, cy] = voidCenter();
      camera.setViewOffset(gl.w, gl.h, -(cx - gl.w / 2), -(cy - gl.h / 2), gl.w, gl.h);
      gl.renderer.setScissorTest(false); gl.renderer.setViewport(0, 0, gl.w, gl.h);
      gl.renderer.render(scene, camera);
      return live || playing;
    },
    dispose() { disposeObject(scene); },
  });
  const scrub = $('#scrub');
  const setConf = () => { mol.setCoords(conformerAt(cf.confs, tconf)); updateCap(); wake(); };
  function updateCap() {
    let s;
    if (what === 'prot') s = `Experimental structure ${t.structure.pdb_id} (${t.structure.method.toLowerCase()}, ${t.structure.resolution} A): C-alpha trace, pocket atoms and its own crystallised ligand ${t.structure.ligand_id}. Not a pose of ${c.id}.`;
    else if (view === '2d') s = '2D depiction of the candidate.';
    else {
      const x = tconf * (nconf - 1); const near = Math.round(x);
      const exact = Math.abs(x - near) < 0.02;
      s = `Computed ${cf.method} conformer, not a binding pose. ${exact ? `Conformer ${near + 1} of ${nconf}, relative energy ${cf.rel_energy[near].toFixed(1)}.` : `Between conformers ${Math.floor(x) + 1} and ${Math.floor(x) + 2}: frames in between are linear interpolation for display, not computed structures.`}`;
    }
    capEl.textContent = s;
  }
  scrub.addEventListener('input', () => { tconf = +scrub.value; playing = false; $('#play').textContent = 'Play'; setConf(); });
  $('#play').addEventListener('click', () => { playing = !playing; $('#play').textContent = playing ? 'Pause' : 'Play'; wake(); });

  const setView = (v) => {
    view = v; $$('[data-v]', root).forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.v === v)));
    $('#card2d').hidden = v !== '2d' || what === 'prot'; gl.canvas.style.visibility = v === '3d' || what === 'prot' ? 'visible' : 'hidden';
    voidEl.dataset.lens = v === '3d' ? 'DRAG TO ROTATE' : '2D DEPICTION';
    setVisible(v === '3d' || what === 'prot'); updateCap();
  };
  const setWhat = (w) => {
    what = w; $$('[data-w]', root).forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.w === w)));
    molGroup.visible = w === 'cand'; if (prot) prot.visible = w === 'prot';
    $('#scrubw').style.opacity = w === 'cand' ? 1 : 0.3;
    setView(w === 'prot' ? '3d' : view); wake(); updateCap();
  };
  $$('[data-v]', root).forEach((b) => b.addEventListener('click', () => { if (what === 'prot') setWhat('cand'); setView(b.dataset.v); }));
  $$('[data-w]', root).forEach((b) => b.addEventListener('click', () => setWhat(b.dataset.w)));

  // keyboard mode
  const setKbd = (on) => { keyboard = on; $('#keys').hidden = !on; $('#kbd').setAttribute('aria-pressed', String(on)); stage.classList.toggle('kbd', on); if (on) voidEl.focus({ preventScroll: true }); };
  $('#kbd').addEventListener('click', () => setKbd(!keyboard));
  const onKey = (e) => {
    if (e.target.matches('input[type=text],textarea') || e.metaKey || e.ctrlKey || e.altKey) return;
    if (e.key === 'k' || e.key === 'K') { setKbd(!keyboard); return; }
    if (!keyboard) return;
    const k = e.key;
    if (k === 'Escape') setKbd(false);
    else if (k === 'ArrowLeft') orbit.nudge(-0.05, 0); else if (k === 'ArrowRight') orbit.nudge(0.05, 0);
    else if (k === 'ArrowUp') orbit.nudge(0, -0.05); else if (k === 'ArrowDown') orbit.nudge(0, 0.05);
    else if (k === ',' && nconf > 1) { tconf = clamp(tconf - 0.05); scrub.value = tconf; setConf(); }
    else if (k === '.' && nconf > 1) { tconf = clamp(tconf + 0.05); scrub.value = tconf; setConf(); }
    else if (k === ' ') { orbit.auto = !orbit.auto; orbit.auto && (orbit.vy = 0); }
    else if (k === '2') setView('2d'); else if (k === '3') { if (what === 'prot') setWhat('cand'); setView('3d'); }
    else if (k === 't' || k === 'T') { if (hasProt) setWhat(what === 'prot' ? 'cand' : 'prot'); }
    else if (k === '[') nav(`#/candidate/${prev.id}`); else if (k === ']') nav(`#/candidate/${next.id}`);
    else return;
    e.preventDefault(); wake();
  };
  addEventListener('keydown', onKey);

  $('#d-json').addEventListener('click', () => exportData(t, [c], 'json'));
  $('#d-csv').addEventListener('click', () => exportData(t, [c], 'csv'));

  const io = new IntersectionObserver(([e]) => { if (view === '3d' || what === 'prot') setVisible(e.isIntersecting); }, { threshold: 0 });
  io.observe(stage);
  document.fonts?.load('100px Anton').then(layout, () => {});
  document.fonts?.addEventListener?.('loadingdone', layout);
  addEventListener('resize', layout);
  setConf(); layout();
  if (!m) { capEl.textContent = 'WebGL is not available here. Showing the 2D depiction.'; setView('2d'); }

  return { unmount() { removeEventListener('keydown', onKey); removeEventListener('resize', layout); document.fonts?.removeEventListener?.('loadingdone', layout); io.disconnect(); camera.clearViewOffset(); } };
}
