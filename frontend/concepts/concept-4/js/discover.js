import { D, $, $$, esc, fmt, int, pipe, reduced, target, blobRadius } from './util.js';
import { countUp, spring, reveal } from './fx.js';
import { ProteinStem } from './mol3d.js';

const state = { key: null, seq: null, step: 1 };
const AA = /^[ACDEFGHIKLMNPQRSTVWY]+$/;
const GROUPS = { Hydrophobic: 'AVLIMFWC', Polar: 'STNQYGP', Positive: 'KRH', Negative: 'DE' };
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

function parseSeq(raw) {
  const s = raw.split('\n').filter((l) => !l.startsWith('>')).join('').replace(/[\s\d*]/g, '').toUpperCase();
  if (!s) return { ok: false, msg: 'Paste a sequence of amino-acid letters (single-letter codes).' };
  const bad = [...new Set([...s].filter((c) => !'ACDEFGHIKLMNPQRSTVWY'.includes(c)))];
  if (bad.length) return { ok: false, msg: `These characters are not standard amino acids: ${bad.slice(0, 6).join(' ')}. Use the 20 single-letter codes.` };
  if (s.length < 30) return { ok: false, msg: `Only ${s.length} residues. A protein target needs at least 30.` };
  if (s.length > 5000) return { ok: false, msg: `${int(s.length)} residues is longer than the 5,000 limit.` };
  const comp = Object.fromEntries(Object.entries(GROUPS).map(([k, v]) => [k, +(([...s].filter((c) => v.includes(c)).length / s.length) * 100).toFixed(1)]));
  return { ok: true, seq: s, comp };
}
const bars = (g) => Object.entries(g).map(([k, v]) => `<div class="bar"><span>${k}</span><div><i style="--w:${v}%"></i></div><b class="mono">${v} %</b></div>`).join('');

export function mount(root, keyParam) {
  if (keyParam && target(keyParam)) { state.key = keyParam; state.step = 2; }
  let stem = null, cancel = { dead: false };
  const el = document.createElement('div'); el.className = 'discover wrap-n'; root.appendChild(el);
  const dispose = () => { stem?.dispose(); stem = null; cancel.dead = true; };

  function head() {
    const steps = ['Condition', 'Protein', 'Plant'];
    return `<header class="d-head"><p class="eyebrow mono">Discovery, question ${state.step} of 3</p>
      <ol class="stem-steps" aria-label="Progress">${steps.map((s, i) => `<li class="${i + 1 < state.step ? 'done' : i + 1 === state.step ? 'cur' : ''}"><span class="bud"></span><em>${s}</em></li>`).join('')}</ol></header>`;
  }
  function draw() {
    dispose(); cancel = { dead: false };
    el.innerHTML = head() + `<div class="q" id="q"></div>`;
    [step1, step2, step3][state.step - 1]($('#q', el));
    reveal(el);
    const q = $('#q', el); q.classList.add('enter');
  }
  const go = (n) => { state.step = n; draw(); window.scrollTo({ top: 0 }); };

  // ---- 1 choose a condition ----
  function step1(q) {
    q.innerHTML = `<h1>Which condition are you working on?</h1>
      <p class="lede">Choose one of the four demonstration targets. Each has a stored, real run.</p>
      <div class="choice-grid" role="radiogroup" aria-label="Condition">${D.targets.map((t) => `<button class="choice ${state.key === t.key ? 'on' : ''}" role="radio" aria-checked="${state.key === t.key}" data-k="${t.key}" style="--rad:${blobRadius('c' + t.key)}"><span class="mono tag">${esc(t.accession)}</span><b>${esc(t.disease)}</b><span>${esc(t.name.split(' (')[0])}</span></button>`).join('')}</div>
      <details class="paste" ${state.seq ? 'open' : ''}><summary>Or paste a protein sequence</summary>
        <label for="seq" class="small">Single-letter amino acids; a FASTA header is fine.</label>
        <textarea id="seq" rows="4" spellcheck="false" placeholder=">my_protein&#10;MKTAYIAKQRQISFVKSHFSRQ...">${esc(state.seq ?? '')}</textarea>
        <p class="note mono" id="seq-msg" role="status"></p>
        <div id="seq-ok" hidden></div></details>
      <div class="d-actions"><button class="btn btn-coral" id="next1" ${state.key ? '' : 'disabled'}>Continue</button><span class="small" id="hint1">${state.key ? '' : 'Choose a condition to continue.'}</span></div>`;
    const next = $('#next1', q);
    q.addEventListener('click', (e) => {
      const b = e.target.closest('.choice'); if (!b) return;
      state.key = b.dataset.k; $$('.choice', q).forEach((x) => { const on = x === b; x.classList.toggle('on', on); x.setAttribute('aria-checked', on); });
      next.disabled = false; $('#hint1', q).textContent = ''; b.classList.add('pop'); setTimeout(() => b.classList.remove('pop'), 500);
    });
    q.addEventListener('keydown', (e) => {
      const r = e.target.closest?.('.choice'); if (!r || !['ArrowRight', 'ArrowDown', 'ArrowLeft', 'ArrowUp'].includes(e.key)) return;
      e.preventDefault(); const all = $$('.choice', q), i = all.indexOf(r), n = all[(i + (/Right|Down/.test(e.key) ? 1 : all.length - 1)) % all.length]; n.focus(); n.click();
    });
    const ta = $('#seq', q), msg = $('#seq-msg', q), ok = $('#seq-ok', q);
    const check = () => {
      const r = parseSeq(ta.value);
      if (!ta.value.trim()) { msg.textContent = ''; ok.hidden = true; state.seq = null; return; }
      msg.className = 'note mono ' + (r.ok ? 'good' : 'bad'); state.seq = r.ok ? ta.value : null;
      msg.textContent = r.ok ? `Valid sequence: ${int(r.seq.length)} residues.` : r.msg;
      ok.hidden = !r.ok;
      if (r.ok) ok.innerHTML = `<p class="small">Composition, computed in your browser from your sequence (hydrophobic AVLIMFWC, polar STNQYGP, positive KRH, negative DE):</p><div class="bars">${bars(r.comp)}</div><p class="small preview-note"><b>Design preview limit:</b> this static prototype cannot search by sequence or run a model. In the full app your sequence would be matched to a protein and measured chemistry. Here, choose a condition above and its stored run will be replayed instead.</p>`;
    };
    ta.addEventListener('input', check); if (state.seq) check();
    next.addEventListener('click', () => go(2));
  }

  // ---- 2 confirm the protein ----
  function step2(q) {
    const t = target(state.key); if (!t) return go(1);
    const hasS = !!t.structure;
    q.innerHTML = `<h1>Is this the protein you mean?</h1>
      <div class="confirm">
        <div class="facts-card paper"><h2>${esc(t.name)}</h2>
          <dl class="facts"><div><dt>Condition</dt><dd>${esc(t.disease)}</dd></div><div><dt>Organism</dt><dd>${esc(t.organism)}</dd></div><div><dt>UniProt</dt><dd class="mono">${esc(t.accession)}</dd></div><div><dt>ChEMBL target</dt><dd class="mono">${esc(t.chembl)}</dd></div><div><dt>Length</dt><dd class="mono">${t.profile.length} residues</dd></div><div><dt>Mass, pI</dt><dd class="mono">${t.profile.mass_kda} kDa, pI ${t.profile.pi}</dd></div></dl>
          <p>${esc(t.rationale)}</p>
          <div class="bars">${bars(t.profile.groups)}</div>
          <p class="small">Facts are read from the stored run. ${state.seq ? 'Your pasted sequence is not compared with this protein in the preview.' : ''}</p></div>
        <figure class="stem-fig">${hasS ? `<canvas id="stem" aria-label="Rotating alpha-carbon trace of ${esc(t.structure.pdb_id)}, drawn as a plant stem. Drag to turn."></canvas><figcaption class="mono">Experimental structure ${esc(t.structure.pdb_id)} (${esc(t.structure.method.toLowerCase())}, ${t.structure.resolution} Å) of the target with its own crystallised ligand ${esc(t.structure.ligand_id)} in coral. Not a candidate pose.</figcaption>` : `<div class="no-stem" style="--rad:${blobRadius('ns')}"><p>No experimental structure was exported for this target in the preview.</p></div>`}</figure>
      </div>
      <div class="d-actions"><button class="btn btn-ghost" id="back">Back</button><button class="btn btn-coral" id="next2">Yes, continue</button></div>`;
    if (hasS) stem = new ProteinStem($('#stem', q), t.structure);
    $('#back', q).onclick = () => go(1); $('#next2', q).onclick = () => go(3);
  }

  // ---- 3 plant the search ----
  function stagePlan(t) {
    const p = pipe(t), m = t.model, S = t.stages;
    const f = (l, v, dec = 0) => ({ l, v, dec });
    return [
      { f: [], extra: S[0].detail },
      { f: [f('measured compounds', p.compounds), f('records read', p.records), f('median known ' + t.unit, p.median, 2)] },
      { f: [f('Spearman', m.spearman, 2), f('RMSE', m.rmse, 2), f('compounds', m.n_compounds)], extra: S[2].detail },
      { f: [f('made', p.generated), f('unique valid', p.unique), f('duplicates', p.dup)] },
      { f: [f('pass', p.passed), f('rejected', p.rejected)] },
      { f: [f('scored', p.scored), f('at or above median', p.aboveMedian)] },
      { f: [f('checked', p.checked), f('potentially novel', p.novel), f('insufficient evidence', p.insufficient), f('already known', p.known)] },
      { f: [f('pool', p.pool), f('shortlisted', p.k)], extra: `${p.solver}${p.optimal ? ', proved optimal' : ''}` },
    ].map((x, i) => ({ ...x, name: S[i].stage, secs: S[i].seconds, detail: S[i].detail.replace(/_/g, ' ') }));
  }
  function step3(q) {
    const t = target(state.key); if (!t) return go(1);
    const plan = stagePlan(t), N = plan.length;
    q.innerHTML = `<h1>Plant the search</h1>
      <p class="lede">${esc(t.disease)}: ${esc(t.name.split(' (')[0])}.</p>
      <p class="replay-tag mono"><span class="dot"></span>Replay of a real run (${esc(t.run)}). Counts and durations are the stored ones; the replay is sped up.</p>
      <div class="plant-grid">
        <div class="plant paper" aria-hidden="true"><svg viewBox="0 0 220 440"><path class="pl-bg" d="M110 430C110 330 90 300 112 240S100 120 112 60"/><path class="pl-fg" id="stemfg" d="M110 430C110 330 90 300 112 240S100 120 112 60"/>
          ${plan.map((s, i) => { const y = 400 - i * 44, side = i % 2 ? 1 : -1; return `<g transform="translate(${110 + (i % 2 ? 2 : -3)} ${y}) scale(${side} 1)"><path class="pl-leaf" id="lf${i}" d="M0 0C18-26 54-24 66-4C48 14 16 16 0 0Z"/></g>`; }).join('')}
          <g id="flower" class="pl-flower"><circle cx="112" cy="50" r="15" fill="#f08d6e"/><circle cx="112" cy="50" r="6" fill="#fbe3a8"/></g></svg>
          <div class="plant-soil mono">soil: ${int(t.model.n_compounds)} measured compounds</div></div>
        <div>
          <ol class="stage-list" id="stages">${plan.map((s, i) => `<li class="stage" id="st${i}"><div class="stage-top"><span class="stage-n mono">${i + 1}</span><h3>${esc(s.name)}</h3><span class="stage-t mono"></span></div><div class="stage-body"><div><p>${esc(s.detail)}</p>${s.f.length ? `<div class="stage-facts">${s.f.map((x) => `<div><b class="mono" data-to="${x.v}" data-dec="${x.dec}">0</b><span>${esc(x.l)}</span></div>`).join('')}</div>` : ''}</div></div></li>`).join('')}</ol>
          <div class="d-actions"><button class="btn btn-ghost" id="back3">Back</button><button class="btn btn-coral" id="plant">Plant the search</button><button class="btn btn-ghost" id="skip" hidden>Skip to the end</button></div>
          <div id="done" class="done paper" hidden><h2>Replay complete</h2><p>${plan[7].f[1].v} candidates shortlisted from ${plan[7].f[0].v} potentially novel ones. Predictions carry 90 % intervals; novelty means not found in the databases searched.</p><div class="cta-row"><a class="btn btn-coral" href="#/results/${t.key}">Open the shortlist</a><button class="btn btn-ghost" id="again">Replay again</button></div></div>
        </div>
      </div>`;
    const fg = $('#stemfg', q), len = fg.getTotalLength(); fg.style.strokeDasharray = len; fg.style.strokeDashoffset = len;
    const grow = spring(0, (v) => { fg.style.strokeDashoffset = len * (1 - Math.min(1, v)); }, { k: 60, c: 12 });
    const setStage = (i, mode) => {
      const s = $('#st' + i, q); s.className = 'stage ' + mode;
      if (mode === 'done') { $('.stage-t', s).textContent = `${s.dataset.secs} s originally`; }
    };
    plan.forEach((s, i) => { $('#st' + i, q).dataset.secs = s.secs; });
    const finishNums = (i, anim) => $$('[data-to]', $('#st' + i, q)).forEach((b) => anim ? countUp(b, +b.dataset.to, 1000, +b.dataset.dec) : (b.textContent = (+b.dataset.to).toLocaleString('en-GB', { minimumFractionDigits: +b.dataset.dec, maximumFractionDigits: +b.dataset.dec })));
    const leaf = (i) => $('#lf' + i, q).classList.add('on');
    const finish = () => { plan.forEach((_, i) => { setStage(i, 'done'); finishNums(i, false); leaf(i); }); grow.go(1); $('#flower', q).classList.add('on'); $('#done', q).hidden = false; $('#skip', q).hidden = true; $('#plant', q).hidden = true; $('#again', q) && 0; };
    let skip = false;
    async function run() {
      const my = cancel; skip = false;
      $('#plant', q).hidden = true; $('#back3', q).hidden = true; $('#skip', q).hidden = false; $('#done', q).hidden = true;
      plan.forEach((_, i) => { setStage(i, ''); $$('[data-to]', $('#st' + i, q)).forEach((b) => (b.textContent = '0')); $('#lf' + i, q).classList.remove('on'); }); $('#flower', q).classList.remove('on'); grow.go(0);
      if (reduced.matches) { finish(); $('#back3', q).hidden = false; return; }
      for (let i = 0; i < N; i++) {
        if (my.dead) return; if (skip) break;
        setStage(i, 'active'); finishNums(i, true); leaf(i); grow.go((i + 1) / N * 0.98);
        $('#st' + i, q).scrollIntoView({ block: 'center', behavior: 'smooth' });
        await sleep(1250); if (my.dead) return;
        setStage(i, 'done');
      }
      if (my.dead) return; finish(); $('#back3', q).hidden = false; $('#skip', q).hidden = true;
      $('#done', q).scrollIntoView({ block: 'nearest', behavior: 'smooth' });
    }
    $('#plant', q).onclick = run; $('#skip', q).onclick = () => { skip = true; };
    $('#back3', q).onclick = () => go(2);
    $('#again', q).onclick = () => { $('#plant', q).hidden = false; run(); };
  }
  draw();
  return { destroy: dispose };
}
