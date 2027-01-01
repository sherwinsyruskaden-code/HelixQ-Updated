import { $, $$, esc, fmt, byKey, targets, state, setKey, stageCounts, pad2, f2, reduced } from './util.js';
import { mount, gl } from './gl.js';
import { createStory } from './story.js';
import { hub, ptr, flap, splitLetters } from './fx.js';

const STAGE_ROW = { generate: 3, filter: 4, predict: 5, check: 6 };
const AA = { A: 71.08, R: 156.19, N: 114.1, D: 115.09, C: 103.14, E: 129.12, Q: 128.13, G: 57.05, H: 137.14, I: 113.16, L: 113.16, K: 128.17, M: 131.19, F: 147.18, P: 97.12, S: 87.08, T: 101.1, W: 186.21, Y: 163.18, V: 99.13 };

function rowsFor(t) {
  const c = stageCounts(t), ev = t.evidence, m = t.model;
  return [
    { name: 'Check the target', nums: [] },
    { name: 'Load measured evidence', nums: [['compounds', ev.compounds, c.evidence], ['assay records', ev.records]] },
    { name: 'Train and validate the model', nums: [], text: `Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}]  RMSE ${f2(m.rmse)}` },
    { name: 'Generate candidates', nums: [['generated', c.generated, c.generated], ['unique valid', c.unique, c.unique], ['duplicates', c.duplicate]] },
    { name: 'Filter by structure rules', nums: [['pass', c.pass, c.pass], ['rejected', c.rejected]] },
    { name: 'Predict potency', nums: [['scored', c.scored, c.scored]] },
    { name: 'Check novelty', nums: [['checked', c.checked, c.checked]] },
    { name: 'Select the shortlist', nums: [['shortlisted', c.shortlisted, c.shortlisted], ['pool', c.pool]] },
  ];
}

export function discover(root, params) {
  const focus = params.stage || '';
  let t = byKey(state.key) || targets[0];
  let mode = 'pick';       // pick | paste
  let playing = false, done = false, token = 0;
  let mod = null;
  const ok = true;

  root.innerHTML = `
  <div class="disc">
    <header class="disc-head">
      <p class="eyebrow mono">${focus ? `Stage ${pad2(Object.keys(STAGE_ROW).indexOf(focus) + 2)} / ${esc(focus)}` : '01 / Target'}</p>
      <h1 class="giant kin" aria-label="${focus ? esc(focus) : 'Target'}">${splitLetters((focus || 'Target').toUpperCase())}</h1>
      <p class="replay-flag mono"><b>Replay of a real run.</b> This prototype runs no backend. Counts, seconds and results are read from stored runs of the real pipeline.</p>
    </header>

    <section class="pick" aria-labelledby="pickh">
      <div class="tabs" role="tablist" aria-label="Target source">
        <button role="tab" id="tab-pick" aria-selected="true" aria-controls="p-pick" type="button" class="mag">Demonstration targets</button>
        <button role="tab" id="tab-paste" aria-selected="false" aria-controls="p-paste" type="button" class="mag">Paste a sequence</button>
      </div>
      <h2 id="pickh" class="sr">Choose a target</h2>
      <div id="p-pick" role="tabpanel" aria-labelledby="tab-pick">
        <div class="targets" role="radiogroup" aria-label="Demonstration targets">
          ${targets.map((x) => `<button type="button" role="radio" class="tgt" data-k="${x.key}" aria-checked="${x.key === t.key}" data-cursor="SELECT"><span class="dis">${esc(x.disease)}</span><span class="nm">${esc(x.name)}</span></button>`).join('')}
        </div>
      </div>
      <div id="p-paste" role="tabpanel" aria-labelledby="tab-paste" hidden>
        <label for="seq" class="mono lbl">Protein sequence, one-letter codes (FASTA header allowed)</label>
        <textarea id="seq" rows="5" spellcheck="false" placeholder="MKTAYIAKQR..."></textarea>
        <p id="seq-out" class="seq-out mono" role="status"></p>
      </div>
    </section>

    <section class="facts" id="facts" aria-label="Verified target facts"></section>

    <section class="machine" aria-labelledby="mh">
      <div class="m-top">
        <h2 id="mh" class="m-title">The machine</h2>
        <button type="button" id="go" class="btn big mag" data-cursor="START">Start replay</button>
      </div>
      <p class="m-note mono" id="mnote">Replay is time-compressed. The real seconds of each stage are shown beside it. Particle density follows the real count on a log scale.</p>
      <ol class="mrows" id="mrows"></ol>
      <div class="m-done" id="mdone" hidden></div>
    </section>
  </div>`;

  // ---------- GL: particle cloud that thins with the real counts ----------
  const cv = byKey('covid19_mpro'), c0 = cv.candidates[0].conformer;
  mod = createStory({ ca: cv.structure.ca, conf: c0.confs[0], mol: { atoms: c0.atoms, bonds: c0.bonds }, count: innerWidth < 700 ? 3000 : 6000 });
  mount(mod);
  mod.setMorph(0, true); mod.setKeep(0.12, true);
  const side = () => mod.setOffset(innerWidth > 1000 ? 2.6 : 0, true);
  side(); addEventListener('resize', side);
  const offHub = hub(() => mod.setMouse(ptr.nx, ptr.ny));

  const keepFor = (n) => Math.max(0.06, Math.log(Math.max(n, 2)) / Math.log(Math.max(...Object.values(stageCounts(t)).filter(Number.isFinite), 10)));

  // ---------- facts ----------
  function renderFacts() {
    const p = t.profile, ev = t.evidence, m = t.model;
    $('#facts').innerHTML = `
      <div class="f-main">
        <p class="mono lbl">Verified target / ${esc(t.disease)}</p>
        <h2 class="f-name">${esc(t.name)}</h2>
        <p class="f-why">${esc(t.rationale)}</p>
      </div>
      <dl class="f-grid mono">
        <div><dt>Organism</dt><dd>${esc(t.organism)}</dd></div>
        <div><dt>UniProt</dt><dd>${esc(t.accession)}</dd></div>
        <div><dt>ChEMBL target</dt><dd>${esc(t.chembl)}</dd></div>
        <div><dt>Length</dt><dd>${p.length} aa</dd></div>
        <div><dt>Mass</dt><dd>${p.mass_kda} kDa</dd></div>
        <div><dt>pI</dt><dd>${p.pi}</dd></div>
        <div><dt>Measured compounds</dt><dd>${fmt(ev.compounds)} ${esc(ev.measurement)}</dd></div>
        <div><dt>Model status</dt><dd>${esc(m.status)}${m.beats_nearest_neighbour ? '' : ', not clearly better than nearest-neighbour'}</dd></div>
      </dl>
      <div class="comp" aria-label="Residue groups, percent">
        ${Object.entries(p.groups).map(([k, v]) => `<div title="${k} ${v} %"><span style="--w:${v}%"></span><em class="mono">${k} ${v}%</em></div>`).join('')}
      </div>`;
  }

  // ---------- machine ----------
  let rows = [];
  function renderMachine() {
    rows = rowsFor(t);
    const R = t.stages;
    $('#mrows').innerHTML = rows.map((r, i) => `
      <li class="mrow" data-i="${i}" ${i === STAGE_ROW[focus] ? 'data-focus="1"' : ''}>
        <span class="mn mono">${pad2(i + 1)}</span>
        <div class="mm"><h3>${esc(r.name)}</h3><p class="md">${esc(i === 1 ? `${fmt(t.evidence.compounds)} compounds with exact ${t.evidence.measurement} values (ChEMBL biochemical assays)` : R[i].detail)}</p>${r.text ? `<p class="md mono">${esc(r.text)}</p>` : ''}</div>
        <div class="mnums">${r.nums.map(([l, v], j) => `<div class="mnum"><span class="flaps" data-j="${j}" data-v="${v}"></span><em class="mono">${l}</em></div>`).join('')}</div>
        <span class="msec mono">real ${R[i].seconds < 10 ? R[i].seconds.toFixed(2) : R[i].seconds.toFixed(1)} s</span>
        <span class="mbar" aria-hidden="true"><i></i></span>
      </li>`).join('');
    $$('.flaps', root).forEach((el) => flap(el, 0, { instant: true }));
    setAll('idle');
    $('#mdone').hidden = true;
    done = false; playing = false; token++;
    $('#go').textContent = 'Start replay';
    mod.setKeep(0.12);
  }
  const rowEl = (i) => $(`.mrow[data-i="${i}"]`, root);
  function setAll(s) { $$('.mrow', root).forEach((r) => { r.dataset.s = s; r.querySelector('.mbar i').style.transform = s === 'done' ? 'scaleX(1)' : 'scaleX(0)'; }); }
  function showRowFinal(i) {
    const r = rowEl(i); r.dataset.s = 'done'; r.querySelector('.mbar i').style.transform = 'scaleX(1)';
    $$('.flaps', r).forEach((el) => flap(el, el.dataset.v, { instant: true }));
  }
  const keepAfter = (i) => {
    const c = stageCounts(t);
    const map = { 1: c.evidence, 3: c.unique, 4: c.pass, 5: c.scored, 6: c.checked, 7: c.shortlisted };
    for (let k = i; k >= 0; k--) if (map[k]) return keepFor(map[k]);
    return 0.12;
  };
  function finishUi() {
    done = true; playing = false; $('#go').textContent = 'Replay again';
    const c = stageCounts(t);
    $('#mdone').hidden = false;
    $('#mdone').innerHTML = `<p class="mono">Replay finished. ${c.shortlisted} candidates selected from ${c.pool} potentially novel ones (selector status: ${t.stages[7].proved_optimal ? 'proved optimal' : 'best found'}).</p>
      <a class="btn big mag" href="#/results/${t.key}" data-cursor="OPEN SHORTLIST">See the ${c.shortlisted} candidates</a>`;
  }
  async function play() {
    if (playing) return;
    const my = ++token; playing = true; done = false;
    $('#go').textContent = 'Running...'; $('#mdone').hidden = true;
    setAll('idle'); $$('.flaps', root).forEach((el) => flap(el, 0, { instant: true }));
    mod.setKeep(0.12);
    for (let i = 0; i < rows.length; i++) {
      if (my !== token) return;
      const r = rowEl(i); r.dataset.s = 'run';
      r.scrollIntoView({ block: 'center', behavior: reduced() ? 'auto' : 'smooth' });
      const dur = reduced() ? 100 : Math.min(3600, 1000 + t.stages[i].seconds * 36);
      const bar = r.querySelector('.mbar i');
      bar.animate([{ transform: 'scaleX(0)' }, { transform: 'scaleX(1)' }], { duration: dur, fill: 'forwards', easing: 'linear' });
      await new Promise((res) => setTimeout(res, dur * 0.35));
      if (my !== token) return;
      mod.setKeep(keepAfter(i));
      await Promise.all($$('.flaps', r).map((el) => flap(el, el.dataset.v, { duration: dur * 0.65 })));
      await new Promise((res) => setTimeout(res, 150));
      r.dataset.s = 'done';
      $('#live')?.replaceChildren(document.createTextNode(`${rows[i].name} done`));
    }
    if (my === token) finishUi();
  }
  function jump(to) {
    for (let i = 0; i <= to; i++) showRowFinal(i);
    mod.setKeep(keepAfter(to), true);
    const r = rowEl(to);
    setTimeout(() => r.scrollIntoView({ block: 'center', behavior: reduced() ? 'auto' : 'smooth' }), 700);
    $('#mnote').textContent = `Jumped to the "${focus}" stage: showing its stored result without replaying. Start the replay to watch all stages.`;
  }

  // ---------- events ----------
  $$('.tgt', root).forEach((b) => b.addEventListener('click', () => {
    setKey(b.dataset.k); t = byKey(b.dataset.k);
    $$('.tgt', root).forEach((x) => x.setAttribute('aria-checked', String(x === b)));
    renderFacts(); renderMachine();
    document.dispatchEvent(new Event('al5:key'));
  }));
  $('.targets', root).addEventListener('keydown', (e) => {
    const k = { ArrowDown: 1, ArrowRight: 1, ArrowUp: -1, ArrowLeft: -1 }[e.key]; if (!k) return;
    const all = $$('.tgt', root), i = all.findIndex((x) => x.getAttribute('aria-checked') === 'true');
    const n = all[(i + k + all.length) % all.length]; n.focus(); n.click(); e.preventDefault();
  });
  $('#go').addEventListener('click', () => { if (mode === 'paste') { setMode('pick'); } renderMachine(); play(); });
  const setMode = (m) => {
    mode = m;
    $('#tab-pick').setAttribute('aria-selected', String(m === 'pick')); $('#tab-paste').setAttribute('aria-selected', String(m === 'paste'));
    $('#p-pick').hidden = m !== 'pick'; $('#p-paste').hidden = m !== 'paste';
  };
  $('#tab-pick').addEventListener('click', () => setMode('pick'));
  $('#tab-paste').addEventListener('click', () => setMode('paste'));
  $('#seq').addEventListener('input', (e) => {
    const out = $('#seq-out'); out.className = 'seq-out mono';
    const raw = e.target.value.split('\n').filter((l) => !l.startsWith('>')).join('').replace(/\s+/g, '').toUpperCase();
    if (!raw) { out.textContent = ''; return; }
    const bad = [...new Set([...raw].filter((c) => !(c in AA)))];
    if (bad.length) { out.classList.add('bad'); out.textContent = `Not a protein sequence: unrecognised letters ${bad.slice(0, 6).join(' ')}. Allowed: ${Object.keys(AA).join('')}.`; return; }
    if (raw.length < 30) { out.classList.add('bad'); out.textContent = `Too short: ${raw.length} residues. At least 30 are needed.`; return; }
    if (raw.length > 5000) { out.classList.add('bad'); out.textContent = `Too long: ${fmt(raw.length)} residues. The limit is 5,000.`; return; }
    const mass = ([...raw].reduce((a, c) => a + AA[c], 0) + 18.02) / 1000;
    out.classList.add('ok');
    out.innerHTML = `Valid sequence: ${fmt(raw.length)} residues, about ${mass.toFixed(1)} kDa (computed here). Target identification needs the backend, which this prototype does not run. Pick a demonstration target to replay a real run.`;
  });

  renderFacts(); renderMachine();
  if (focus && STAGE_ROW[focus] !== undefined) jump(STAGE_ROW[focus]);

  return {
    unmount() { token++; offHub(); removeEventListener('resize', side); },
  };
}
