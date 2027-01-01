import { D, h, $, $$, icon, log, nf, clamp, reduced, segmented, splitter, nodeCounts, targetByKey } from './util.js';
import { setCrumbs, setLive } from './main.js';

export const workspace = true;
const NS = 'http://www.w3.org/2000/svg';
const s = (tag, a = {}, ...k) => { const e = document.createElementNS(NS, tag); for (const [x, v] of Object.entries(a)) e.setAttribute(x, v); k.forEach((c) => e.append(c.nodeType ? c : document.createTextNode(c))); return e; };
const AA = /^[ACDEFGHIKLMNPQRSTVWYX]+$/;
const CLASSES = { Hydrophobic: 'AVLIMFWC', Polar: 'STNQYGP', Positive: 'KRH', Negative: 'DE' };

export function mount(root, _a, ctx) {
  const q = new URLSearchParams(location.hash.split('?')[1] || ''); let T = targetByKey(q.get('t') || D.targets[0].key);
  let mode = 'demo', seqInfo = null, runTok = 0, running = false, done = false, selStage = 0; const stageState = []; let nc = nodeCounts(T);
  const timers = new Set();
  const wait = (ms) => new Promise((r) => { const id = setTimeout(() => { timers.delete(id); r(); }, ms); timers.add(id); });

  const grid = h('div', { class: 'ws-grid two', 'data-k': 'disc' });
  const left = h('section', { class: 'panel', 'aria-label': 'Target input' }), mid = h('section', { class: 'panel', 'aria-label': 'Pipeline' }), right = h('section', { class: 'panel', 'aria-label': 'Verified target facts' });
  const g1 = h('div', { class: 'gut' }), g2 = h('div', { class: 'gut' });
  grid.append(left, g1, mid, g2, right); root.append(grid);
  splitter(g1, grid, '--a', 'left', 220, 460); splitter(g2, grid, '--b', 'right', 260, 520);

  // ----- left -----
  const tgtList = h('div', {}), seqBox = h('div', { hidden: true });
  const seg = segmented([{ v: 'demo', label: 'Demonstration targets' }, { v: 'seq', label: 'Paste a sequence' }], mode, (v) => { mode = v; tgtList.hidden = v !== 'demo'; seqBox.hidden = v !== 'seq'; renderRight(); }, 'Input mode');
  left.append(h('div', { class: 'ph' }, h('h2', {}, '01 Target')), h('div', { class: 'pb' }, h('div', { style: 'margin-bottom:12px;overflow-x:auto' }, seg), tgtList, seqBox));
  function paintTargets() {
    tgtList.textContent = '';
    D.targets.forEach((t) => tgtList.append(h('button', { class: 'target-btn', type: 'button', 'aria-pressed': t === T, onclick: () => { if (running) return; T = t; nc = nodeCounts(T); reset(); paintTargets(); renderRight(); buildGraph(); setCrumbs(crumbs()); log('sel', `target: ${t.name}`); } },
      h('b', {}, t.name.replace(/ \(.*/, '')), h('span', {}, `${t.disease} · ${t.accession} · ${t.chembl}`))));
  }
  const ta = h('textarea', { class: 'seq', spellcheck: 'false', 'aria-label': 'Protein sequence, one-letter codes', placeholder: '>optional FASTA header\nMSGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDML...' });
  const seqMsg = h('div', { class: 'note', style: 'margin-top:10px' }, 'Paste one-letter amino-acid codes (20 standard letters, X allowed). 30 to 5,000 residues.');
  seqBox.append(h('p', { class: 'dim', style: 'margin:0 0 8px' }, 'Check a sequence before a run.'), ta, seqMsg, h('div', { class: 'ctrl-row', style: 'margin-top:8px' }, h('button', { class: 'btn sm', type: 'button', onclick: () => { ta.value = ''; check(); } }, 'Clear')));
  function check() {
    const raw = ta.value.split('\n').filter((l) => !l.startsWith('>')).join('').replace(/[\s\d*-]/g, '').toUpperCase(); seqInfo = null;
    if (!raw) { seqMsg.className = 'note'; seqMsg.textContent = 'Paste one-letter amino-acid codes (20 standard letters, X allowed). 30 to 5,000 residues.'; }
    else if (!AA.test(raw)) { const bad = [...new Set(raw.replace(/[ACDEFGHIKLMNPQRSTVWYX]/g, ''))].join(' '); seqMsg.className = 'note warn'; seqMsg.innerHTML = `<b>Not a valid protein sequence.</b> Unexpected letters: ${bad}.`; }
    else if (raw.length < 30 || raw.length > 5000) { seqMsg.className = 'note warn'; seqMsg.innerHTML = `<b>Length ${nf(raw.length)} is outside 30 to 5,000 residues.</b>`; }
    else { seqInfo = { len: raw.length, comp: Object.fromEntries(Object.entries(CLASSES).map(([k, set]) => [k, [...raw].filter((c) => set.includes(c)).length / raw.length * 100])) }; seqMsg.className = 'note'; seqMsg.innerHTML = `<b>Valid sequence, ${nf(raw.length)} residues.</b> This static preview cannot identify or run a new protein; Start replays the selected demonstration target instead.`; }
    renderRight();
  }
  ta.addEventListener('input', check);

  // ----- right -----
  const rb = h('div', { class: 'pb' }); right.append(h('div', { class: 'ph' }, h('h2', {}, '02 Verified target facts'), h('span', { class: 'spacer' }), h('span', { class: 'badge ok' }, 'from run data')), rb);
  function bars(groups) { return h('div', { class: 'bars' }, Object.entries(groups).map(([k, v]) => h('div', { class: 'bar' }, h('span', {}, k), h('i', { style: `width:${Math.min(v, 100) * 1.6}%` }), h('span', { style: 'text-align:right' }, nf(v, 1) + '%')))); }
  function renderRight() {
    rb.textContent = ''; const pr = T.profile, m = T.model;
    if (mode === 'seq' && seqInfo) rb.append(h('div', { class: 'sec lbl' }, 'Your sequence'), h('dl', { class: 'kv' }, h('dt', {}, 'Length'), h('dd', {}, nf(seqInfo.len) + ' aa'), h('dt', {}, 'Approx. mass'), h('dd', {}, '\u2248 ' + nf(seqInfo.len * .11, 1) + ' kDa')), h('div', { style: 'height:8px' }), bars(seqInfo.comp), h('div', { class: 'note', style: 'margin:12px 0' }, 'Identity is not established here. The replay below uses a recorded run for a different, known protein.'));
    rb.append(h('div', { class: 'sec lbl' }, mode === 'seq' ? 'Replay uses this recorded target' : 'Selected target'), h('h3', { style: 'margin:0 0 4px;font:600 15px var(--f-ui)' }, T.name), h('p', { class: 'dim', style: 'margin:0 0 12px' }, T.organism),
      h('dl', { class: 'kv' }, h('dt', {}, 'Disease area'), h('dd', {}, T.disease), h('dt', {}, 'UniProt'), h('dd', {}, T.accession), h('dt', {}, 'ChEMBL target'), h('dd', {}, T.chembl), h('dt', {}, 'Length'), h('dd', {}, nf(pr.length) + ' aa'), h('dt', {}, 'Mass'), h('dd', {}, nf(pr.mass_kda, 1) + ' kDa'), h('dt', {}, 'Isoelectric pt'), h('dd', {}, nf(pr.pi, 2)),
        h('dt', {}, 'Measured compounds'), h('dd', {}, nf(m.n_compounds)), h('dt', {}, 'Measurement'), h('dd', {}, T.unit), h('dt', {}, 'Model status'), h('dd', {}, m.status)),
      h('div', { class: 'sec lbl', style: 'margin-top:14px' }, 'Residue classes'), bars(pr.groups), h('p', { class: 'dim', style: 'margin:14px 0' }, T.rationale),
      h('div', { class: 'note warn', style: 'margin-bottom:14px' }, 'Replay of a real run. No backend executes in this prototype; the stages, counts and runtimes are those of the recorded run ', h('span', { class: 'mono' }, T.run), '.'),
      h('button', { class: 'btn pri lg', type: 'button', id: 'startb', style: 'width:100%', disabled: running || (mode === 'seq' && !seqInfo), onclick: start }, icon('play', 16), running ? 'Replaying\u2026' : done ? 'Replay again' : 'Start run'),
      done ? h('a', { class: 'btn lg', style: 'width:100%;margin-top:8px', href: '#/results/' + T.key }, 'Open the 10 candidates') : '');
  }

  // ----- centre graph -----
  const gwrap = h('div', { class: 'graph' }), detail = h('div', { class: 'note', style: 'margin:0 12px 12px' });
  const prog = h('div', { class: 'prog', role: 'progressbar', 'aria-valuemin': 0, 'aria-valuemax': 8, 'aria-valuenow': 0 }, h('i'));
  const runBtn = h('button', { class: 'btn sm pri', type: 'button', onclick: start }, icon('play', 12), 'Start');
  const skipBtn = h('button', { class: 'btn sm', type: 'button', onclick: skip }, 'Skip to end');
  mid.append(h('div', { class: 'ph' }, h('h2', {}, '03 Pipeline'), h('span', { class: 'badge pv' }, 'Replay of a real run'), h('span', { class: 'spacer' }), runBtn, skipBtn), prog, gwrap, detail);
  let svg, nodeEls = [], edgeEls = [], pos = [], pkt;
  function buildGraph() {
    const W = gwrap.clientWidth || 600, Hh = gwrap.clientHeight || 400, mob = W < 560; gwrap.textContent = '';
    const cols = mob ? 1 : 4, rows = mob ? 8 : 2, pad = 14, gap = mob ? 22 : 34; const nw = (W - pad * 2 - gap * (cols - 1)) / cols, nh = mob ? 64 : Math.min(120, (Hh - pad * 2 - gap) / rows);
    const totH = mob ? pad * 2 + rows * nh + (rows - 1) * gap : Hh; svg = s('svg', { width: W, height: totH, viewBox: `0 0 ${W} ${totH}`, role: 'group', 'aria-label': 'Pipeline node graph' });
    const off = mob ? 0 : (Hh - (rows * nh + (rows - 1) * gap)) / 2 - pad;
    pos = nc.map((_, i) => { if (mob) return { x: pad, y: pad + i * (nh + gap) }; const r = i < 4 ? 0 : 1, c = r ? 3 - (i - 4) : i; return { x: pad + c * (nw + gap), y: pad + off + r * (nh + gap) }; });
    edgeEls = []; nodeEls = [];
    for (let i = 0; i < 7; i++) { const a = pos[i], b = pos[i + 1]; let d; if (mob || a.y !== b.y) d = `M${a.x + nw / 2} ${a.y + nh} L${b.x + nw / 2} ${b.y}`; else { const r = a.x < b.x; d = `M${r ? a.x + nw : a.x} ${a.y + nh / 2} L${r ? b.x : b.x + nw} ${b.y + nh / 2}`; } const p = s('path', { d, class: 'ge' }); edgeEls.push(p); svg.append(p); }
    nc.forEach((n, i) => {
      const st = T.stages[i]; const g = s('g', { class: 'nd', tabindex: 0, role: 'button', 'aria-label': `Stage ${i + 1}: ${st.stage}` },
        s('rect', { x: pos[i].x, y: pos[i].y, width: nw, height: nh, rx: 9 }), s('text', { x: pos[i].x + 12, y: pos[i].y + 20, class: 't2' }, String(i + 1).padStart(2, '0') + ' ' + n.short.toUpperCase()),
        s('text', { x: pos[i].x + 12, y: pos[i].y + nh - 14, class: 't3' }, ''), s('text', { x: pos[i].x + nw - 12, y: pos[i].y + 20, class: 't2', 'text-anchor': 'end' }, ''));
      g.addEventListener('click', () => pick(i)); g.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(i); } });
      nodeEls.push(g); svg.append(g);
    });
    pkt = s('circle', { r: 5, fill: 'var(--live)', opacity: 0 }); svg.append(pkt); gwrap.append(svg);
    gwrap.style.minHeight = mob ? totH + 'px' : ''; stageState.forEach((st, i) => paintNode(i)); pick(selStage, true);
  }
  function paintNode(i) {
    const g = nodeEls[i]; if (!g) return; const st = stageState[i] || 'idle'; g.classList.toggle('act', st === 'act'); g.classList.toggle('done', st === 'done');
    const n = nc[i], texts = g.querySelectorAll('text'); texts[1].textContent = st === 'done' ? (n.n != null ? nf(n.n) : (n.text ? n.text.replace('Spearman ', 'rho ') : '\u2713')) : st === 'act' ? '\u2026' : '';
    texts[2].textContent = st === 'done' ? `${nf(T.stages[i].seconds, 1)} s` : ''; if (edgeEls[i - 1]) edgeEls[i - 1].classList.toggle('on', st !== 'idle');
  }
  function pick(i, quiet) {
    selStage = i; const st = T.stages[i]; nodeEls.forEach((g, k) => g.style.outline = ''); const done = stageState[i] === 'done';
    detail.innerHTML = ''; detail.append(h('b', {}, `${String(i + 1).padStart(2, '0')} ${st.stage}`), h('div', { style: 'margin-top:4px' }, done || !stageState.length || stageState.every((x) => !x) ? st.detail : 'Not reached yet in this replay.'), h('div', { class: 'mono faint', style: 'margin-top:6px;font-size:11px' }, `recorded runtime ${nf(st.seconds, 2)} s · dots between nodes are illustrative; counts are real`));
    if (!quiet) log('sel', `stage ${i + 1}: ${st.stage}`);
  }
  function packet(i, ms) {
    return new Promise((res) => { if (i < 1 || reduced()) return res(); const p = edgeEls[i - 1]; const Lh = p.getTotalLength(); const t0 = performance.now(); const myTok = runTok; pkt.setAttribute('opacity', 1);
      const f = (t) => { if (myTok !== runTok) return res(); const k = clamp((t - t0) / ms, 0, 1); const pt = p.getPointAtLength(Lh * k); pkt.setAttribute('cx', pt.x); pkt.setAttribute('cy', pt.y); if (k < 1) requestAnimationFrame(f); else { pkt.setAttribute('opacity', 0); res(); } }; requestAnimationFrame(f); });
  }
  function reset() { runTok++; running = false; done = false; stageState.length = 0; setLive(false); timers.forEach(clearTimeout); timers.clear(); prog.firstChild.style.width = '0'; prog.setAttribute('aria-valuenow', 0); runBtn.disabled = false; skipBtn.disabled = false; }
  async function start() {
    if (running || (mode === 'seq' && !seqInfo)) return; reset(); running = true; const my = runTok; renderRight(); runBtn.disabled = true; buildGraph();
    setLive(true, 'replay running'); log('run', `replay start · ${T.run} · ${T.name}`); if (mode === 'seq') log('warn', `pasted sequence (${seqInfo.len} aa) accepted for preview; replaying recorded target instead`);
    for (let i = 0; i < 8; i++) {
      if (my !== runTok) return; stageState[i] = 'act'; paintNode(i); pick(i, true); const st = T.stages[i];
      const dur = reduced() ? 0 : 520 + Math.min(1500, Math.sqrt(st.seconds) * 190);
      await Promise.all([packet(i, Math.min(dur, 700)), wait(dur)]); if (my !== runTok) return;
      stageState[i] = 'done'; paintNode(i); pick(i, true); prog.firstChild.style.width = (i + 1) / 8 * 100 + '%'; prog.setAttribute('aria-valuenow', i + 1);
      log('run', `${String(i + 1).padStart(2, '0')} ${st.stage}: ${st.detail} [recorded ${nf(st.seconds, 2)} s]`);
    }
    running = false; done = true; setLive(false); runBtn.disabled = false; log('run', `replay complete · ${T.candidates.length} candidates shortlisted · open #/results/${T.key}`); renderRight();
  }
  function skip() {
    if (!running && !done) { /* jump straight to final state */ }
    runTok++; running = false; timers.forEach(clearTimeout); timers.clear(); for (let i = 0; i < 8; i++) { stageState[i] = 'done'; paintNode(i); } prog.firstChild.style.width = '100%'; done = true; setLive(false); pkt.setAttribute('opacity', 0); runBtn.disabled = false; renderRight(); pick(7, true); log('run', 'replay skipped to end (counts are the recorded ones)');
  }

  const crumbs = () => [{ label: 'AffinityLens', href: '#/' }, { label: 'Discover' }, { label: T.name.replace(/ \(.*/, '') }];
  setCrumbs(crumbs()); paintTargets(); renderRight();
  const ro = new ResizeObserver(() => { clearTimeout(ro.t); ro.t = setTimeout(buildGraph, 90); }); ro.observe(gwrap);
  requestAnimationFrame(() => { buildGraph(); if (q.get('t')) start(); });
  return { destroy() { runTok++; timers.forEach(clearTimeout); ro.disconnect(); setLive(false); } };
}
