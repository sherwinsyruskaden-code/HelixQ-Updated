import { D, $, $$, esc, fmt, int, pipe, reduced, clamp, blobRadius, target } from './util.js';
import { morphBlobs } from './fx.js';
import { MolViewer } from './mol3d.js';

const wave = (fill, flip = false) => `<svg class="wave ${flip ? 'flip' : ''}" viewBox="0 0 2880 120" preserveAspectRatio="none" aria-hidden="true"><path fill="${fill}" d="M0 60Q180 0 360 60T720 60T1080 60T1440 60T1800 60T2160 60T2520 60T2880 60V120H0Z"/></svg>`;
const words = (s) => s.split(' ').map((w, i) => `<span class="w" style="--w:${i}"><span>${esc(w)}</span></span>`).join(' ');

function nodesFor(t) {
  const p = pipe(t), u = t.unit, m = t.model;
  return [
    { k: 'Roots', big: int(p.compounds), sub: 'measured compounds', title: 'Start from measured chemistry', text: `Exact ${u === 'pKi' ? 'Ki' : 'IC50'} values from ChEMBL biochemical assays (${int(p.records)} records before cleaning). The model learns only from these.` },
    { k: 'Generate', big: int(p.generated), sub: `${int(p.unique)} unique and valid`, title: 'Grow new analogues', text: `Small edits of known actives and recombined fragments. ${int(p.dup)} duplicates were dropped.` },
    { k: 'Filter', big: int(p.passed), sub: `pass, ${int(p.rejected)} rejected`, title: 'Prune what cannot be made', text: 'Structure rules reject molecules that are hard to synthesise (synthetic accessibility score above 6) or carry PAINS alerts.' },
    { k: 'Predict', big: int(p.scored), sub: `scored, Spearman ${fmt(m.spearman)}`, title: 'Estimate potency, with a range', text: `Every score comes with a 90 % interval. ${int(p.aboveMedian)} compounds are predicted at or above the median known active.` },
    { k: 'Check', big: int(p.checked), sub: `${p.novel} potentially novel`, title: 'Look in the databases', text: `Top candidates searched in ChEMBL and PubChem: ${p.novel} not found, ${p.insufficient} with insufficient evidence, ${p.known} already known.` },
    { k: 'Choose', big: int(p.k), sub: `chosen from ${p.pool}`, title: 'Pick a varied shortlist', text: `A QUBO selector balances predicted potency against similarity so the ten are not near-copies. Solver: ${p.solver}${p.optimal ? ', proved optimal' : ''}.` },
  ];
}
const modelLine = (t) => {
  const m = t.model;
  return `Model for this target: scaffold-grouped Spearman <b>${fmt(m.spearman)}</b> [${fmt(m.spearman_ci[0])}, ${fmt(m.spearman_ci[1])}], RMSE <b>${fmt(m.rmse)}</b> ${t.unit} units. ${m.beats_nearest_neighbour ? `It beats a nearest-neighbour baseline (RMSE ${fmt(m.rmse_nearest_neighbour_baseline)}).` : `A nearest-neighbour baseline reaches RMSE ${fmt(m.rmse_nearest_neighbour_baseline)}, so it is not clearly better than simple lookup.`}`;
};

export function mount(root) {
  const feat = target('covid19_mpro'), cand = feat.candidates[0], pf = pipe(feat);
  const tgt = (t) => `<article class="cell-card" data-r style="--rad:${blobRadius(t.key)}"><span class="mono tag">${esc(t.model.n_compounds.toLocaleString('en-GB'))} measured compounds</span><h3>${esc(t.disease)}</h3><p>${esc(t.name)}</p><p class="small">${esc(t.rationale)}</p><div class="row"><a class="btn btn-ghost btn-sm" href="#/discover/${t.key}">Replay the run</a><a class="link" href="#/results/${t.key}">See the shortlist</a></div></article>`;
  root.innerHTML = `
  <div class="landing">
  <section class="hero">
    <svg class="hero-blobs" viewBox="0 0 1440 900" preserveAspectRatio="xMidYMid slice" aria-hidden="true">
      <defs>
        <radialGradient id="gA" cx=".35" cy=".3" r=".9"><stop offset="0" stop-color="#e3edc9"/><stop offset="1" stop-color="#b9d09a"/></radialGradient>
        <radialGradient id="gB" cx=".4" cy=".3" r=".9"><stop offset="0" stop-color="#ffe0c2"/><stop offset="1" stop-color="#f7a97c"/></radialGradient>
        <radialGradient id="gC" cx=".4" cy=".3" r=".9"><stop offset="0" stop-color="#e9e2fb"/><stop offset="1" stop-color="#bba9e8"/></radialGradient>
      </defs>
      <path data-blob="1030,420,400,0.4,.14" fill="url(#gA)" opacity=".85"/>
      <path data-blob="1220,200,170,2.1,.2" fill="url(#gB)" opacity=".8"/>
      <path data-blob="560,820,210,4.3,.18" fill="url(#gC)" opacity=".75"/>
      <path data-blob="140,160,120,5.6,.2" fill="url(#gA)" opacity=".6"/>
    </svg>
    <div class="hero-copy">
      <p class="eyebrow mono" data-r>Design preview, real data</p>
      <h1 class="hero-h">${words('A protein goes in. Ten candidate molecules come out.')}</h1>
      <p class="lede" data-r data-i="5">AffinityLens learns from measured chemistry, proposes analogues, filters them, predicts potency with an uncertainty range, checks the databases, and picks a varied shortlist. Every number on this site comes from a real run.</p>
      <div class="cta-row" data-r data-i="6"><a class="btn btn-coral" href="#/discover">Start a discovery</a><a class="btn btn-ghost" href="#/results/covid19_mpro">Read a real result</a></div>
      <p class="hero-facts mono" data-r data-i="7">Shown: ${esc(feat.disease)} run, ${int(pf.generated)} made, ${pf.k} shortlisted.</p>
    </div>
    <figure class="hero-mol" data-r data-i="3">
      <div class="mol-cell" id="hero-gl"></div>
      <figcaption class="mono"><b>${esc(cand.id)}</b> candidate for ${esc(feat.disease)}. Computed shape (MMFF94), not a binding pose. Drag to turn.</figcaption>
    </figure>
    <button class="scroll-cue mono" id="cue" aria-label="Scroll to how a search grows">Scroll</button>
  </section>
  ${wave('#e7edd6')}
  <section class="grow" id="grow">
    <div class="wrap grow-head">
      <p class="eyebrow mono" data-r>How a search grows</p>
      <h2 data-r>Six stages, counted</h2>
      <p class="lede" data-r>Scroll down and the vine extends through each stage of a real run. Choose a target to see its own numbers.</p>
      <div class="seg" role="group" aria-label="Choose target" id="vine-seg">${D.targets.map((t, i) => `<button class="seg-b ${i ? '' : 'on'}" data-k="${t.key}" aria-pressed="${!i}">${esc(t.disease)}</button>`).join('')}<i class="seg-thumb" aria-hidden="true"></i></div>
      <p class="model-line" id="model-line">${modelLine(feat)}</p>
    </div>
    <div class="vine" id="vine"><svg class="vine-svg" aria-hidden="true"><path class="vine-bg"/><path class="vine-fg"/><g class="vine-leaves"></g></svg><div class="vine-nodes"></div></div>
  </section>
  ${wave('#fbf5e8', true)}
  <section class="targets wrap">
    <p class="eyebrow mono" data-r>Four demonstration targets</p>
    <h2 data-r>Real proteins, real shortlists</h2>
    <div class="cell-grid">${D.targets.map(tgt).join('')}</div>
  </section>
  <section class="honest">
    <div class="wrap two">
      <div class="paper" data-r><h2>What a shortlist tells you</h2><ul>
        <li>Which structures a model trained on measured data ranks highest for this protein.</li>
        <li>A 90 % interval around every predicted potency, so you can see how unsure it is.</li>
        <li>Which of them passed structure rules and were not found in ChEMBL or PubChem.</li></ul></div>
      <div class="paper warm" data-r data-i="2"><h2>What it does not tell you</h2><ul>
        <li>That a compound works. Predicted potency is a model estimate, not efficacy or safety.</li>
        <li>That it is new. Not found in the databases searched is not proof of novelty.</li>
        <li>How it binds. A 3D shape is a computed conformer, not a binding pose.</li></ul></div>
    </div>
  </section>
  <section class="closing wrap" data-r>
    <h2>Pick a condition. Plant the search.</h2>
    <p class="lede">One question at a time: choose a condition, confirm the protein, and watch a real run grow.</p>
    <div class="cta-row"><a class="btn btn-coral" href="#/discover">Start a discovery</a><a class="btn btn-ghost" href="#/research">Research and methods</a></div>
  </section>
  <footer class="foot"><p class="mono">Concept 4, organic biotech. Design preview. Predictions are model estimates; conformers are computed shapes; potentially novel means not found in the databases searched.</p></footer>
  </div>`;

  // hero 3D + blobs
  const stops = [morphBlobs($('.hero-blobs', root))];
  const gl = new MolViewer($('#hero-gl', root));
  gl.setMolecule(cand.conformer.atoms, cand.conformer.bonds, cand.conformer.confs, 0);
  $('#cue', root).onclick = () => $('#grow', root).scrollIntoView({ behavior: reduced.matches ? 'auto' : 'smooth' });

  // vine
  const vine = $('#vine', root), svg = $('.vine-svg', vine), bg = $('.vine-bg', vine), fg = $('.vine-fg', vine), leavesG = $('.vine-leaves', vine), nodesEl = $('.vine-nodes', vine);
  let cur = feat, samples = [], total = 0, cum = [], nodeEls = [], leafEls = [], ticking = false;
  function layout() {
    const W = vine.clientWidth, mobile = W < 820, step = mobile ? 290 : 270, n = 6;
    const A = mobile ? 10 : Math.min(200, W * 0.15), x0 = mobile ? 58 : W / 2;
    const pts = Array.from({ length: n }, (_, i) => [x0 + (mobile ? (i % 2 ? 1 : -1) * 6 : (i % 2 ? 1 : -1) * A * (i ? 1 : 0)), 100 + i * step]);
    const H = 100 + (n - 1) * step + 230; vine.style.height = `${H}px`; svg.setAttribute('width', W); svg.setAttribute('height', H); svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
    let d = `M${pts[0][0]} 0 L${pts[0][0]} ${pts[0][1]}`; const segs = [];
    for (let i = 1; i < n; i++) { const [a, b] = [pts[i - 1], pts[i]], k = step * 0.55; segs.push(`M${a[0]} ${a[1]}C${a[0]} ${a[1] + k} ${b[0]} ${b[1] - k} ${b[0]} ${b[1]}`); d += `C${a[0]} ${a[1] + k} ${b[0]} ${b[1] - k} ${b[0]} ${b[1]}`; }
    const last = pts[n - 1]; d += `C${last[0]} ${last[1] + 80} ${last[0] + (mobile ? 6 : 30)} ${last[1] + 120} ${last[0] + (mobile ? 6 : 30)} ${last[1] + 170}`;
    bg.setAttribute('d', d); fg.setAttribute('d', d);
    total = fg.getTotalLength(); fg.style.strokeDasharray = total; fg.style.strokeDashoffset = total;
    // cumulative length at each node (by sampling y)
    samples = []; for (let l = 0; l <= total; l += 8) samples.push(fg.getPointAtLength(l).y);
    cum = pts.map((p) => { const i = samples.findIndex((y) => y >= p[1] - 1); return (i < 0 ? total : i * 8); });
    // leaves along the stem
    leavesG.innerHTML = ''; leafEls = [];
    for (let l = 120, k = 0; l < total - 60; l += 105, k++) {
      const a = fg.getPointAtLength(l), b = fg.getPointAtLength(l + 2), ang = Math.atan2(b.y - a.y, b.x - a.x) * 180 / Math.PI + (k % 2 ? 62 : -62);
      const g = document.createElementNS('http://www.w3.org/2000/svg', 'g'); g.setAttribute('transform', `translate(${a.x} ${a.y}) rotate(${ang})`);
      g.innerHTML = `<path class="tl ${k % 3 === 2 ? 'ap' : ''}" d="M0 0C8-13 30-14 42 0C30 14 8 13 0 0Z"/>`; leavesG.appendChild(g); leafEls.push([l, g.firstChild]);
    }
    // node anchors
    nodesEl.innerHTML = '';
    nodeEls = pts.map((p, i) => {
      const side = mobile ? 1 : (i % 2 ? 1 : -1), el = document.createElement('article');
      el.className = `node ${side > 0 ? 'r' : 'l'} ${i === 0 ? 'root' : ''}`;
      el.style.cssText = `left:${p[0]}px;top:${p[1]}px;--rad:${blobRadius('n' + i)}`;
      const avail = mobile ? W - p[0] - 84 : side > 0 ? W - p[0] - 96 : p[0] - 96;
      el.innerHTML = `<div class="leaf" style="--rad:${blobRadius('leaf' + i, 30, 70)}"><b></b><small></small></div><div class="node-card" style="width:${clamp(avail, 200, 400)}px"><span class="mono tag"></span><h3></h3><p></p></div>`;
      if (i === 0 && !mobile) el.classList.add('c');
      nodesEl.appendChild(el); return el;
    });
    fillNodes(); update();
  }
  function fillNodes() {
    nodesFor(cur).forEach((nd, i) => {
      const el = nodeEls[i]; if (!el) return;
      $('b', el).textContent = nd.big; $('small', el).textContent = nd.sub; $('.tag', el).textContent = nd.k; $('h3', el).textContent = nd.title; $('p', el).textContent = nd.text;
    });
    $('#model-line', root).innerHTML = modelLine(cur);
  }
  function update() {
    ticking = false;
    const r = vine.getBoundingClientRect(), tipY = innerHeight * 0.68 - r.top;
    let L = 0; if (tipY > 0) { const i = samples.findIndex((y) => y >= tipY); L = i < 0 ? total : i * 8; }
    if (reduced.matches) L = total;
    fg.style.strokeDashoffset = total - L;
    nodeEls.forEach((el, i) => el.classList.toggle('on', L >= cum[i] - 4 || (i === 0 && tipY > 80)));
    leafEls.forEach(([l, p]) => p.classList.toggle('on', L > l));
    // hero parallax
    const sy = scrollY; const hb = $('.hero-blobs', root), hm = $('.hero-mol', root);
    if (sy < innerHeight * 1.3 && !reduced.matches) { hb.style.transform = `translate3d(0,${sy * 0.22}px,0)`; hm.style.setProperty('--py', `${-sy * 0.07}px`); }
  }
  const onScroll = () => { if (!ticking) { ticking = true; requestAnimationFrame(update); } };
  addEventListener('scroll', onScroll, { passive: true }); addEventListener('resize', layout);
  layout();
  const seg = $('#vine-seg', root), thumb = $('.seg-thumb', seg);
  const moveThumb = () => { const b = $('.seg-b.on', seg); thumb.style.cssText = `width:${b.offsetWidth}px;transform:translateX(${b.offsetLeft}px)`; };
  seg.addEventListener('click', (e) => {
    const b = e.target.closest('.seg-b'); if (!b) return;
    $$('.seg-b', seg).forEach((x) => { x.classList.toggle('on', x === b); x.setAttribute('aria-pressed', x === b); });
    cur = target(b.dataset.k); moveThumb(); nodeEls.forEach((n) => { n.classList.add('swap'); setTimeout(() => n.classList.remove('swap'), 380); }); setTimeout(fillNodes, 150);
  });
  requestAnimationFrame(moveThumb); document.fonts?.ready.then(moveThumb);
  return { destroy() { stops.forEach((s) => s()); gl.dispose(); removeEventListener('scroll', onScroll); removeEventListener('resize', layout); } };
}
