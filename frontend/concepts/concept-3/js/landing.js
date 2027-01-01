import { D, h, $, $$, reduced, nf, clamp, nodeCounts, stageFacts, revealAll } from './util.js';
import { setCrumbs } from './main.js';

export const workspace = false;
const SVGNS = 'http://www.w3.org/2000/svg';
const s = (tag, a = {}, ...k) => { const e = document.createElementNS(SVGNS, tag); for (const [x, v] of Object.entries(a)) e.setAttribute(x, v); k.forEach((c) => e.append(c.nodeType ? c : document.createTextNode(c))); return e; };


export function mount(root, _arg, ctx) {
  setCrumbs([{ label: 'AffinityLens' }, { label: 'Overview' }]);
  const T = D.targets[0]; const nc = nodeCounts(T); const timers = []; let dead = false;

  root.append(
    h('div', { class: 'wrap hero' },
      h('div', {},
        h('div', { class: 'lbl', 'data-rv': '', style: '--i:0' }, 'Protein target in, ranked shortlist out'),
        h('h1', { 'data-rv': '', style: '--i:1' }, 'Ten candidates, ', h('em', {}, 'each with its evidence'), ' attached.'),
        h('p', { class: 'lede', 'data-rv': '', style: '--i:2' }, 'AffinityLens identifies a protein, loads measured chemistry from ChEMBL, validates a model for that target, generates and filters analogues, predicts potency with an interval, checks databases for prior art, and selects a varied shortlist of up to ten.'),
        h('div', { class: 'cta', 'data-rv': '', style: '--i:3' },
          h('a', { class: 'btn pri lg', href: '#/discover' }, 'Start a discovery run'),
          h('a', { class: 'btn lg', href: '#/results/' + T.key }, 'Open a recorded result')))
      , h('div', { class: 'diagram', 'data-rv': '', style: '--i:2', id: 'dg' })),
  );

  // ---------- hero pipeline diagram ----------
  const dg = $('#dg', root); const cols = 4, nw = 122, nh = 76, gx = 138, gy = 112;
  const svg = s('svg', { viewBox: `0 0 ${cols * gx - 16 + 16} ${gy + nh + 12}`, role: 'img', 'aria-label': 'Pipeline of eight stages: check target, load evidence, validate model, generate, filter, predict, check novelty, select.' });
  const pos = nc.map((_, i) => { const r = i < 4 ? 0 : 1; const c = r ? 3 - (i - 4) : i; return { x: 8 + c * gx, y: 8 + r * gy }; });
  const edges = [], nodes = [];
  for (let i = 0; i < 7; i++) {
    const a = pos[i], b = pos[i + 1]; let d;
    if (a.y === b.y) { const r = a.x < b.x; d = `M${r ? a.x + nw : a.x} ${a.y + nh / 2} L${r ? b.x : b.x + nw} ${b.y + nh / 2}`; } else d = `M${a.x + nw / 2} ${a.y + nh} L${b.x + nw / 2} ${b.y}`;
    const p = s('path', { d, class: 'ge' }); edges.push(p); svg.append(p);
  }
  nc.forEach((n, i) => {
    const g = s('g', { class: 'gn' }, s('rect', { x: pos[i].x, y: pos[i].y, width: nw, height: nh, rx: 9 }),
      s('text', { x: pos[i].x + 12, y: pos[i].y + 20, class: 'nn' }, String(i + 1).padStart(2, '0')),
      s('text', { x: pos[i].x + 12, y: pos[i].y + 42, style: 'font-size:13px;font-family:var(--f-ui);font-weight:600' }, n.short),
      s('text', { x: pos[i].x + 12, y: pos[i].y + 62, class: 'nn' }, n.n != null ? nf(n.n) : (n.text || 'resolved')));
    nodes.push(g); svg.append(g);
  });
  const pk = s('circle', { r: 4.5, class: 'pkt', opacity: 0 }); svg.append(pk);
  dg.append(svg);
  const big = h('div', { class: 'big', 'aria-live': 'off' }, '0'), what = h('div', { class: 'what' }, '');
  dg.append(h('div', { class: 'counter' }, big, what), h('p', { class: 'faint mono', style: 'margin:10px 0 0;font-size:11px' }, `Replay of recorded run ${T.run} (${T.name.split(' (')[0]}). Counts are read from that run's stage log; this is not a live job.`));

  let cur = -1, cancelAnim = null;
  function setNode(i) {
    nodes.forEach((g, k) => { g.classList.toggle('on', k <= i); g.classList.toggle('cur', k === i); }); edges.forEach((e, k) => e.classList.toggle('on', k < i));
    const n = nc[i]; if (!n) return;
    what.textContent = n.label; const to = n.n;
    if (to == null) { big.textContent = n.text ? n.text.replace('Spearman ', '') : '\u2713'; return; }
    if (reduced()) { big.textContent = nf(to); return; }
    const from = parseInt(big.textContent.replace(/,/g, ''), 10) || 0, t0 = performance.now(); cancelAnim?.();
    let stop = false; cancelAnim = () => { stop = true; };
    const f = (t) => { if (stop || dead) return; const k = clamp((t - t0) / 650, 0, 1), e = 1 - Math.pow(1 - k, 3); big.textContent = nf(Math.round(from + (to - from) * e)); if (k < 1) requestAnimationFrame(f); }; requestAnimationFrame(f);
  }
  function sendPacket(i) {
    if (i < 1 || reduced()) return; const p = edges[i - 1]; const L = p.getTotalLength(); const t0 = performance.now(); pk.setAttribute('opacity', 1);
    const f = (t) => { if (dead) return; const k = clamp((t - t0) / 520, 0, 1); const pt = p.getPointAtLength(L * k); pk.setAttribute('cx', pt.x); pk.setAttribute('cy', pt.y); if (k < 1) requestAnimationFrame(f); else pk.setAttribute('opacity', 0); }; requestAnimationFrame(f);
  }
  if (reduced()) setNode(7); else {
    const tick = () => { if (dead) return; cur = (cur + 1) % 9; if (cur === 8) { nodes.forEach((g) => g.classList.remove('on', 'cur')); edges.forEach((e) => e.classList.remove('on')); big.textContent = '0'; what.textContent = ''; timers.push(setTimeout(tick, 500)); return; } setNode(cur); sendPacket(cur); timers.push(setTimeout(tick, cur === 7 ? 3200 : 1250)); };
    timers.push(setTimeout(tick, 900));
  }

  // ---------- pinned funnel ----------
  let ft = T;
  const pin = h('section', { class: 'pin', id: 'pin', 'aria-label': 'Funnel from generated compounds to shortlist' });
  const inn = h('div', { class: 'pin-in wrap' });
  const chips = h('div', { class: 'tabs-row', role: 'group', 'aria-label': 'Choose a recorded run' });
  const stT = h('h3', { class: 'step-t' }), stD = h('p', { class: 'step-d' });
  const copy = h('div', { class: 'pin-copy' }, h('div', { class: 'lbl' }, 'Scroll to narrow the funnel'), h('h2', {}, 'From thousands of structures to ten.'), chips, h('div', { class: 'lbl', id: 'stepno' }, ''), stT, stD,
    h('p', { class: 'faint mono', style: 'font-size:11px' }, 'Bar widths are log-scaled so the final ten stay visible. All counts come from each run\u2019s stage log.'));
  const funnel = h('div', { class: 'funnel' });
  inn.append(copy, funnel); pin.append(inn); root.append(pin);
  function levels(t) {
    const f = stageFacts(t), c = t.stages[6].counts || {};
    return [
      { n: f.generated, name: 'Generated', title: 'Analogues and fragment recombinations are generated', d: `${nf(f.generated)} structures made from the measured actives; ${nf(f.generated - f.unique)} duplicates removed.` },
      { n: f.unique, name: 'Unique, valid', title: 'Only unique, chemically valid structures continue', d: `${nf(f.unique)} unique valid structures remain.` },
      { n: f.passed, name: 'Pass structure rules', title: 'Structure and feasibility rules remove ' + nf(f.rejected), d: `${nf(f.rejected)} rejected (synthetic accessibility above 6, PAINS alerts); ${nf(f.passed)} are scored by the validated model.` },
      { n: f.checked, name: 'Novelty-checked', title: 'The highest-scoring are checked against ChEMBL and PubChem', d: `${nf(f.checked)} top candidates checked: ${Object.entries(c).map(([k, v]) => `${v} ${k.replace(/_/g, ' ')}`).join(', ')}.` },
      { n: f.novel, name: 'Potentially novel', title: 'Not found in the databases searched', d: `${nf(f.novel)} were not found in the databases searched. That is not proof of novelty.` },
      { n: f.shortlisted, name: 'Shortlist', title: 'A varied shortlist is selected', d: `${t.stages[7].detail}. Solver: ${t.stages[7].solver}${t.stages[7].proved_optimal ? ', proved optimal' : ''}.` },
    ];
  }
  let L = levels(ft), active = -1;
  function paint() {
    L = levels(ft); funnel.textContent = ''; const mx = Math.log(L[0].n);
    L.forEach((l, i) => funnel.append(h('div', { class: 'fl', 'data-i': i, style: `--w:${Math.max(7, Math.log(l.n) / mx * 100).toFixed(1)}%` }, h('span', { class: 'fn' }, l.name), h('span', { class: 'fbar' }, h('i')), h('span', { class: 'fv' }, nf(l.n)))));
    active = -1; update();
  }
  function update() {
    const r = pin.getBoundingClientRect(); const vh = ctx.scroller.clientHeight; const p = clamp(-r.top / Math.max(r.height - vh, 1), 0, .9999);
    const a = reduced() ? L.length - 1 : Math.floor(p * L.length); if (a === active) return; active = a;
    $$('.fl', funnel).forEach((e, i) => { e.classList.toggle('on', i <= a); e.classList.toggle('cur', i === a); });
    $('#stepno', copy).textContent = `Step ${a + 1} of ${L.length} · ${ft.name.split(' (')[0]}`; stT.textContent = L[a].title; stD.textContent = L[a].d;
  }
  D.targets.forEach((t) => { const b = h('button', { class: 'tchip', type: 'button', 'aria-pressed': t === ft, onclick: () => { ft = t; $$('.tchip', chips).forEach((x) => x.setAttribute('aria-pressed', x === b)); paint(); } }, t.disease); chips.append(b); });
  paint();
  let ticking = false; const onScroll = () => { if (!ticking) { ticking = true; requestAnimationFrame(() => { ticking = false; update(); }); } };
  ctx.scroller.addEventListener('scroll', onScroll, { passive: true });

  // ---------- recorded runs ----------
  const best = (t) => t.candidates[0];
  root.append(h('section', { class: 'wrap sect' },
    h('div', { class: 'lbl', 'data-rv': '' }, 'Four recorded runs'), h('h2', { 'data-rv': '' }, 'Real outputs, with the model\u2019s quality beside them.'),
    h('p', { 'data-rv': '' }, 'Each card is one finished run. Model quality is a scaffold-grouped validation on that target\u2019s measured compounds; the interval is the model\u2019s 90 % prediction interval for the top candidate.'),
    h('div', { class: 'cards4' }, D.targets.map((t, i) => { const c = best(t), m = t.model; return h('a', { class: 'tcard', href: '#/results/' + t.key, 'data-rv': '', style: `--i:${i}` },
      h('span', { class: 'lbl' }, t.disease), h('h3', {}, t.name.replace(/ \(.*/, '')),
      h('div', {}, h('div', { class: 'big' }, nf(c.pred, 1)), h('div', { class: 'mono dim', style: 'font-size:11px' }, `top predicted ${t.unit}, 90% interval ${nf(c.low, 1)} to ${nf(c.high, 1)}`)),
      h('div', { class: 'mono dim', style: 'font-size:11px' }, `${nf(m.n_compounds)} measured compounds · Spearman ${nf(m.spearman, 2)} [${nf(m.spearman_ci[0], 2)}, ${nf(m.spearman_ci[1], 2)}]`),
      !m.beats_nearest_neighbour ? h('span', { class: 'badge warn' }, 'nearest-neighbour baseline is as good') : h('span', { class: 'badge ok' }, 'beats nearest-neighbour baseline')); }))));

  root.append(h('section', { class: 'wrap sect', style: 'padding-top:0' },
    h('div', { class: 'lbl', 'data-rv': '' }, 'Read before you trust a number'), h('h2', { 'data-rv': '' }, 'What the shortlist does not tell you.'),
    h('div', { class: 'two-col' }, [
      ['Predicted potency is an estimate', 'It is a model output with an interval, not a measured value and not evidence of efficacy.'],
      ['Conformers are computed shapes', 'A 3D shape is generated by force-field search. It is not an experimental structure and not a binding pose.'],
      ['"Potentially novel" is limited', 'It means no match in the databases searched. It does not prove a compound has never been made.'],
      ['Model quality varies by target', 'Where a nearest-neighbour baseline performs as well as the model, the run says so, and so do these pages.'],
    ].map(([a, b], i) => h('div', { class: 'lim', 'data-rv': '', style: `--i:${i}` }, h('h3', {}, a), h('p', {}, b))))));
  root.append(h('div', { class: 'wrap' }, h('footer', { class: 'foot' }, 'Concept 3 · Instrument. Static design prototype using exported results from real AffinityLens runs. Technical views under Research and methods are design previews.')));

  const stopRv = revealAll(root, ctx.scroller);
  return { destroy() { dead = true; timers.forEach(clearTimeout); cancelAnim?.(); ctx.scroller.removeEventListener('scroll', onScroll); stopRv(); } };
}
