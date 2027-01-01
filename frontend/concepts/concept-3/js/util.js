export const D = window.AL_DATA;
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];
export const reduced = () => matchMedia('(prefers-reduced-motion: reduce)').matches;
export const isMobile = () => matchMedia('(max-width: 820px)').matches;
export const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
export const nf = (n, d = 0) => Number(n).toLocaleString('en-GB', { minimumFractionDigits: d, maximumFractionDigits: d });

export function h(tag, attrs, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k === 'class') e.className = v;
    else if (k === 'html') e.innerHTML = v;
    else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
    else if (k === 'style' && typeof v === 'object') Object.assign(e.style, v);
    else e.setAttribute(k, v === true ? (k.startsWith('aria-') ? 'true' : '') : v);
  }
  for (const c of kids.flat(9)) if (c != null && c !== false) e.append(c.nodeType ? c : document.createTextNode(c));
  return e;
}

export const ICON = {
  home: 'M3 11l9-7 9 7M5 10v10h14V10',
  flow: 'M4 5h6v5H4zM14 14h6v5h-6zM10 7.5h2.5a2 2 0 0 1 2 2V14',
  table: 'M4 5h16v14H4zM4 10h16M4 15h16M10 5v14',
  atom: 'M12 12m-1.5 0a1.5 1.5 0 1 0 3 0a1.5 1.5 0 1 0-3 0M12 3c3 0 4 4 4 9s-1 9-4 9-4-4-4-9 1-9 4-9zM4.5 7.5c1.5-2.6 6-1.2 9.5 3.5s4.9 9 2.5 9.9c-2.6 1-6-1.200-9.500-6.500S2.300 8.600 4.500 7.500z',
  book: 'M5 4h11a3 3 0 0 1 3 3v13H8a3 3 0 0 1-3-3zM5 17a3 3 0 0 1 3-3h11',
  search: 'M11 11m-6 0a6 6 0 1 0 12 0a6 6 0 1 0-12 0M20 20l-4.500-4.500',
  sun: 'M12 12m-4 0a4 4 0 1 0 8 0a4 4 0 1 0-8 0M12 2v2.500M12 19.500V22M2 12h2.500M19.500 12H22M4.900 4.900l1.800 1.800M17.300 17.300l1.800 1.800M4.900 19.100l1.800-1.800M17.300 6.700l1.800-1.800',
  term: 'M4 5h16v14H4zM7.500 9.500l3 2.500-3 2.500M12.500 15h4',
  menu: 'M4 7h16M4 12h16M4 17h16',
  dl: 'M12 4v11M7 11l5 5 5-5M5 20h14',
  x: 'M6 6l12 12M18 6L6 18',
  play: 'M7 5l12 7-12 7z',
  check: 'M5 12.500l4.500 4.500L19 7.500',
};
export function icon(name, size = 18) {
  const s = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  s.setAttribute('viewBox', '0 0 24 24'); s.setAttribute('width', size); s.setAttribute('height', size);
  s.setAttribute('fill', 'none'); s.setAttribute('stroke', 'currentColor'); s.setAttribute('stroke-width', '1.6');
  s.setAttribute('stroke-linecap', 'round'); s.setAttribute('stroke-linejoin', 'round'); s.setAttribute('aria-hidden', 'true');
  const p = document.createElementNS('http://www.w3.org/2000/svg', 'path'); p.setAttribute('d', ICON[name]); s.append(p);
  return s;
}

// ---- data helpers -------------------------------------------------------
export const targetByKey = (k) => D.targets.find((t) => t.key === k) || D.targets[0];
export function findCandidate(id) {
  for (const t of D.targets) { const c = t.candidates.find((c) => c.id === id); if (c) return { t, c }; }
  return null;
}
export function cleanSvg(svg) {
  return svg.replace(/<\?xml[^>]*\?>/, '').replace(/width='[\d.]+px' height='[\d.]+px'/, "width='100%' height='100%' preserveAspectRatio='xMidYMid meet'");
}
export const NOV = { potentially_novel: 'Potentially novel', exact_known: 'Known compound', insufficient_evidence: 'Insufficient evidence' };
export const FEAS = { passed: 'Passed rules', warn: 'Warnings', failed: 'Failed' };
export const feasLabel = (f) => FEAS[f] || String(f).replace(/_/g, ' ');
export function stageFacts(t) {
  const S = t.stages, g = (i) => S[i] || {};
  const rejected = Object.values(g(4).rejected_by || {}).reduce((a, b) => a + b, 0);
  const passed = (g(3).unique_valid ?? 0) - rejected;
  const checked = Object.values(g(6).counts || {}).reduce((a, b) => a + b, 0);
  const novelN = (g(6).counts || {}).potentially_novel ?? g(7).pool;
  return {
    evidence: g(1).compounds, generated: g(3).generated, unique: g(3).unique_valid, rejected, passed,
    checked, novel: novelN, shortlisted: g(7).k ?? t.candidates.length,
  };
}
// stage index -> {n, label} used by landing + discovery (all numbers derived from target.stages)
export function nodeCounts(t) {
  const f = stageFacts(t), m = t.model;
  return [
    { n: null, label: 'target checked', short: 'Target' },
    { n: f.evidence, label: 'measured compounds', short: 'Evidence' },
    { n: null, text: `Spearman ${nf(m.spearman, 2)}`, label: 'scaffold-grouped validation', short: 'Model' },
    { n: f.generated, label: 'candidates generated', short: 'Generate' },
    { n: f.passed, label: 'pass structure rules', short: 'Filter' },
    { n: f.passed, label: 'compounds scored', short: 'Predict' },
    { n: f.checked, label: 'checked for novelty', short: 'Novelty' },
    { n: f.shortlisted, label: 'shortlisted', short: 'Select' },
  ];
}
export function parseNeighbour(c) {
  const m = /alongside (\S+?): structural similarity only ([\d.]+)/.exec(c.why);
  return m ? { id: m[1], sim: parseFloat(m[2]) } : null;
}
export const fmtInt = (v) => v == null ? '' : nf(v);

// ---- run log ------------------------------------------------------------
const logSubs = new Set(); export const logLines = [];
export function log(kind, msg) {
  const d = new Date(); const ts = d.toTimeString().slice(0, 8);
  const line = { ts, kind, msg }; logLines.push(line); if (logLines.length > 400) logLines.shift();
  logSubs.forEach((f) => f(line));
}
export const onLog = (f) => { logSubs.add(f); return () => logSubs.delete(f); };

// ---- tween --------------------------------------------------------------
export const ease = { out: (t) => 1 - Math.pow(1 - t, 3), inOut: (t) => t < .5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2 };
export function tween(ms, fn, e = ease.inOut) {
  if (reduced()) { fn(1); return { cancel() {} }; }
  let raf, t0 = performance.now(), stop = false;
  const step = (t) => { if (stop) return; const k = clamp((t - t0) / ms, 0, 1); fn(e(k)); if (k < 1) raf = requestAnimationFrame(step); };
  raf = requestAnimationFrame(step);
  return { cancel() { stop = true; cancelAnimationFrame(raf); } };
}

// ---- segmented control with sliding indicator ---------------------------
export function segmented(options, value, onChange, label) {
  const root = h('div', { class: 'seg', role: 'tablist', 'aria-label': label || '' });
  const ind = h('span', { class: 'seg-ind' }); root.append(ind);
  const btns = options.map((o) => {
    const b = h('button', { type: 'button', role: 'tab', class: 'seg-b', 'data-v': o.v, onclick: () => set(o.v, true) }, o.label);
    root.append(b); return b;
  });
  function place() {
    const b = btns.find((x) => x.dataset.v === value); if (!b) return;
    ind.style.width = b.offsetWidth + 'px'; ind.style.transform = `translateX(${b.offsetLeft}px)`;
    btns.forEach((x) => { const on = x === b; x.setAttribute('aria-selected', on); x.tabIndex = on ? 0 : -1; });
  }
  function set(v, emit) { value = v; place(); if (emit) onChange(v); }
  root.addEventListener('keydown', (e) => {
    if (e.key !== 'ArrowRight' && e.key !== 'ArrowLeft') return;
    const i = btns.findIndex((x) => x.dataset.v === value); const n = btns[(i + (e.key === 'ArrowRight' ? 1 : btns.length - 1)) % btns.length];
    set(n.dataset.v, true); n.focus();
  });
  requestAnimationFrame(place); if (document.fonts) document.fonts.ready.then(place);
  new ResizeObserver(place).observe(root);
  root.set = (v) => set(v, false);
  return root;
}

// ---- resizable panels (CSS grid vars + handles) -------------------------
export function splitter(handle, grid, varName, side, min, max) {
  const key = 'al3-' + varName + '-' + (grid.dataset.k || '');
  const saved = parseInt(sessionStorage.getItem(key), 10);
  if (saved) grid.style.setProperty(varName, saved + 'px');
  handle.setAttribute('role', 'separator'); handle.setAttribute('aria-orientation', 'vertical'); handle.tabIndex = 0;
  handle.setAttribute('aria-label', 'Resize panel');
  const cur = () => parseInt(getComputedStyle(grid).getPropertyValue(varName), 10) || 280;
  const apply = (w) => { w = clamp(w, min, max); grid.style.setProperty(varName, w + 'px'); sessionStorage.setItem(key, w); };
  handle.addEventListener('pointerdown', (e) => {
    e.preventDefault(); handle.setPointerCapture(e.pointerId); handle.classList.add('drag');
    const x0 = e.clientX, w0 = cur();
    const mv = (ev) => apply(w0 + (side === 'left' ? ev.clientX - x0 : x0 - ev.clientX));
    const up = () => { handle.classList.remove('drag'); handle.removeEventListener('pointermove', mv); handle.removeEventListener('pointerup', up); };
    handle.addEventListener('pointermove', mv); handle.addEventListener('pointerup', up);
  });
  handle.addEventListener('keydown', (e) => {
    if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') return;
    const d = (e.key === 'ArrowRight' ? 1 : -1) * (side === 'left' ? 1 : -1) * 24; apply(cur() + d); e.preventDefault();
  });
  handle.addEventListener('dblclick', () => { grid.style.removeProperty(varName); sessionStorage.removeItem(key); });
}

// ---- reveal on scroll ----------------------------------------------------
export function revealAll(root, scroller) {
  const els = $$('[data-rv]', root);
  if (reduced() || !('IntersectionObserver' in window)) { els.forEach((e) => e.classList.add('in')); return () => {}; }
  const io = new IntersectionObserver((es) => es.forEach((en) => { if (en.isIntersecting) { en.target.classList.add('in'); io.unobserve(en.target); } }), { root: scroller || null, threshold: 0.12 });
  els.forEach((e) => io.observe(e));
  return () => io.disconnect();
}

export function download(name, text, mime) {
  const a = h('a', { href: URL.createObjectURL(new Blob([text], { type: mime })), download: name });
  document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
export function intervalBar(c, lo, hi, med) {
  const s = (v) => ((v - lo) / (hi - lo) * 100).toFixed(2);
  const bar = h('span', { class: 'ivb', role: 'img', 'aria-label': `Predicted ${c.pred}, 90 percent interval ${c.low} to ${c.high}` });
  bar.append(h('i', { class: 'ivb-r', style: { left: s(c.low) + '%', width: (s(c.high) - s(c.low)) + '%' } }), h('i', { class: 'ivb-p', style: { left: s(c.pred) + '%' } }));
  if (med != null) bar.append(h('i', { class: 'ivb-m', style: { left: s(med) + '%' }, title: `Median known active ${med}` }));
  return bar;
}
