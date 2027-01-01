import { $, $$, clamp, reduced, coarse } from './util.js';

/* ---- activity-gated rAF hub: runs only while the pointer or scroll moved recently ---- */
const fns = new Set();
let raf = 0, idleAt = 0;
export function poke(ms = 1400) { idleAt = performance.now() + ms; if (!raf && !document.hidden) raf = requestAnimationFrame(tick); }
export function hub(fn) { fns.add(fn); poke(); return () => fns.delete(fn); }
function tick(now) {
  raf = 0;
  fns.forEach((f) => f(now));
  if (now < idleAt && !document.hidden) raf = requestAnimationFrame(tick);
}
addEventListener('scroll', () => poke(), { passive: true });
addEventListener('pointermove', () => poke(), { passive: true });
addEventListener('resize', () => poke(), { passive: true });

export const cur = { set() {} };
export const ptr = { x: -9999, y: -9999, nx: 9, ny: 9 };
addEventListener('pointermove', (e) => { ptr.x = e.clientX; ptr.y = e.clientY; ptr.nx = (e.clientX / innerWidth) * 2 - 1; ptr.ny = -((e.clientY / innerHeight) * 2 - 1); }, { passive: true });

/* ---- cursor ---- */
export function initCursor() {
  const el = $('#cursor'); if (!el) return;
  if (coarse()) { el.remove(); return; }
  document.documentElement.classList.add('has-cursor');
  const label = $('.label', el);
  let x = ptr.x, y = ptr.y, mode = '', text = '';
  const set = (m, t = '') => {
    if (m !== mode) { el.className = m ? 'on ' + m : 'on'; mode = m; }
    if (t !== text) { label.textContent = t; text = t; }
  };
  document.addEventListener('pointerover', (e) => {
    const t = e.target.closest?.('[data-lens], [data-cursor], a, button, input, textarea, select, label, summary, [role="button"]');
    if (!t) return set('', '');
    if (t.dataset.lens !== undefined) return set('lens', t.dataset.lens || 'LENS');
    if (t.dataset.cursor) return set('tag', t.dataset.cursor);
    set('hit', '');
  }, true);
  document.addEventListener('pointerdown', () => el.classList.add('down'));
  document.addEventListener('pointerup', () => el.classList.remove('down'));
  el.classList.add('on');
  cur.set = set;
  hub(() => {
    x += (ptr.x - x) * 0.32; y += (ptr.y - y) * 0.32;
    el.style.transform = `translate3d(${x}px,${y}px,0)`;
    if (Math.abs(ptr.x - x) + Math.abs(ptr.y - y) > 0.5) poke(300);
  });
  // magnetic pull on buttons
  hub(() => {
    if (reduced()) return;
    for (const m of $$('.mag')) {
      const r = m.getBoundingClientRect();
      const cx = r.left + r.width / 2, cy = r.top + r.height / 2;
      const dx = ptr.x - cx, dy = ptr.y - cy, d = Math.hypot(dx, dy), reach = Math.max(r.width, r.height) * 0.9 + 30;
      const k = d < reach ? (1 - d / reach) : 0;
      m.style.transform = k ? `translate(${(dx * 0.28 * k).toFixed(1)}px,${(dy * 0.28 * k).toFixed(1)}px)` : '';
    }
  });
  return { set };
}

/* ---- kinetic type: skew/stretch with scroll velocity, letters rise toward the cursor ---- */
let lastY = scrollY, vel = 0;
export function initKinetic() {
  hub(() => {
    const y = scrollY; vel += ((y - lastY) - vel) * 0.18; lastY = y;
    if (Math.abs(vel) > 0.3) poke(300);
    if (reduced()) return;
    for (const el of $$('.kin')) {
      const r = el.getBoundingClientRect();
      if (r.bottom < -50 || r.top > innerHeight + 50) continue;
      const v = clamp(vel, -90, 90);
      el.style.transform = `skewX(${(-v * 0.16).toFixed(2)}deg) scaleY(${(1 + Math.abs(v) * 0.006).toFixed(3)})`;
      const inside = ptr.y > r.top - 80 && ptr.y < r.bottom + 80;
      for (const k of el.querySelectorAll('.k')) {
        if (!k._cx || k._w !== innerWidth) { const b = k.getBoundingClientRect(); k._cx = b.left + b.width / 2; k._w = innerWidth; }
        const dx = (ptr.x - k._cx) / (innerWidth > 800 ? 170 : 90);
        const i = inside ? Math.exp(-dx * dx) : 0;
        k.style.setProperty('--i', i.toFixed(3));
      }
    }
  });
}

/* ---- wipe transition ---- */
const WIPES = [
  ['polygon(0 0,0 0,0 100%,0 100%)', 'polygon(0 0,100% 0,100% 100%,0 100%)', 'polygon(100% 0,100% 0,100% 100%,100% 100%)'],
  ['polygon(0 100%,100% 100%,100% 100%,0 100%)', 'polygon(0 0,100% 0,100% 100%,0 100%)', 'polygon(0 0,100% 0,100% 0,0 0)'],
  ['polygon(100% 0,100% 0,100% 100%,100% 100%)', 'polygon(0 0,100% 0,100% 100%,0 100%)', 'polygon(0 0,0 0,0 100%,0 100%)'],
  ['polygon(0 0,0 0,-30% 100%,0 100%)', 'polygon(0 0,130% 0,100% 100%,-30% 100%)', 'polygon(130% 0,130% 0,100% 100%,100% 100%)'],
];
let wipeN = 0;
export async function wipe(label, swap, tone = 'acid') {
  const w = $('#wipe'), l = $('#wipe-label');
  if (reduced()) { await swap(); return; }
  const set = WIPES[wipeN++ % WIPES.length];
  l.textContent = label; w.className = tone; w.style.display = 'flex';
  const a = w.animate([{ clipPath: set[0] }, { clipPath: set[1] }], { duration: 430, easing: 'cubic-bezier(.76,0,.24,1)', fill: 'forwards' });
  l.animate([{ transform: 'translateY(40%) skewY(6deg)', opacity: 0 }, { transform: 'none', opacity: 1 }], { duration: 430, easing: 'cubic-bezier(.2,.8,.2,1)', fill: 'forwards' });
  await a.finished;
  await swap();
  await new Promise((r) => setTimeout(r, 90));
  const b = w.animate([{ clipPath: set[1] }, { clipPath: set[2] }], { duration: 520, easing: 'cubic-bezier(.76,0,.24,1)', fill: 'forwards' });
  await b.finished;
  w.getAnimations().forEach((x) => x.cancel());
  w.style.display = 'none';
}

export function splitLetters(text, cls = 'k') { return [...text].map((c) => `<span class="${cls}" aria-hidden="true">${c === ' ' ? '&nbsp;' : c}</span>`).join(''); }

/* ---- split-flap counter (aria-label carries the true value) ---- */
export function flap(el, value, { duration = 900, instant = false } = {}) {
  const s = Number(value).toLocaleString('en-GB');
  el.setAttribute('role', 'text'); el.setAttribute('aria-label', s);
  el.innerHTML = [...s].map((c) => (/\d/.test(c) ? '<span class="fl" aria-hidden="true"><b>0</b></span>' : `<span class="fs" aria-hidden="true">${c}</span>`)).join('');
  const cells = $$('.fl b', el);
  const digits = [...s].filter((c) => /\d/.test(c));
  if (instant || reduced()) { cells.forEach((b, i) => (b.textContent = digits[i])); return Promise.resolve(); }
  return Promise.all(cells.map((b, i) => new Promise((res) => {
    const end = performance.now() + duration * (0.45 + 0.55 * (i + 1) / cells.length);
    let n = 0;
    const step = () => {
      if (!b.isConnected) return res();
      if (performance.now() >= end) { b.textContent = digits[i]; b.parentElement.classList.remove('spin'); return res(); }
      b.parentElement.classList.add('spin');
      b.textContent = String((n++ * 7 + i * 3) % 10);
      setTimeout(step, 55 + Math.random() * 25);
    };
    step();
  })));
}

/* set font-size so the element's natural text width equals `width` px */
export function fit(el, width) {
  const prev = el.style.cssText;
  el.style.fontSize = '100px'; el.style.width = 'max-content'; el.style.justifyContent = 'flex-start'; el.style.gap = '0';
  const w = el.getBoundingClientRect().width || 1;
  el.style.cssText = prev;
  el.style.fontSize = (100 * width / w).toFixed(2) + 'px';
}
