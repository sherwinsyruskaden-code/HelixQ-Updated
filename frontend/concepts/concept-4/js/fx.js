// Motion toolkit: hand-written spring, shared ticker, morphing blobs, drifting cells, reveals.
import { reduced, clamp } from './util.js';

// ---- spring physics (semi-implicit Euler, fixed sub-steps) ----
const springs = new Set(); let springRaf = 0, last = 0;
function springTick(now) {
  const dt = Math.min(0.032, (now - last) / 1000 || 0.016); last = now;
  for (const s of springs) {
    const n = Math.ceil(dt / 0.008), h = dt / n;
    for (let i = 0; i < n; i++) { s.v += (-s.k * (s.x - s.to) - s.c * s.v) * h; s.x += s.v * h; }
    s.fn(s.x);
    if (Math.abs(s.v) < 0.001 && Math.abs(s.x - s.to) < 0.0005) { s.x = s.to; s.fn(s.x); springs.delete(s); }
  }
  springRaf = springs.size ? requestAnimationFrame(springTick) : 0;
}
export function spring(x, fn, { k = 170, c = 15 } = {}) {
  const s = { x, v: 0, to: x, k, c, fn };
  s.go = (to) => {
    if (reduced.matches) { s.x = s.to = to; s.v = 0; fn(to); return; }
    s.to = to; springs.add(s);
    if (!springRaf) { last = performance.now(); springRaf = requestAnimationFrame(springTick); }
  };
  s.stop = () => springs.delete(s);
  return s;
}

// ---- visibility-gated render loop ----
export function loop(el, fn) {
  let vis = true, raf = 0, t0 = performance.now(), dead = false;
  const io = new IntersectionObserver(([e]) => { vis = e.isIntersecting; kick(); }, { rootMargin: '80px' });
  io.observe(el);
  const tick = (now) => { raf = 0; if (dead || !vis || document.hidden) return; fn((now - t0) / 1000); raf = requestAnimationFrame(tick); };
  const kick = () => { if (!raf && !dead && !reduced.matches) raf = requestAnimationFrame(tick); };
  document.addEventListener('visibilitychange', kick);
  if (reduced.matches) fn(0); else kick();
  return () => { dead = true; cancelAnimationFrame(raf); io.disconnect(); document.removeEventListener('visibilitychange', kick); };
}

// ---- organic shapes ----
export function blobPath(cx, cy, r, t, seed, n = 7, amp = 0.16) {
  const p = [];
  for (let i = 0; i < n; i++) {
    const a = (i / n) * Math.PI * 2;
    const rr = r * (1 + amp * (Math.sin(t * 0.55 + seed + i * 1.7) * 0.6 + Math.sin(t * 0.33 + seed * 2 + i * 2.9) * 0.4));
    p.push([cx + Math.cos(a) * rr, cy + Math.sin(a) * rr]);
  }
  let d = `M${p[0][0].toFixed(1)} ${p[0][1].toFixed(1)}`;
  for (let i = 0; i < n; i++) {
    const p0 = p[(i - 1 + n) % n], p1 = p[i], p2 = p[(i + 1) % n], p3 = p[(i + 2) % n];
    d += `C${(p1[0] + (p2[0] - p0[0]) / 6).toFixed(1)} ${(p1[1] + (p2[1] - p0[1]) / 6).toFixed(1)} ${(p2[0] - (p3[0] - p1[0]) / 6).toFixed(1)} ${(p2[1] - (p3[1] - p1[1]) / 6).toFixed(1)} ${p2[0].toFixed(1)} ${p2[1].toFixed(1)}`;
  }
  return d + 'Z';
}
// Animate <path data-blob="cx,cy,r,seed"> elements inside an svg.
export function morphBlobs(svg) {
  const items = [...svg.querySelectorAll('path[data-blob]')].map((p) => ({ p, v: p.dataset.blob.split(',').map(Number) }));
  return loop(svg, (t) => items.forEach(({ p, v }) => p.setAttribute('d', blobPath(v[0], v[1], v[2], t, v[3], 8, v[4] ?? 0.16))));
}

// ---- drifting cells behind the whole app ----
export function cells(canvas) {
  const ctx = canvas.getContext('2d'); let W = 0, H = 0, dpr = 1, mx = 0, my = 0, sy = 0;
  const N = innerWidth < 700 ? 16 : 34;
  const cols = [[190, 214, 150], [248, 183, 132], [201, 187, 236], [143, 190, 130]];
  const arr = Array.from({ length: N }, (_, i) => ({
    x: Math.random(), y: Math.random(), r: 10 + Math.random() * 46, d: 0.15 + Math.random() * 0.85,
    c: cols[i % cols.length], ph: Math.random() * 9, sp: 0.02 + Math.random() * 0.05,
  }));
  const size = () => { dpr = Math.min(devicePixelRatio || 1, 2); W = canvas.width = innerWidth * dpr; H = canvas.height = innerHeight * dpr; };
  size(); addEventListener('resize', size);
  addEventListener('pointermove', (e) => { mx = e.clientX / innerWidth - 0.5; my = e.clientY / innerHeight - 0.5; }, { passive: true });
  addEventListener('scroll', () => { sy = scrollY; }, { passive: true });
  const draw = (t) => {
    ctx.clearRect(0, 0, W, H);
    for (const c of arr) {
      const x = ((c.x + Math.sin(t * c.sp + c.ph) * 0.04 + t * c.sp * 0.02) % 1.1) * W + mx * c.d * 60 * dpr;
      let y = (((c.y - (sy * c.d * 0.00022)) % 1.2) + 1.2) % 1.2 * H + Math.cos(t * c.sp * 1.3 + c.ph) * 20 * dpr + my * c.d * 40 * dpr;
      const r = c.r * c.d * dpr * 1.2, [R, G, B] = c.c;
      const g = ctx.createRadialGradient(x - r * 0.3, y - r * 0.3, r * 0.1, x, y, r);
      g.addColorStop(0, `rgba(255,255,255,${0.5 * c.d})`); g.addColorStop(0.55, `rgba(${R},${G},${B},${0.22 * c.d})`); g.addColorStop(1, `rgba(${R},${G},${B},${0.12 * c.d})`);
      ctx.beginPath();
      const n = 9;
      for (let i = 0; i <= n; i++) {
        const a = (i / n) * Math.PI * 2, rr = r * (1 + 0.07 * Math.sin(t * 0.8 + c.ph + i * 2.1));
        const px = x + Math.cos(a) * rr, py = y + Math.sin(a) * rr;
        i ? ctx.lineTo(px, py) : ctx.moveTo(px, py);
      }
      ctx.closePath(); ctx.fillStyle = g; ctx.fill();
      ctx.lineWidth = dpr; ctx.strokeStyle = `rgba(${R * 0.6 | 0},${G * 0.7 | 0},${B * 0.6 | 0},${0.18 * c.d})`; ctx.stroke();
      ctx.beginPath(); ctx.arc(x + r * 0.12, y + r * 0.1, r * 0.2, 0, 7); ctx.fillStyle = `rgba(${R * 0.7 | 0},${G * 0.75 | 0},${B * 0.7 | 0},${0.2 * c.d})`; ctx.fill();
    }
  };
  return loop(canvas, draw);
}

// ---- scroll reveals with stagger ----
let io;
export function reveal(root = document) {
  io ??= new IntersectionObserver((es) => es.forEach((e) => { if (e.isIntersecting) { e.target.classList.add('in'); io.unobserve(e.target); } }), { threshold: 0.12, rootMargin: '0px 0px -6% 0px' });
  root.querySelectorAll('[data-r]').forEach((el, i) => {
    if (reduced.matches) { el.classList.add('in'); return; }
    el.style.setProperty('--i', el.dataset.i ?? (i % 6));
    io.observe(el);
  });
}
export function countUp(el, to, ms = 900, dec = 0) {
  if (reduced.matches) { el.textContent = Number(to).toLocaleString('en-GB', { minimumFractionDigits: dec, maximumFractionDigits: dec }); return; }
  const t0 = performance.now();
  const f = (n) => { const k = clamp((n - t0) / ms, 0, 1), e = 1 - Math.pow(1 - k, 3); el.textContent = (to * e).toLocaleString('en-GB', { minimumFractionDigits: dec, maximumFractionDigits: dec }); if (k < 1) requestAnimationFrame(f); };
  requestAnimationFrame(f);
}
