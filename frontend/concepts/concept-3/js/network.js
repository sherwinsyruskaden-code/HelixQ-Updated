// Force-directed similarity network drawn on canvas. Edges = each shortlisted candidate -> its most similar other shortlisted candidate (value reported by the run).
import { reduced, clamp } from './util.js';

export function createNetwork(host, { nodes: cands, edges }, cb) {
  const cv = document.createElement('canvas'); host.append(cv); const ctx = cv.getContext('2d');
  let W = 0, H = 0, dpr = 1, raf = 0, visible = true, hover = null, sel = null, cmp = new Set(), drag = null, heat = 1, dead = false;
  const lo = Math.min(...cands.map((c) => c.pred)), hi = Math.max(...cands.map((c) => c.pred));
  const N = cands.map((c, i) => ({ id: c.id, c, x: Math.cos(i / cands.length * 6.283) * 120, y: Math.sin(i / cands.length * 6.283) * 120, vx: 0, vy: 0, r: 13 + (c.pred - lo) / Math.max(hi - lo, .01) * 11 }));
  const byId = Object.fromEntries(N.map((n) => [n.id, n]));
  const E = edges.filter((e) => byId[e.a] && byId[e.b]).map((e) => ({ a: byId[e.a], b: byId[e.b], sim: e.sim }));
  const css = () => getComputedStyle(document.documentElement);

  function size() {
    const r = host.getBoundingClientRect(); W = Math.max(r.width, 50); H = Math.max(r.height, 50); dpr = Math.min(devicePixelRatio || 1, 2);
    cv.width = W * dpr; cv.height = H * dpr; ctx.setTransform(dpr, 0, 0, dpr, 0, 0); heat = Math.max(heat, .4); kick();
  }
  function step() {
    const sc = Math.min(W, H) / 560; let ke = 0;
    for (let i = 0; i < N.length; i++) for (let j = i + 1; j < N.length; j++) {
      const a = N[i], b = N[j]; let dx = a.x - b.x, dy = a.y - b.y, d2 = dx * dx + dy * dy + 40; const d = Math.sqrt(d2);
      const f = (11000 * sc * sc) / d2; dx /= d; dy /= d; a.vx += dx * f; a.vy += dy * f; b.vx -= dx * f; b.vy -= dy * f;
    }
    for (const e of E) {
      const dx = e.b.x - e.a.x, dy = e.b.y - e.a.y, d = Math.hypot(dx, dy) || 1; const rest = (95 + (1 - e.sim) * 250) * sc; const f = (d - rest) * .035;
      e.a.vx += dx / d * f; e.a.vy += dy / d * f; e.b.vx -= dx / d * f; e.b.vy -= dy / d * f;
    }
    for (const n of N) {
      n.vx -= n.x * .004; n.vy -= n.y * .004; n.vx *= .82; n.vy *= .82;
      if (drag && drag.n === n) { n.vx = n.vy = 0; continue; }
      n.x += n.vx * heat; n.y += n.vy * heat; ke += n.vx * n.vx + n.vy * n.vy;
    }
    heat = Math.max(heat * .992, .25); return ke;
  }
  const P = (n) => [W / 2 + n.x, H / 2 + n.y];
  function colorOf(n) { const k = (n.c.pred - lo) / Math.max(hi - lo, .01); return `hsl(${255 - k * 40} ${70 + k * 10}% ${56 + k * 6}%)`; }
  function draw() {
    const s = css(), tx = s.getPropertyValue('--tx').trim(), tx2 = s.getPropertyValue('--tx2').trim(), line = s.getPropertyValue('--line2').trim(), bg = s.getPropertyValue('--panel-s').trim();
    ctx.clearRect(0, 0, W, H); ctx.font = '500 11px "JetBrains Mono",monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    for (const e of E) {
      const [x1, y1] = P(e.a), [x2, y2] = P(e.b); const on = hover && (e.a.id === hover || e.b.id === hover) || sel && (e.a.id === sel || e.b.id === sel);
      ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.lineWidth = 1 + e.sim * 4; ctx.strokeStyle = on ? '#8b7bff' : line; ctx.globalAlpha = on ? 1 : .8; ctx.stroke(); ctx.globalAlpha = 1;
      if (on || E.length < 14) { ctx.fillStyle = on ? tx : tx2; ctx.globalAlpha = on ? 1 : .6; ctx.fillText(e.sim.toFixed(2), (x1 + x2) / 2, (y1 + y2) / 2 - 8); ctx.globalAlpha = 1; }
    }
    for (const n of N) {
      const [x, y] = P(n); const act = n.id === hover, sl = n.id === sel;
      if (act || sl) { ctx.beginPath(); ctx.arc(x, y, n.r + 7, 0, 6.283); ctx.fillStyle = 'rgba(123,107,255,.2)'; ctx.fill(); }
      ctx.beginPath(); ctx.arc(x, y, n.r, 0, 6.283); ctx.fillStyle = colorOf(n); ctx.fill();
      ctx.lineWidth = sl ? 3 : 1.5; ctx.strokeStyle = sl ? tx : bg; ctx.stroke();
      if (cmp.has(n.id)) { ctx.beginPath(); ctx.arc(x, y, n.r + 4, 0, 6.283); ctx.setLineDash([3, 3]); ctx.lineWidth = 1.5; ctx.strokeStyle = '#b6f24a'; ctx.stroke(); ctx.setLineDash([]); }
      ctx.fillStyle = '#fff'; ctx.fillText(String(n.c.rank), x, y + .5);
    }
    const t = N.find((n) => n.id === hover);
    if (t) { const [x, y] = P(t); const txt = `${t.id}  ${t.c.pred.toFixed(1)} [${t.c.low.toFixed(1)}, ${t.c.high.toFixed(1)}]`; const w = ctx.measureText(txt).width + 16; const bx = clamp(x - w / 2, 6, W - w - 6), by = y - t.r - 30 < 6 ? y + t.r + 8 : y - t.r - 30;
      ctx.fillStyle = bg; ctx.strokeStyle = line; ctx.lineWidth = 1; ctx.beginPath(); ctx.roundRect(bx, by, w, 22, 6); ctx.fill(); ctx.stroke(); ctx.fillStyle = tx; ctx.textAlign = 'left'; ctx.fillText(txt, bx + 8, by + 11.5); ctx.textAlign = 'center'; }
  }
  function loop() {
    raf = 0; if (dead || !visible || document.hidden) return; const ke = step(); draw();
    if (ke > .02 || drag) raf = requestAnimationFrame(loop);
  }
  function kick() {
    if (dead) return;
    if (reduced()) { for (let i = 0; i < 500; i++) step(); draw(); return; }
    if (!raf) raf = requestAnimationFrame(loop);
  }
  const hit = (e) => { const r = cv.getBoundingClientRect(); const mx = e.clientX - r.left, my = e.clientY - r.top; let best = null, bd = 1e9; for (const n of N) { const [x, y] = P(n); const d = Math.hypot(x - mx, y - my); if (d < n.r + 6 && d < bd) { best = n; bd = d; } } return best; };
  cv.addEventListener('pointermove', (e) => {
    if (drag) { const r = cv.getBoundingClientRect(); drag.n.x = e.clientX - r.left - W / 2; drag.n.y = e.clientY - r.top - H / 2; drag.moved = true; heat = 1; kick(); return; }
    const n = hit(e); const id = n ? n.id : null; cv.style.cursor = n ? 'pointer' : 'default'; if (id !== hover) { hover = id; cb.onHover?.(id); if (reduced()) draw(); else kick(); draw(); }
  });
  cv.addEventListener('pointerdown', (e) => { const n = hit(e); if (n) { cv.setPointerCapture(e.pointerId); drag = { n, moved: false }; heat = 1; } });
  const up = () => { if (!drag) return; const d = drag; drag = null; if (!d.moved) cb.onSelect?.(d.n.id); heat = .8; kick(); };
  cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', () => { drag = null; });
  cv.addEventListener('pointerleave', () => { if (!drag && hover) { hover = null; cb.onHover?.(null); draw(); } });
  cv.tabIndex = 0; cv.setAttribute('role', 'img'); cv.setAttribute('aria-label', 'Similarity network of the shortlisted candidates. Use the table for keyboard access; arrow keys move the selection.');
  cv.addEventListener('keydown', (e) => { if (!/Arrow/.test(e.key)) return; const i = N.findIndex((n) => n.id === sel); const j = clamp((i < 0 ? 0 : i + (/Right|Down/.test(e.key) ? 1 : -1)), 0, N.length - 1); cb.onSelect?.(N[j].id); e.preventDefault(); });
  const ro = new ResizeObserver(size); ro.observe(host);
  const io = new IntersectionObserver((es) => { visible = es[0].isIntersecting; if (visible) kick(); }); io.observe(host);
  const vis = () => { if (!document.hidden) kick(); }; document.addEventListener('visibilitychange', vis);
  size();
  return {
    setHover(id) { hover = id; draw(); }, setSelect(id) { sel = id; draw(); }, setCompare(s) { cmp = s; draw(); }, redraw: draw, reheat() { heat = 1; kick(); },
    destroy() { dead = true; cancelAnimationFrame(raf); ro.disconnect(); io.disconnect(); document.removeEventListener('visibilitychange', vis); cv.remove(); },
  };
}
