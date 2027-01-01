// "Plate": engraved-style C-alpha trace of the experimental target structure (2D canvas, no WebGL).
// The crystallised ligand belongs to the experiment (PDB entry); it is not a candidate pose.
const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;

export function mountPlate(host, s, opts = {}) {
  const cv = document.createElement("canvas");
  host.appendChild(cv);
  const ctx = cv.getContext("2d");
  const ca = s.ca;
  // centre and scale
  const c = [0, 1, 2].map((k) => ca.reduce((a, p) => a + p[k], 0) / ca.length);
  const pts = ca.map((p) => [p[0] - c[0], p[1] - c[1], p[2] - c[2]]);
  const lig = s.ligand.xyz.map((p) => [p[0] - c[0], p[1] - c[1], p[2] - c[2]]);
  const pocket = s.pocket.xyz.map((p) => [p[0] - c[0], p[1] - c[1], p[2] - c[2]]);
  const R = Math.max(...pts.map((p) => Math.hypot(...p)));
  // dense Catmull-Rom spline through the C-alpha positions: flowing engraved lines instead of a zig-zag
  const dense = [];
  for (let i = 0; i < pts.length - 1; i++) {
    const p0 = pts[Math.max(i - 1, 0)], p1 = pts[i], p2 = pts[i + 1], p3 = pts[Math.min(i + 2, pts.length - 1)];
    for (let k = 0; k < 5; k++) {
      const t = k / 5, t2 = t * t, t3 = t2 * t;
      dense.push([0, 1, 2].map((a) => 0.5 * (2 * p1[a] + (-p0[a] + p2[a]) * t + (2 * p0[a] - 5 * p1[a] + 4 * p2[a] - p3[a]) * t2 + (-p0[a] + 3 * p1[a] - 3 * p2[a] + p3[a]) * t3)));
    }
  }
  dense.push(pts[pts.length - 1]);
  let yaw = 0.6, pitch = -0.35, vy = 0, vp = 0, dragging = false, last = null, raf = 0, visible = false, w = 0, h = 0, dpr = 1, autoOn = !reduce, t0 = performance.now();
  let scrollYaw = 0;

  const resize = () => {
    dpr = Math.min(2, devicePixelRatio || 1);
    const r = host.getBoundingClientRect();
    w = r.width; h = r.height;
    cv.width = w * dpr; cv.height = h * dpr;
    draw();
  };
  const ro = new ResizeObserver(resize);
  ro.observe(host);

  function proj(p, cy, sy, cp, sp, sc) {
    const x1 = p[0] * cy + p[2] * sy, z1 = -p[0] * sy + p[2] * cy;
    const y2 = p[1] * cp - z1 * sp, z2 = p[1] * sp + z1 * cp;
    return [w / 2 + x1 * sc, h / 2 + y2 * sc, z2];
  }
  function draw() {
    if (!w) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    const a = yaw + scrollYaw, cy = Math.cos(a), sy = Math.sin(a), cp = Math.cos(pitch), sp = Math.sin(pitch);
    const sc = (Math.min(w, h) * 0.6) / R;
    const P = dense.map((p) => proj(p, cy, sy, cp, sp, sc));
    // engraved shading: three parallel hairlines per segment, weight and darkness by depth
    ctx.lineCap = "round";
    const segs = [];
    for (let i = 0; i < P.length - 1; i++) {
      const a1 = P[i], b = P[i + 1];
      segs.push([(a1[2] + b[2]) / 2, a1, b, i]);
    }
    segs.sort((p, q) => p[0] - q[0]);
    for (const [z, p, q] of segs) {
      const d = (z / R + 1) / 2; // 0 far .. 1 near
      const dx = q[0] - p[0], dy = q[1] - p[1], L = Math.hypot(dx, dy) || 1, nx = -dy / L, ny = dx / L;
      const wd = 1.4 + d * 3.4;
      ctx.strokeStyle = `rgba(22,19,15,${0.16 + d * 0.6})`;
      for (let k = -1; k <= 1; k++) {
        ctx.lineWidth = k === 0 ? 0.9 : 0.55;
        ctx.beginPath();
        ctx.moveTo(p[0] + nx * k * wd * 0.55, p[1] + ny * k * wd * 0.55);
        ctx.lineTo(q[0] + nx * k * wd * 0.55, q[1] + ny * k * wd * 0.55);
        ctx.stroke();
      }
    }
    // pocket residue atoms: pale blue stipple
    ctx.fillStyle = "rgba(46,91,132,.38)";
    for (const p of pocket) {
      const q = proj(p, cy, sy, cp, sp, sc);
      ctx.beginPath(); ctx.arc(q[0], q[1], 1.1 + ((q[2] / R + 1) / 2) * 0.9, 0, 6.3); ctx.fill();
    }
    // crystallised ligand (experimental): vermilion bonds
    ctx.strokeStyle = "#d63a1f"; ctx.lineWidth = 2; ctx.lineCap = "round";
    const L = lig.map((p) => proj(p, cy, sy, cp, sp, sc));
    ctx.beginPath();
    for (const [i, j] of s.ligand.bonds) { ctx.moveTo(L[i][0], L[i][1]); ctx.lineTo(L[j][0], L[j][1]); }
    ctx.stroke();
    ctx.fillStyle = "#d63a1f";
    L.forEach((q) => { ctx.beginPath(); ctx.arc(q[0], q[1], 1.8, 0, 6.3); ctx.fill(); });
    // N/C termini
    const lab = (i, t) => { const q = P[i]; ctx.fillStyle = "#16130f"; ctx.beginPath(); ctx.arc(q[0], q[1], 3.2, 0, 6.3); ctx.fill(); ctx.font = "600 10px 'Instrument Sans',sans-serif"; ctx.fillText(t, q[0] + 7, q[1] + 3); };
    lab(0, "N"); lab(P.length - 1, "C");
    // ligand leader
    const lc = L.reduce((a, q) => [a[0] + q[0] / L.length, a[1] + q[1] / L.length], [0, 0]);
    ctx.strokeStyle = "rgba(214,58,31,.8)"; ctx.lineWidth = 1;
    const ex = lc[0] > w / 2 ? w - 18 : 18, ey = Math.max(30, lc[1] - 56);
    ctx.beginPath(); ctx.moveTo(lc[0], lc[1] - 8); ctx.lineTo(lc[0] + (ex - lc[0]) * 0.3, ey); ctx.lineTo(ex, ey); ctx.stroke();
    ctx.fillStyle = "#a82b14"; ctx.font = "600 10px 'Instrument Sans',sans-serif"; ctx.textAlign = lc[0] > w / 2 ? "right" : "left";
    ctx.fillText(`${s.ligand_id}, crystallised ligand`, ex, ey - 5); ctx.textAlign = "left";
  }
  function loop(now) {
    raf = 0;
    if (!visible || document.hidden) return;
    const dt = Math.min(50, now - t0); t0 = now;
    if (!dragging) {
      yaw += vy; pitch += vp; vy *= 0.94; vp *= 0.94;
      if (autoOn && Math.abs(vy) < 0.0006) yaw += dt * 0.00012;
    }
    draw();
    if (autoOn || Math.abs(vy) > 0.0003 || Math.abs(vp) > 0.0003 || dragging) raf = requestAnimationFrame(loop);
  }
  const kick = () => { if (!raf && visible) { t0 = performance.now(); raf = requestAnimationFrame(loop); } };
  const io = new IntersectionObserver((e) => { visible = e[0].isIntersecting; if (visible) kick(); else cancelAnimationFrame(raf), (raf = 0); });
  io.observe(host);
  const vis = () => (!document.hidden && kick());
  document.addEventListener("visibilitychange", vis);
  host.addEventListener("pointerdown", (e) => { dragging = true; last = [e.clientX, e.clientY]; host.classList.add("drag"); host.setPointerCapture(e.pointerId); kick(); });
  host.addEventListener("pointermove", (e) => {
    if (!dragging) return;
    const dx = e.clientX - last[0], dy = e.clientY - last[1]; last = [e.clientX, e.clientY];
    vy = dx * 0.006; vp = dy * 0.004; yaw += vy; pitch = Math.max(-1.3, Math.min(1.3, pitch + vp)); draw();
  });
  const up = () => { dragging = false; host.classList.remove("drag"); vp = 0; kick(); };
  host.addEventListener("pointerup", up); host.addEventListener("pointercancel", up);
  host.addEventListener("keydown", (e) => { if (e.key === "ArrowLeft") yaw -= 0.15; else if (e.key === "ArrowRight") yaw += 0.15; else return; draw(); });
  resize();
  return {
    setScroll(p) { scrollYaw = p * 2.4; if (!raf) draw(); },
    toggleAuto() { autoOn = !autoOn; kick(); return autoOn; },
    get auto() { return autoOn; },
    destroy() { ro.disconnect(); io.disconnect(); cancelAnimationFrame(raf); document.removeEventListener("visibilitychange", vis); cv.remove(); },
  };
}
