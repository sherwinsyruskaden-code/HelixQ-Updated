// Scroll story: pathogen -> protein -> pocket -> molecule, drawn in ink on paper (2D canvas, no extra WebGL context).
// Real data: C-alpha trace, pocket residues and crystallised ligand of the experimental structure; conformer of the rank-1 candidate.
// The virion is a schematic. The candidate is shown apart from the protein: it is NOT docked and no pose is implied.
const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
const INK = "22,19,15", RED = "214,58,31", BLUE = "46,91,132";
const sm = (a, b, x) => { const t = Math.min(1, Math.max(0, (x - a) / (b - a))); return t * t * (3 - 2 * t); };
const CPK = { 6: INK, 7: BLUE, 8: RED, 9: "79,122,69", 17: "79,122,69", 16: "184,152,26", 35: "138,61,42", 15: "196,106,18" };

function centre(a) { const c = [0, 1, 2].map((k) => a.reduce((s, p) => s + p[k], 0) / a.length); return { c, pts: a.map((p) => [p[0] - c[0], p[1] - c[1], p[2] - c[2]]) }; }

export function mountStory(root, struct, cand) {
  const section = root.querySelector("#story"), stick = section.querySelector(".story__stick"), cv = section.querySelector("canvas");
  const ctx = cv.getContext("2d");
  const steps = [...section.querySelectorAll("[data-step]")], marks = [...section.querySelectorAll("[data-mark]")];
  const bar = section.querySelector(".story__bar i");

  // protein, centred; ligand and pocket in the same frame
  const { c: cc, pts: ca } = centre(struct.ca);
  const sub = (a) => a.map((p) => [p[0] - cc[0], p[1] - cc[1], p[2] - cc[2]]);
  const lig = sub(struct.ligand.xyz), pocket = sub(struct.pocket.xyz);
  const R = Math.max(...ca.map((p) => Math.hypot(...p)));
  const lc = [0, 1, 2].map((k) => lig.reduce((s, p) => s + p[k], 0) / lig.length);
  const dense = [];
  for (let i = 0; i < ca.length - 1; i++) {
    const p0 = ca[Math.max(i - 1, 0)], p1 = ca[i], p2 = ca[i + 1], p3 = ca[Math.min(i + 2, ca.length - 1)];
    for (let k = 0; k < 4; k++) { const t = k / 4, t2 = t * t, t3 = t2 * t; dense.push([0, 1, 2].map((a) => 0.5 * (2 * p1[a] + (-p0[a] + p2[a]) * t + (2 * p0[a] - 5 * p1[a] + 4 * p2[a] - p3[a]) * t2 + (-p0[a] + 3 * p1[a] - 3 * p2[a] + p3[a]) * t3))); }
  }
  dense.push(ca[ca.length - 1]);

  // schematic virion: dotted sphere with short spikes (deterministic, not data)
  const vir = [], spikes = [];
  const N = 700, ga = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < N; i++) { const y = 1 - (i / (N - 1)) * 2, r = Math.sqrt(1 - y * y), th = ga * i; vir.push([Math.cos(th) * r, y, Math.sin(th) * r]); }
  for (let i = 0; i < 46; i++) { const y = 1 - ((i + 0.5) / 46) * 2, r = Math.sqrt(1 - y * y), th = ga * i * 7; const d = [Math.cos(th) * r, y, Math.sin(th) * r]; spikes.push([d, d.map((v) => v * 1.28)]); }

  // candidate conformer
  const cf = cand.conformer, X = centre(cf.confs[0]).pts, mR = Math.max(...X.map((p) => Math.hypot(...p))) + 0.8;

  let w = 0, h = 0, dpr = 1, p = 0, raf = 0, visible = false, mx = 0, my = 0, smx = 0, smy = 0;
  const resize = () => { dpr = Math.min(2, devicePixelRatio || 1); const r = cv.getBoundingClientRect(); w = r.width; h = r.height; cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); draw(); };
  const ro = new ResizeObserver(resize); ro.observe(cv);

  function rot(pt, cy, sy, cp, sp) { const x1 = pt[0] * cy + pt[2] * sy, z1 = -pt[0] * sy + pt[2] * cy; return [x1, pt[1] * cp - z1 * sp, pt[1] * sp + z1 * cp]; }

  function draw() {
    if (!w) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, w, h);
    const base = Math.min(w, h * 1.1), cx = w * (w < 820 ? 0.5 : 0.69), cy0 = h * (w < 820 ? 0.64 : 0.5);
    const yaw = 0.5 + p * 1.05 + smx * 0.35, pitch = -0.32 + smy * 0.2;
    const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
    const e1 = sm(0, 1, p), e2 = sm(1, 2, p), e3 = sm(2, 3, p);
    ctx.lineCap = "round"; ctx.lineJoin = "round";

    // 1. virion (schematic)
    const aV = 1 - sm(0.25, 0.95, p);
    if (aV > 0.01) {
      const s = base * 0.3 * (1 + 2.2 * e1);
      const P = vir.map((q) => rot(q, cy, sy, cp, sp));
      for (const q of P) { const d = (q[2] + 1) / 2; ctx.fillStyle = `rgba(${INK},${aV * (0.15 + 0.6 * d)})`; ctx.beginPath(); ctx.arc(cx + q[0] * s, cy0 + q[1] * s, 0.8 + 1.3 * d, 0, 6.3); ctx.fill(); }
      ctx.lineWidth = 1;
      for (const [a, b] of spikes) { const A = rot(a, cy, sy, cp, sp), B = rot(b, cy, sy, cp, sp), d = (B[2] + 1) / 2; ctx.strokeStyle = `rgba(${RED},${aV * (0.25 + 0.55 * d)})`; ctx.beginPath(); ctx.moveTo(cx + A[0] * s, cy0 + A[1] * s); ctx.lineTo(cx + B[0] * s, cy0 + B[1] * s); ctx.stroke(); ctx.fillStyle = ctx.strokeStyle; ctx.beginPath(); ctx.arc(cx + B[0] * s, cy0 + B[1] * s, 1.8, 0, 6.3); ctx.fill(); }
    }

    // 2. protein, then focus on the ligand's neighbourhood
    const aP = sm(0.35, 1, p) * (1 - 0.72 * e2) * (1 - sm(2.05, 2.8, p));
    const zoom = 1 + 1.7 * e2;
    if (aP > 0.01) {
      const s = (base * 0.46 / R) * (0.6 + 0.4 * e1) * zoom;
      const f = rot(lc, cy, sy, cp, sp), fx = f[0] * e2, fy = f[1] * e2;
      const T = (q) => { const r = rot(q, cy, sy, cp, sp); return [cx + (r[0] - fx) * s, cy0 + (r[1] - fy) * s, r[2]]; };
      const P = dense.map(T), segs = [];
      for (let i = 0; i < P.length - 1; i++) segs.push([(P[i][2] + P[i + 1][2]) / 2, P[i], P[i + 1]]);
      segs.sort((a, b) => a[0] - b[0]);
      for (const [z, a, b] of segs) { const d = (z / R + 1) / 2; ctx.strokeStyle = `rgba(${INK},${aP * (0.1 + 0.75 * d)})`; ctx.lineWidth = 0.6 + 1.5 * d; ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); }
      const aL = e2 * (1 - sm(2.15, 2.8, p));
      if (aL > 0.01) {
        pocket.forEach((q) => { const t = T(q), d = (t[2] / R + 1) / 2; ctx.fillStyle = `rgba(${BLUE},${aL * (0.3 + 0.5 * d)})`; ctx.beginPath(); ctx.arc(t[0], t[1], 2 + 2 * d, 0, 6.3); ctx.fill(); });
        lig.forEach((q) => { const t = T(q); ctx.fillStyle = `rgba(${RED},${aL})`; ctx.beginPath(); ctx.arc(t[0], t[1], 3.2, 0, 6.3); ctx.fill(); });
      }
    }

    // 3. candidate molecule (conformer, shown apart)
    const aM = sm(2.25, 2.95, p);
    if (aM > 0.01) {
      const s = (base * 0.34 / mR) * (0.85 + 0.15 * e3);
      const P = X.map((q) => rot(q, cy, sy, cp, sp));
      const order = P.map((q, i) => i).sort((a, b) => P[a][2] - P[b][2]);
      ctx.strokeStyle = `rgba(${INK},${aM * 0.75})`;
      for (const [a, b, o] of cf.bonds) {
        const A = P[a], B = P[b], dx = B[0] - A[0], dy = B[1] - A[1], L = Math.hypot(dx, dy) || 1, nx = -dy / L * 2.2, ny = dx / L * 2.2;
        const offs = o >= 2 ? [-1, 1] : [0];
        ctx.lineWidth = o >= 2 ? 1.6 : 2.6;
        for (const k of offs) { ctx.beginPath(); ctx.moveTo(cx + A[0] * s + nx * k, cy0 + A[1] * s + ny * k); ctx.lineTo(cx + B[0] * s + nx * k, cy0 + B[1] * s + ny * k); ctx.stroke(); }
      }
      for (const i of order) { const q = P[i], d = (q[2] / mR + 1) / 2, z = cf.atoms[i]; ctx.fillStyle = `rgba(${CPK[z] || "120,110,92"},${aM * (0.55 + 0.45 * d)})`; ctx.beginPath(); ctx.arc(cx + q[0] * s, cy0 + q[1] * s, (z === 6 ? 4 : 5) + 3 * d, 0, 6.3); ctx.fill(); }
    }
  }

  function progress() {
    const r = section.getBoundingClientRect(), span = section.offsetHeight - stick.offsetHeight;
    p = Math.min(3, Math.max(0, (-r.top / span) * 3));
    const idx = Math.min(3, Math.round(p - 0.001 + 0.0));
    const active = p < 0.5 ? 0 : p < 1.5 ? 1 : p < 2.5 ? 2 : 3;
    steps.forEach((s, i) => s.classList.toggle("on", i === active));
    marks.forEach((m, i) => { m.classList.toggle("on", i === active); m.setAttribute("aria-current", i === active ? "step" : "false"); });
    bar.style.transform = `scaleY(${p / 3})`;
    void idx;
  }
  const tick = () => {
    raf = 0;
    if (!visible) return;
    smx += (mx - smx) * 0.06; smy += (my - smy) * 0.06;
    progress(); draw();
    raf = requestAnimationFrame(tick);
  };
  const start = () => { if (!raf && visible) raf = requestAnimationFrame(tick); };
  const io = new IntersectionObserver(([e]) => { visible = e.isIntersecting; if (visible) start(); }, { rootMargin: "100px" });
  io.observe(section);
  const onMove = (e) => { if (reduce) return; mx = e.clientX / innerWidth - 0.5; my = e.clientY / innerHeight - 0.5; };
  addEventListener("pointermove", onMove, { passive: true });
  marks.forEach((m, i) => m.addEventListener("click", () => {
    const span = section.offsetHeight - stick.offsetHeight;
    scrollTo({ top: scrollY + section.getBoundingClientRect().top + (i / 3) * span + 2, behavior: reduce ? "auto" : "smooth" });
  }));
  progress(); resize();
  return () => { io.disconnect(); ro.disconnect(); removeEventListener("pointermove", onMove); cancelAnimationFrame(raf); };
}
