import * as THREE from 'three';
export { THREE };
export const gl = { renderer: null, canvas: null, ok: false, w: 0, h: 0, dpr: 1, module: null, visible: true, raf: 0 };

export function initGL(canvas) {
  gl.canvas = canvas;
  try {
    const r = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, powerPreference: 'high-performance' });
    r.setClearColor(0x000000, 0);
    gl.renderer = r; gl.ok = true;
    resize();
  } catch (e) { gl.ok = false; document.body.classList.add('no-webgl'); }
  addEventListener('resize', resize);
  document.addEventListener('visibilitychange', wake);
}
export function resize() {
  if (!gl.ok) return;
  gl.dpr = Math.min(devicePixelRatio || 1, 2);
  gl.w = innerWidth; gl.h = innerHeight;
  gl.renderer.setPixelRatio(gl.dpr);
  gl.renderer.setSize(gl.w, gl.h, false);
  gl.canvas.style.width = gl.w + 'px'; gl.canvas.style.height = gl.h + 'px';
  gl.module?.resize?.(gl.w, gl.h);
  wake();
}
/* a module = { frame(t, dt) -> bool (true = keep animating), resize?, dispose() } */
export function mount(mod) {
  unmount();
  if (!gl.ok) return null;
  gl.module = mod; mod.resize?.(gl.w, gl.h);
  gl.canvas.style.visibility = 'visible';
  wake();
  return mod;
}
export function unmount() {
  if (gl.module) { gl.module.dispose?.(); gl.module = null; }
  cancelAnimationFrame(gl.raf); gl.raf = 0;
  if (gl.ok) { gl.renderer.setScissorTest(false); gl.renderer.setViewport(0, 0, gl.w, gl.h); gl.renderer.clear(); }
}
export function setVisible(v) { gl.visible = v; if (v) wake(); }
let last = 0;
export function wake() {
  if (!gl.ok || !gl.module || gl.raf || document.hidden || !gl.visible) return;
  last = performance.now();
  gl.raf = requestAnimationFrame(loop);
}
function loop(now) {
  gl.raf = 0;
  const m = gl.module;
  if (!m || document.hidden || !gl.visible) return;
  const dt = Math.min(0.05, (now - last) / 1000); last = now;
  const keep = m.frame(now / 1000, dt);
  if (keep !== false) gl.raf = requestAnimationFrame(loop);
}
export function disposeObject(o) {
  o.traverse((n) => {
    if (n.geometry) n.geometry.dispose();
    if (n.material) (Array.isArray(n.material) ? n.material : [n.material]).forEach((m) => m.dispose());
  });
}
