// One WebGL context: instanced ball-and-stick molecules + CA-trace protein. Own orbit controls.
import * as THREE from 'three';
import { reduced, tween, ease, clamp } from './util.js';

const COL = { 1: 0xe8e8ee, 6: 0x9aa4bd, 7: 0x5b82ff, 8: 0xff6a6a, 9: 0x7be0c4, 15: 0xf09a50, 16: 0xf2cf55, 17: 0x6fd68a, 35: 0xb5663f, 53: 0x9a5fd0 };
const RAD = { 1: .25, 6: .42, 7: .4, 8: .38, 9: .34, 15: .5, 16: .52, 17: .52, 35: .58, 53: .65 };
const colOf = (z) => new THREE.Color(COL[z] ?? 0xcccccc);

export function createViewer(host) {
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'high-performance' });
  renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2));
  host.append(renderer.domElement);
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(36, 1, 0.1, 400); camera.position.set(0, 0, 14);
  scene.add(new THREE.HemisphereLight(0xdfe4ff, 0x30334a, 1.15));
  const key = new THREE.DirectionalLight(0xffffff, 2.1); key.position.set(4, 6, 8); scene.add(key);
  const rim = new THREE.DirectionalLight(0x7b6bff, 1.6); rim.position.set(-6, -3, -5); scene.add(rim);
  const pivot = new THREE.Group(); scene.add(pivot);
  let wakeUntil = 0;
  function wake() { wakeUntil = performance.now() + 900; kick(); }
  let cur = null, camZ = 14, targetZ = 14, auto = !reduced(), visible = true, raf = 0, disposed = false, dirty = true, userTouched = false;
  const tw = new Set(); let swapUntil = 0;

  function size() { const r = host.getBoundingClientRect(); const w = Math.max(r.width, 10), hh = Math.max(r.height, 10); renderer.setSize(w, hh, false); camera.aspect = w / hh; camera.updateProjectionMatrix(); dirty = true; }
  const ro = new ResizeObserver(size); ro.observe(host); size();

  const sphereG = new THREE.SphereGeometry(1, 28, 20), cylG = new THREE.CylinderGeometry(1, 1, 1, 12, 1, true);
  function disposeGroup(g) { g.traverse((o) => { if (o.material) o.material.dispose?.(); if (o.geometry && o.geometry !== sphereG && o.geometry !== cylG) o.geometry.dispose(); if (o.dispose) o.dispose(); }); }

  function atomsMesh(Z, xyz, scale, opts = {}) {
    const m = new THREE.InstancedMesh(sphereG, new THREE.MeshStandardMaterial({ roughness: .38, metalness: .05, transparent: opts.alpha != null, opacity: opts.alpha ?? 1 }), Z.length);
    const mt = new THREE.Matrix4(), q = new THREE.Quaternion();
    Z.forEach((z, i) => { const r = (RAD[z] ?? .45) * scale; mt.compose(new THREE.Vector3(...xyz[i]), q, new THREE.Vector3(r, r, r)); m.setMatrixAt(i, mt); m.setColorAt(i, opts.tint ? new THREE.Color(opts.tint) : colOf(z)); });
    m.instanceColor.needsUpdate = true; return m;
  }
  function bondsMesh(bonds, xyz, Z, rad, opts = {}) {
    const items = [];
    for (const [i, j, o] of bonds) {
      const a = new THREE.Vector3(...xyz[i]), b = new THREE.Vector3(...xyz[j]); const d = b.clone().sub(a); const len = d.length(); if (!len) continue;
      const dir = d.clone().normalize(); const n = o >= 2 ? (o >= 3 ? 3 : 2) : 1;
      let side = new THREE.Vector3(0, 0, 1).cross(dir); if (side.lengthSq() < 1e-4) side = new THREE.Vector3(0, 1, 0).cross(dir); side.normalize();
      for (let k = 0; k < n; k++) { const off = (k - (n - 1) / 2) * rad * 2.6; items.push({ a, b, dir, len, off: side.clone().multiplyScalar(off), n }); }
    }
    const m = new THREE.InstancedMesh(cylG, new THREE.MeshStandardMaterial({ color: opts.color ?? 0xb8bdd0, roughness: .5, metalness: .1, transparent: opts.alpha != null, opacity: opts.alpha ?? 1 }), Math.max(items.length, 1));
    const mt = new THREE.Matrix4(), up = new THREE.Vector3(0, 1, 0);
    items.forEach((it, i) => { const mid = it.a.clone().add(it.b).multiplyScalar(.5).add(it.off); const q = new THREE.Quaternion().setFromUnitVectors(up, it.dir); const r = rad / (it.n > 1 ? 1.5 : 1); mt.compose(mid, q, new THREE.Vector3(r, it.len, r)); m.setMatrixAt(i, mt); });
    m.count = items.length; return m;
  }
  function center(xyz) { const c = new THREE.Vector3(); xyz.forEach((p) => c.add(new THREE.Vector3(...p))); return c.multiplyScalar(1 / xyz.length); }
  const shift = (xyz, c) => xyz.map((p) => [p[0] - c.x, p[1] - c.y, p[2] - c.z]);
  const extent = (xyz) => Math.max(...xyz.map((p) => Math.hypot(...p)));

  function swapIn(group, dist) {
    const old = cur; cur = group; pivot.add(group);
    const base = group.userData.base ?? 1;
    group.scale.setScalar(reduced() ? 1 : .55); group.visible = true;
    const z0 = camZ; const z1 = dist; targetZ = z1; swapUntil = performance.now() + 760; wake();
    if (old) { const s0 = old.scale.x; tw.add(tween(260, (k) => { old.scale.setScalar(s0 * (1 - k)); dirty = true; if (k === 1) { pivot.remove(old); disposeGroup(old); } }, ease.out)); }
    tw.add(tween(700, (k) => { group.scale.setScalar(.55 + .45 * k); camZ = z0 + (z1 - z0) * k + Math.sin(k * Math.PI) * (z1 * .18); dirty = true; if (k === 1) camZ = z1; }, ease.inOut));
    dirty = true; kick();
  }

  function showMolecule(conformer, idx = 0) {
    const xyz0 = conformer.confs[idx] || conformer.confs[0]; const c = center(xyz0); const xyz = shift(xyz0, c);
    const g = new THREE.Group(); g.userData.kind = 'mol';
    g.add(atomsMesh(conformer.atoms, xyz, .62), bondsMesh(conformer.bonds, xyz, conformer.atoms, .12));
    swapIn(g, clamp(extent(xyz) * 3.1 + 3, 7, 40));
  }
  function showProtein(s) {
    const c = center(s.ca); const ca = shift(s.ca, c); const g = new THREE.Group(); g.userData.kind = 'prot';
    const pos = new Float32Array(ca.length * 3), colr = new Float32Array(ca.length * 3); const c1 = new THREE.Color(0x8b5cff), c2 = new THREE.Color(0x2f9bff), t = new THREE.Color();
    ca.forEach((p, i) => { pos.set(p, i * 3); t.copy(c1).lerp(c2, i / ca.length); colr.set([t.r, t.g, t.b], i * 3); });
    const geo = new THREE.BufferGeometry(); geo.setAttribute('position', new THREE.BufferAttribute(pos, 3)); geo.setAttribute('color', new THREE.BufferAttribute(colr, 3));
    g.add(new THREE.Line(geo, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: .9 })));
    const pts = new THREE.Points(geo, new THREE.PointsMaterial({ size: .5, vertexColors: true, sizeAttenuation: true, transparent: true, opacity: .75 })); g.add(pts);
    const pk = shift(s.pocket.xyz, c); g.add(atomsMesh(s.pocket.atoms, pk, .32, { alpha: .55 }), bondsMesh(s.pocket.bonds, pk, s.pocket.atoms, .07, { alpha: .5, color: 0x7d84a0 }));
    const lg = shift(s.ligand.xyz, c); g.add(atomsMesh(s.ligand.atoms, lg, .5), bondsMesh(s.ligand.bonds, lg, s.ligand.atoms, .16, { color: 0xffffff }));
    swapIn(g, clamp(extent(ca) * 3.5, 40, 160));
  }

  // orbit controls
  const el = renderer.domElement; let drag = null;
  el.addEventListener('pointerdown', (e) => { el.setPointerCapture(e.pointerId); drag = { x: e.clientX, y: e.clientY }; userTouched = true; });
  el.addEventListener('pointermove', (e) => {
    if (!drag) return; const dx = e.clientX - drag.x, dy = e.clientY - drag.y; drag = { x: e.clientX, y: e.clientY };
    pivot.rotation.y += dx * .008; pivot.rotation.x = clamp(pivot.rotation.x + dy * .008, -1.4, 1.4); dirty = true;
  });
  const end = () => { drag = null; }; el.addEventListener('pointerup', end); el.addEventListener('pointercancel', end);
  el.addEventListener('wheel', (e) => { e.preventDefault(); targetZ = clamp(targetZ * (1 + Math.sign(e.deltaY) * .08), 3, 160); kick(); }, { passive: false });
  el.addEventListener('dblclick', () => { pivot.rotation.set(0, 0, 0); dirty = true; });
  el.tabIndex = 0; el.setAttribute('aria-label', 'Interactive 3D viewer. Drag to rotate, scroll to zoom, double-click to reset.');
  el.addEventListener('keydown', (e) => {
    const d = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[e.key]; if (d) { pivot.rotation.y += d[0] * .15; pivot.rotation.x += d[1] * .15; dirty = true; e.preventDefault(); }
    if (e.key === '+' || e.key === '=') { targetZ *= .9; kick(); } if (e.key === '-') { targetZ *= 1.1; kick(); }
  });

  const io = new IntersectionObserver((es) => { visible = es[0].isIntersecting; if (visible) kick(); }, { threshold: 0.01 }); io.observe(host);
  const vis = () => { if (!document.hidden) kick(); }; document.addEventListener('visibilitychange', vis);
  function kick() { if (!raf && !disposed) raf = requestAnimationFrame(loop); }
  function loop() {
    raf = 0; if (disposed || !visible || document.hidden) return;
    if (performance.now() > swapUntil && Math.abs(camZ - targetZ) > .01) { camZ += (targetZ - camZ) * .14; dirty = true; }
    if (auto && !userTouched && !drag) { pivot.rotation.y += .0035; dirty = true; }
    camera.position.z = camZ;
    if (dirty) { renderer.render(scene, camera); dirty = false; }
    // keep ticking only while something animates
    if ((auto && !userTouched) || drag || Math.abs(camZ - targetZ) > .01 || performance.now() < Math.max(wakeUntil, swapUntil)) raf = requestAnimationFrame(loop);
  }

  el.addEventListener('pointerdown', wake); el.addEventListener('pointermove', wake); el.addEventListener('wheel', wake, { passive: true });
  kick();

  return {
    showMolecule: (...a) => { wake(); showMolecule(...a); }, showProtein: (...a) => { wake(); showProtein(...a); },
    setAuto(b) { auto = b && !reduced(); userTouched = false; wake(); }, reset() { pivot.rotation.set(0, 0, 0); userTouched = false; dirty = true; wake(); },
    get auto() { return auto; },
    destroy() {
      disposed = true; cancelAnimationFrame(raf); ro.disconnect(); io.disconnect(); document.removeEventListener('visibilitychange', vis);
      tw.forEach((t) => t.cancel()); disposeGroup(pivot); sphereG.dispose(); cylG.dispose(); renderer.dispose(); renderer.forceContextLoss?.(); el.remove();
    },
  };
}
