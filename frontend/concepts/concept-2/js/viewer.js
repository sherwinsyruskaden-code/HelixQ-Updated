// Specimen-plate viewer: one WebGL context, instanced ball-and-stick, orthographic, light background.
// The shape is a computed conformer (MMFF94), NOT a binding pose.
import * as THREE from "three";
const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
const COL = { 6: 0x3a342b, 7: 0x2e5b84, 8: 0xd63a1f, 9: 0x4f7a45, 17: 0x4f7a45, 16: 0xb8981a, 35: 0x8a3d2a, 15: 0xc46a12 };
const RAD = { 6: 0.34, 7: 0.33, 8: 0.32, 9: 0.28, 17: 0.42, 16: 0.42, 35: 0.46, 15: 0.42 };

export function mountViewer(host, conf, onScale) {
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: "low-power" });
  renderer.setPixelRatio(Math.min(2, devicePixelRatio || 1));
  renderer.setClearColor(0x000000, 0);
  host.appendChild(renderer.domElement);
  const scene = new THREE.Scene();
  const cam = new THREE.OrthographicCamera(-1, 1, 1, -1, -100, 100);
  cam.position.set(0, 0, 30);
  scene.add(new THREE.HemisphereLight(0xfffaf0, 0xb9ad94, 1.5));
  const dl = new THREE.DirectionalLight(0xffffff, 2.2); dl.position.set(-6, 10, 14); scene.add(dl);
  const group = new THREE.Group(); scene.add(group);
  let atomMesh, bondMesh, extent = 5, w = 1, h = 1, visible = false, raf = 0, dragging = false, last, auto = !reduce, zoom = host.clientWidth < host.clientHeight * 1.1 ? 1 : 1.3, cur = 0;
  const q = new THREE.Quaternion().setFromEuler(new THREE.Euler(0.35, -0.5, 0));
  group.quaternion.copy(q);
  const m4 = new THREE.Matrix4(), v = new THREE.Vector3(), up = new THREE.Vector3(0, 1, 0), col = new THREE.Color();

  function build(ci) {
    cur = ci;
    if (atomMesh) { group.remove(atomMesh, bondMesh); atomMesh.geometry.dispose(); bondMesh.geometry.dispose(); atomMesh.material.dispose(); bondMesh.material.dispose(); }
    const X = conf.confs[ci], n = conf.atoms.length;
    const cen = [0, 1, 2].map((k) => X.reduce((a, p) => a + p[k], 0) / n);
    const P = X.map((p) => new THREE.Vector3(p[0] - cen[0], p[1] - cen[1], p[2] - cen[2]));
    extent = Math.max(...P.map((p) => p.length())) + 1.4;
    atomMesh = new THREE.InstancedMesh(new THREE.SphereGeometry(1, 22, 16), new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0 }), n);
    P.forEach((p, i) => {
      const r = RAD[conf.atoms[i]] || 0.4;
      m4.makeScale(r, r, r).setPosition(p); atomMesh.setMatrixAt(i, m4);
      atomMesh.setColorAt(i, col.setHex(COL[conf.atoms[i]] || 0x7a6f5c));
    });
    // bonds: order 2 drawn as two thin sticks, order 1 as one
    const sticks = [];
    conf.bonds.forEach(([a, b, o]) => {
      const dir = v.clone().subVectors(P[b], P[a]), len = dir.length(); dir.normalize();
      const side = new THREE.Vector3().crossVectors(dir, new THREE.Vector3(0.3, 0.2, 1)).normalize().multiplyScalar(0.13);
      const offs = o >= 2 ? [side, side.clone().negate()] : [new THREE.Vector3()];
      offs.forEach((off) => sticks.push([P[a].clone().add(off), dir.clone(), len, o >= 2 ? 0.075 : 0.11]));
    });
    bondMesh = new THREE.InstancedMesh(new THREE.CylinderGeometry(1, 1, 1, 10, 1), new THREE.MeshStandardMaterial({ color: 0x8f8573, roughness: 0.6 }), sticks.length);
    sticks.forEach(([o, d, len, r], i) => {
      const quat = new THREE.Quaternion().setFromUnitVectors(up, d);
      m4.compose(o.clone().addScaledVector(d, len / 2), quat, new THREE.Vector3(r, len, r)); bondMesh.setMatrixAt(i, m4);
    });
    group.add(atomMesh, bondMesh);
    fit(); draw();
  }
  function fit() {
    const r = host.getBoundingClientRect(); w = Math.max(1, r.width); h = Math.max(1, r.height);
    renderer.setSize(w, h, false);
    const half = (extent / zoom) * 1.12, asp = w / h;
    cam.left = -half * Math.max(1, asp); cam.right = half * Math.max(1, asp);
    cam.top = half * Math.max(1, 1 / asp); cam.bottom = -half * Math.max(1, 1 / asp);
    cam.updateProjectionMatrix();
    if (onScale) onScale(h / (cam.top - cam.bottom)); // pixels per angstrom
  }
  function draw() { renderer.render(scene, cam); }
  let t0 = performance.now();
  function loop(now) {
    raf = 0; if (!visible || document.hidden) return;
    const dt = Math.min(50, now - t0); t0 = now;
    if (auto && !dragging) { group.rotateOnWorldAxis(up, dt * 0.00035); }
    draw();
    if (auto || dragging) raf = requestAnimationFrame(loop);
  }
  const kick = () => { if (!raf && visible) { t0 = performance.now(); raf = requestAnimationFrame(loop); } };
  const ro = new ResizeObserver(() => { fit(); draw(); }); ro.observe(host);
  const io = new IntersectionObserver((e) => { visible = e[0].isIntersecting; if (visible) kick(); }); io.observe(host);
  const vis = () => !document.hidden && kick(); document.addEventListener("visibilitychange", vis);
  const cv = renderer.domElement;
  cv.addEventListener("pointerdown", (e) => { dragging = true; last = [e.clientX, e.clientY]; cv.setPointerCapture(e.pointerId); cv.style.cursor = "grabbing"; kick(); });
  cv.addEventListener("pointermove", (e) => {
    if (!dragging) return;
    const dx = e.clientX - last[0], dy = e.clientY - last[1]; last = [e.clientX, e.clientY];
    group.rotateOnWorldAxis(up, dx * 0.011); group.rotateOnWorldAxis(new THREE.Vector3(1, 0, 0), dy * 0.011); draw();
  });
  const end = () => { dragging = false; cv.style.cursor = ""; };
  cv.addEventListener("pointerup", end); cv.addEventListener("pointercancel", end);
  cv.tabIndex = 0; cv.setAttribute("aria-label", "Interactive 3D conformer. Drag or use arrow keys to rotate.");
  cv.addEventListener("keydown", (e) => {
    const s = 0.15;
    if (e.key === "ArrowLeft") group.rotateOnWorldAxis(up, -s); else if (e.key === "ArrowRight") group.rotateOnWorldAxis(up, s);
    else if (e.key === "ArrowUp") group.rotateOnWorldAxis(new THREE.Vector3(1, 0, 0), -s); else if (e.key === "ArrowDown") group.rotateOnWorldAxis(new THREE.Vector3(1, 0, 0), s);
    else if (e.key === "+" || e.key === "=") { zoom = Math.min(3, zoom * 1.2); fit(); } else if (e.key === "-") { zoom = Math.max(0.6, zoom / 1.2); fit(); } else return;
    e.preventDefault(); draw();
  });
  build(0);
  return {
    setConf: build,
    zoomBy(f) { zoom = Math.min(3, Math.max(0.6, zoom * f)); fit(); draw(); },
    toggleAuto() { auto = !auto; kick(); return auto; },
    get auto() { return auto; },
    destroy() {
      ro.disconnect(); io.disconnect(); cancelAnimationFrame(raf); document.removeEventListener("visibilitychange", vis);
      atomMesh.geometry.dispose(); bondMesh.geometry.dispose(); atomMesh.material.dispose(); bondMesh.material.dispose();
      renderer.dispose(); renderer.forceContextLoss(); cv.remove();
    },
  };
}
