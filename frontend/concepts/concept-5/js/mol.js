import { THREE, disposeObject } from './gl.js';
import { ELEM_COL, ELEM_R } from './util.js';

const UP = new THREE.Vector3(0, 1, 0);
const _m = new THREE.Matrix4(), _q = new THREE.Quaternion(), _p = new THREE.Vector3(), _s = new THREE.Vector3(), _d = new THREE.Vector3(), _c = new THREE.Color();

export function lights(scene) {
  scene.add(new THREE.AmbientLight(0xffffff, 0.75));
  const k = new THREE.DirectionalLight(0xfff6dd, 2.4); k.position.set(3, 4, 5); scene.add(k);
  const rim = new THREE.PointLight(0xff3b1f, 28, 30); rim.position.set(-5, -2, -3); scene.add(rim);
  const rim2 = new THREE.PointLight(0xd7ff3a, 14, 30); rim2.position.set(4, 3, -4); scene.add(rim2);
}

/* mol: {atoms:[Z], bonds:[[i,j,order]]}; coords: [[x,y,z]] ; frame: {c:[x,y,z], s:scale} */
export function frameOf(coords, radius = 2.2) {
  const c = [0, 0, 0];
  coords.forEach((p) => { c[0] += p[0]; c[1] += p[1]; c[2] += p[2]; });
  c.forEach((_, i) => (c[i] /= coords.length));
  let m = 0.001;
  coords.forEach((p) => { m = Math.max(m, Math.hypot(p[0] - c[0], p[1] - c[1], p[2] - c[2])); });
  return { c, s: radius / m };
}

export function buildMolecule(mol, coords, frame, opts = {}) {
  const n = mol.atoms.length;
  const rs = opts.atomScale ?? 1;
  const group = new THREE.Group();
  const sg = new THREE.SphereGeometry(1, 20, 14);
  const am = new THREE.InstancedMesh(sg, new THREE.MeshLambertMaterial({ color: 0xffffff }), n);
  for (let i = 0; i < n; i++) am.setColorAt(i, _c.setHex(opts.mono ?? ELEM_COL[mol.atoms[i]] ?? 0xff00ff));
  const cg = new THREE.CylinderGeometry(1, 1, 1, 8, 1, true);
  const bm = new THREE.InstancedMesh(cg, new THREE.MeshLambertMaterial({ color: opts.bondColor ?? 0xb8b3a1 }), mol.bonds.length * 2);
  const api = { group, atoms: am, bonds: bm, mol, frame, n };
  api.setCoords = (xyz) => {
    const { c, s } = frame;
    const P = xyz.map((p) => new THREE.Vector3((p[0] - c[0]) * s, (p[1] - c[1]) * s, (p[2] - c[2]) * s));
    api.P = P;
    for (let i = 0; i < n; i++) {
      const r = (ELEM_R[mol.atoms[i]] ?? 0.4) * rs * (opts.small ? 0.55 : 0.62);
      _m.compose(P[i], _q.identity(), _s.set(r, r, r)); am.setMatrixAt(i, _m);
    }
    let k = 0;
    const br = (opts.small ? 0.075 : 0.1) * rs;
    mol.bonds.forEach(([a, b, o]) => {
      _d.subVectors(P[b], P[a]); const len = _d.length(); _d.normalize();
      _q.setFromUnitVectors(UP, _d);
      const off = new THREE.Vector3().crossVectors(_d, Math.abs(_d.y) > 0.9 ? new THREE.Vector3(1, 0, 0) : UP).normalize();
      const two = o === 2;
      for (let j = 0; j < (two ? 2 : 1); j++) {
        _p.addVectors(P[a], P[b]).multiplyScalar(0.5);
        if (two) _p.addScaledVector(off, (j ? 1 : -1) * 0.09 * rs);
        const w = two ? br * 0.62 : br;
        _m.compose(_p, _q, _s.set(w, len, w)); bm.setMatrixAt(k++, _m);
      }
    });
    bm.count = k;
    am.instanceMatrix.needsUpdate = true; bm.instanceMatrix.needsUpdate = true;
    am.computeBoundingSphere?.(); bm.computeBoundingSphere?.();
  };
  api.setCoords(coords);
  group.add(am, bm);
  api.dispose = () => disposeObject(group);
  return api;
}

export function blend(a, b, t) { return a.map((p, i) => [p[0] + (b[i][0] - p[0]) * t, p[1] + (b[i][1] - p[1]) * t, p[2] + (b[i][2] - p[2]) * t]); }
/* t in [0,1] across all conformers */
export function conformerAt(confs, t) {
  if (confs.length === 1) return confs[0];
  const x = Math.min(0.999999, Math.max(0, t)) * (confs.length - 1);
  const i = Math.floor(x);
  return blend(confs[i], confs[i + 1], x - i);
}

export function makeOrbit(el, group, { onMove, onDrag } = {}) {
  const st = { yaw: 0.6, pitch: 0.25, vy: 0, vp: 0, drag: false, auto: true, x: 0, y: 0, moved: 0 };
  const apply = () => { group.rotation.set(st.pitch, st.yaw, 0, 'YXZ'); };
  apply();
  el.addEventListener('pointerdown', (e) => {
    if (e.button !== 0) return;
    st.drag = true; st.x = e.clientX; st.y = e.clientY; st.moved = 0; st.auto = false; el.setPointerCapture(e.pointerId);
    el.classList.add('grabbing');
  });
  el.addEventListener('pointermove', (e) => {
    if (st.drag) {
      const dx = e.clientX - st.x, dy = e.clientY - st.y; st.x = e.clientX; st.y = e.clientY; st.moved += Math.abs(dx) + Math.abs(dy);
      st.vy = dx * 0.008; st.vp = dy * 0.008; st.yaw += st.vy; st.pitch = Math.max(-1.4, Math.min(1.4, st.pitch + st.vp));
      apply(); onDrag?.();
    }
    onMove?.(e);
  });
  const up = () => { st.drag = false; el.classList.remove('grabbing'); };
  el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up);
  st.step = (dt) => {
    let live = false;
    if (!st.drag) {
      if (Math.abs(st.vy) > 1e-4 || Math.abs(st.vp) > 1e-4) {
        st.yaw += st.vy; st.pitch = Math.max(-1.4, Math.min(1.4, st.pitch + st.vp)); st.vy *= 0.94; st.vp *= 0.94; live = true;
      } else if (st.auto) { st.yaw += dt * 0.35; live = true; }
      apply();
    } else live = true;
    return live;
  };
  st.nudge = (dy, dp) => { st.auto = false; st.vy += dy; st.vp += dp; };
  return st;
}
