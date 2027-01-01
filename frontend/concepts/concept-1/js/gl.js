// One persistent WebGL canvas behind the whole site. Modes: off | ambient | story | protein | mol.
// Real data only: the CA trace, pocket and ligand come from data.targets[0].structure; molecules from candidate.conformer.
import * as THREE from 'three';
import { D, reduced, isMobile } from './util.js';

const canvas = document.getElementById('gl');
const FOV = 42;
const V3 = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
const smooth = (a, b, x) => { const t = Math.min(1, Math.max(0, (x - a) / (b - a))); return t * t * (3 - 2 * t); };
const trap = (a, b, c, d, x) => smooth(a, b, x) * (1 - smooth(c, d, x));

let renderer, scene, camera;
let dpr = 1, W = 1, H = 1;
const U = { uFocus: { value: 80 }, uPx: { value: 1000 }, uBlur: { value: 1.0 }, uTime: { value: 0 }, uFog: { value: 0.0022 } };

/* ------------------------------------------------------------------ elements */
const SYM = { 1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 15: 'P', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I' };
const COL = { 6: '#9fe9df', 7: '#6f9bff', 8: '#ff7b6b', 9: '#b4f08a', 15: '#ffa64d', 16: '#ffd45e', 17: '#74e08a', 35: '#c47a52', 1: '#e8f0f5' };
const COL_AMBER_C = '#ffb454';
const VDW = { 1: 1.1, 6: 1.7, 7: 1.55, 8: 1.52, 9: 1.47, 15: 1.8, 16: 1.8, 17: 1.75, 35: 1.85 };
const BALL = { 1: 0.6, 6: 1, 7: 0.97, 8: 0.93, 9: 0.85, 15: 1.2, 16: 1.2, 17: 1.2, 35: 1.3 };
export const symbol = (z) => SYM[z] || '?';

const sphereGeo = new THREE.SphereGeometry(1, 20, 14);
const cylGeo = new THREE.CylinderGeometry(1, 1, 1, 10, 1, true);
sphereGeo.userData.shared = cylGeo.userData.shared = true;

const tmpM = new THREE.Matrix4(), tmpQ = new THREE.Quaternion(), tmpS = new THREE.Vector3(), tmpP = new THREE.Vector3();
const UP = V3(0, 1, 0);

/** Build a ball-and-stick / space-fill / wire molecule as two instanced meshes. */
export function buildMol(mol, { style = 'ballstick', amberCarbon = false, offset = null, centre = true } = {}) {
  const n = mol.atoms.length;
  const P = mol.xyz.map((p) => V3(p[0], p[1], p[2]));
  if (offset) P.forEach((p) => p.sub(offset));
  else if (centre) {
    const c = V3();
    P.forEach((p) => c.add(p));
    c.multiplyScalar(1 / n);
    P.forEach((p) => p.sub(c));
  }
  let radius = 0;
  P.forEach((p) => (radius = Math.max(radius, p.length())));
  const colors = mol.atoms.map((z) => new THREE.Color(z === 6 && amberCarbon ? COL_AMBER_C : COL[z] || '#cfd8dc'));
  const group = new THREE.Group();
  const mat = new THREE.MeshStandardMaterial({ roughness: 0.34, metalness: 0.12 });
  const bondMat = new THREE.MeshStandardMaterial({ roughness: 0.4, metalness: 0.1 });
  const bondR = style === 'wire' ? 0.045 : style === 'sticks' ? 0.15 : 0.11;
  const showBonds = style !== 'spacefill';
  const atomR = (z) =>
    style === 'spacefill' ? VDW[z] || 1.7 : style === 'wire' ? 0.07 : style === 'sticks' ? 0.15 : 0.3 * (BALL[z] || 1);

  const atomMesh = new THREE.InstancedMesh(sphereGeo, mat, n);
  const base = [];
  for (let i = 0; i < n; i++) {
    tmpS.setScalar(atomR(mol.atoms[i]));
    tmpM.compose(P[i], tmpQ.identity(), tmpS);
    atomMesh.setMatrixAt(i, tmpM);
    atomMesh.setColorAt(i, colors[i]);
    base.push(colors[i].clone());
  }
  atomMesh.instanceMatrix.needsUpdate = true;
  atomMesh.instanceColor.needsUpdate = true;
  group.add(atomMesh);

  let bondMesh = null;
  if (showBonds) {
    const items = [];
    const perp = V3(), dir = V3();
    for (const [i, j, order] of mol.bonds) {
      dir.subVectors(P[j], P[i]);
      const len = dir.length();
      dir.normalize();
      perp.crossVectors(dir, V3(0.3, 0.2, 0.93)).normalize();
      const offs = order >= 2 ? [-0.5, 0.5] : [0];
      for (const o of offs) {
        const sh = perp.clone().multiplyScalar(o * (order >= 2 ? bondR * 2.1 : 0));
        const r = order >= 2 ? bondR * 0.62 : bondR;
        items.push([P[i].clone().multiplyScalar(0.75).addScaledVector(P[j], 0.25).add(sh), dir.clone(), len / 2, r, colors[i]]);
        items.push([P[i].clone().multiplyScalar(0.25).addScaledVector(P[j], 0.75).add(sh), dir.clone(), len / 2, r, colors[j]]);
      }
    }
    bondMesh = new THREE.InstancedMesh(cylGeo, bondMat, items.length);
    items.forEach(([pos, d, l, r, c], k) => {
      tmpQ.setFromUnitVectors(UP, d);
      tmpS.set(r, l, r);
      tmpM.compose(pos, tmpQ, tmpS);
      bondMesh.setMatrixAt(k, tmpM);
      bondMesh.setColorAt(k, c);
    });
    bondMesh.instanceMatrix.needsUpdate = true;
    bondMesh.instanceColor.needsUpdate = true;
    group.add(bondMesh);
  }
  const outer = style === 'spacefill' ? 1.9 : 0.5;
  return {
    group, atomMesh, bondMesh, radius: (radius + outer) * (style === 'spacefill' ? 1.3 : 1), P, base, atoms: mol.atoms,
    hover(i) {
      for (let k = 0; k < n; k++) atomMesh.setColorAt(k, k === i ? new THREE.Color('#ffffff') : base[k]);
      atomMesh.instanceColor.needsUpdate = true;
    },
    dispose() {
      mat.dispose();
      bondMat.dispose();
      group.removeFromParent();
    },
  };
}

/* ------------------------------------------------------------------ point sprites */
const pointVert = `
attribute vec3 aColor; attribute float aSize; attribute float aPhase; attribute float aT;
uniform float uFocus,uPx,uBlur,uTime,uFog,uOpacity,uPulse;
varying vec3 vC; varying float vA;
void main(){
  vec4 mv = modelViewMatrix*vec4(position,1.0);
  float d = max(1.0,-mv.z);
  float coc = clamp(abs(d-uFocus)/max(uFocus,12.0),0.0,1.6);
  float tw = 0.82+0.18*sin(uTime*1.4+aPhase*6.2831);
  float pulse = 1.0;
  if(aT>=0.0){ float x=(aT-fract(uTime*0.06))*16.0; pulse += uPulse*1.8*exp(-x*x); }
  float s = aSize*uPx/d*(1.0+coc*uBlur)*tw*(0.9+0.4*(pulse-1.0));
  gl_PointSize = clamp(s,1.0,96.0);
  vA = uOpacity*exp(-d*uFog)/(1.0+coc*coc*uBlur*1.8)*pulse;
  vC = aColor;
  gl_Position = projectionMatrix*mv;
}`;
const pointFrag = `
varying vec3 vC; varying float vA;
void main(){
  vec2 p = gl_PointCoord-0.5; float r = dot(p,p)*4.0; if(r>1.0) discard;
  float a = (exp(-r*3.4)*0.9+0.1*(1.0-r))*vA;
  gl_FragColor = vec4(vC*a,a);
}`;

function makePoints(pos, col, size, phase, t, opacity = 1) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
  g.setAttribute('aColor', new THREE.BufferAttribute(col, 3));
  g.setAttribute('aSize', new THREE.BufferAttribute(size, 1));
  g.setAttribute('aPhase', new THREE.BufferAttribute(phase, 1));
  g.setAttribute('aT', new THREE.BufferAttribute(t || new Float32Array(size.length).fill(-1), 1));
  const m = new THREE.ShaderMaterial({
    vertexShader: pointVert, fragmentShader: pointFrag, transparent: true, depthWrite: false, depthTest: false,
    blending: THREE.CustomBlending, blendEquation: THREE.AddEquation, blendSrc: THREE.OneFactor, blendDst: THREE.OneFactor,
    uniforms: { ...U, uOpacity: { value: opacity }, uPulse: { value: 0 } },
  });
  const p = new THREE.Points(g, m);
  p.frustumCulled = false;
  return p;
}

const rnd = (() => { let s = 1234567; return () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296); })();

/* ------------------------------------------------------------------ scene objects */
const world = { group: null, protein: null, ribbon: null, pocketPts: null, ligand: null, ligandHalo: null, virion: null, storyMol: null,
  M: V3(-150, -34, 70), V: V3(250, 34, -400), center: V3(), L: V3(), pathP: null, pathL: null, built: false };
let dust = null, molObj = null;
const molGroup = new THREE.Group();
let lights;

function buildDust() {
  const n = isMobile() ? 700 : 1500;
  const pos = new Float32Array(n * 3), col = new Float32Array(n * 3), size = new Float32Array(n), ph = new Float32Array(n);
  for (let i = 0; i < n; i++) {
    const r = 40 + Math.cbrt(rnd()) * 520, a = rnd() * 6.283, b = Math.acos(2 * rnd() - 1);
    pos.set([r * Math.sin(b) * Math.cos(a), r * Math.sin(b) * Math.sin(a) * 0.7, r * Math.cos(b)], i * 3);
    const k = rnd();
    col.set(k < 0.12 ? [1, 0.7, 0.33] : [0.22 + k * 0.2, 0.62 + k * 0.25, 0.95], i * 3);
    size[i] = 0.18 + rnd() * rnd() * 1.1;
    ph[i] = rnd();
  }
  const d = makePoints(pos, col, size, ph, null, 0.55);
  d.material.uniforms.uFog = { value: 0.0009 };
  return d;
}

function buildWorld() {
  if (world.built || !D.targets[0].structure) return;
  const s = D.targets[0].structure;
  const c = V3();
  s.ca.forEach((p) => c.add(V3(...p)));
  c.multiplyScalar(1 / s.ca.length);
  world.center.copy(c);
  const g = new THREE.Group();

  // Ribbon of particles along a spline through the measured C-alpha trace.
  const pts = s.ca.map((p) => V3(...p).sub(c));
  const curve = new THREE.CatmullRomCurve3(pts, false, 'centripetal');
  const N = isMobile() ? 700 : 1500, K = 3;
  const frames = curve.computeFrenetFrames(N, false);
  const pos = new Float32Array(N * K * 3), col = new Float32Array(N * K * 3), size = new Float32Array(N * K), ph = new Float32Array(N * K), tt = new Float32Array(N * K);
  const stops = [new THREE.Color('#19e6d3'), new THREE.Color('#8ff3ff'), new THREE.Color('#4a86ff'), new THREE.Color('#19e6d3')];
  const tmpC = new THREE.Color();
  for (let i = 0, o = 0; i < N; i++) {
    const t = i / (N - 1), p = curve.getPointAt(t), nn = frames.normals[i], bb = frames.binormals[i];
    const f = t * (stops.length - 1), fi = Math.min(stops.length - 2, Math.floor(f));
    tmpC.copy(stops[fi]).lerp(stops[fi + 1], f - fi);
    for (let k = 0; k < K; k++, o++) {
      const u = (rnd() - 0.5) * 2.4, w = (rnd() - 0.5) * 0.7;
      pos.set([p.x + nn.x * u + bb.x * w, p.y + nn.y * u + bb.y * w, p.z + nn.z * u + bb.z * w], o * 3);
      col.set([tmpC.r, tmpC.g, tmpC.b], o * 3);
      size[o] = 0.35 + rnd() * rnd() * 1.0;
      ph[o] = rnd();
      tt[o] = t;
    }
  }
  world.ribbon = makePoints(pos, col, size, ph, tt, 1);
  world.ribbon.material.uniforms.uPulse.value = 1;
  g.add(world.ribbon);
  const tube = new THREE.Mesh(
    new THREE.TubeGeometry(curve, isMobile() ? 220 : 480, 0.3, 5, false),
    new THREE.MeshBasicMaterial({ color: '#1fd6c8', transparent: true, opacity: 0.22, blending: THREE.AdditiveBlending, depthWrite: false })
  );
  world.tube = tube;
  g.add(tube);

  // Pocket cloud: the residue atoms within reach of the crystallised ligand, as they are in the PDB entry.
  const pa = s.pocket.xyz;
  const ppos = new Float32Array(pa.length * 3), pcol = new Float32Array(pa.length * 3), psz = new Float32Array(pa.length), pph = new Float32Array(pa.length);
  pa.forEach((p, i) => {
    ppos.set([p[0] - c.x, p[1] - c.y, p[2] - c.z], i * 3);
    pcol.set([0.7, 0.95, 1], i * 3);
    psz[i] = 0.5 + rnd() * 0.3;
    pph[i] = rnd();
  });
  world.pocketPts = makePoints(ppos, pcol, psz, pph, null, 0);
  g.add(world.pocketPts);

  // Crystallised ligand, in its own experimental position (amber carbons).
  world.ligand = buildMol(s.ligand, { amberCarbon: true, offset: c });
  g.add(world.ligand.group);
  const lc = V3();
  world.ligand.P.forEach((p) => lc.add(p));
  lc.multiplyScalar(1 / world.ligand.P.length);
  world.L.copy(lc);
  world.ligandHalo = makePoints(new Float32Array([lc.x, lc.y, lc.z]), new Float32Array([1, 0.62, 0.22]), new Float32Array([9]), new Float32Array([0]), null, 0.5);
  g.add(world.ligandHalo);
  world.protein = g;

  // Schematic virion (decorative, not to scale).
  const nb = isMobile() ? 900 : 2000, ns = 64, R = 110;
  const vn = nb + ns * 14 + 500;
  const vp = new Float32Array(vn * 3), vc = new Float32Array(vn * 3), vs = new Float32Array(vn), vph = new Float32Array(vn);
  let o = 0;
  const fib = (i, n) => { const y = 1 - (2 * (i + 0.5)) / n, r = Math.sqrt(1 - y * y), a = i * 2.39996; return V3(Math.cos(a) * r, y, Math.sin(a) * r); };
  for (let i = 0; i < nb; i++, o++) {
    const d = fib(i, nb).multiplyScalar(R * (0.985 + rnd() * 0.03));
    vp.set([d.x, d.y, d.z], o * 3); vc.set([0.2, 0.7, 0.95], o * 3); vs[o] = 1.0 + rnd() * 1.1; vph[o] = rnd();
  }
  for (let i = 0; i < ns; i++) {
    const d = fib(i * 3 + 1, ns * 3);
    for (let k = 0; k < 14; k++, o++) {
      const rr = R + k * 1.7, head = k > 9, sp = head ? 5.5 : 0.4;
      vp.set([d.x * rr + (rnd() - 0.5) * sp, d.y * rr + (rnd() - 0.5) * sp, d.z * rr + (rnd() - 0.5) * sp], o * 3);
      vc.set(head ? [0.3, 1, 0.9] : [0.25, 0.7, 0.95], o * 3); vs[o] = head ? 3.2 : 1.2; vph[o] = rnd();
    }
  }
  for (; o < vn; o++) {
    const d = fib(Math.floor(rnd() * 999), 999).multiplyScalar(R * 0.8 * Math.cbrt(rnd()));
    vp.set([d.x, d.y, d.z], o * 3); vc.set([1, 0.65, 0.3], o * 3); vs[o] = 0.5 + rnd() * 0.6; vph[o] = rnd();
  }
  world.virion = makePoints(vp, vc, vs, vph, null, 0);
  world.virion.position.copy(world.V);

  // The top-ranked candidate of the first target, shown apart from the protein.
  const cand = D.targets[0].candidates[0];
  world.storyMol = buildMol({ atoms: cand.conformer.atoms, xyz: cand.conformer.confs[0], bonds: cand.conformer.bonds }, {});
  world.storyMol.group.scale.setScalar(2.4);
  world.storyMol.group.position.copy(world.M);
  world.storyMol.group.visible = false;

  scene.add(g, world.virion, world.storyMol.group);

  // Camera path: hero, organism, protein, pocket, molecule.
  const out = world.L.clone().normalize();
  if (world.L.length() < 1) out.set(0, 0, 1);
  const pocketPos = world.L.clone().addScaledVector(out, 34).add(V3(0, 8, 0));
  const molPos = world.M.clone().add(V3(4, 8, 74));
  world.pathP = new THREE.CatmullRomCurve3([V3(12, 22, 96), V3(170, 56, 190), V3(-30, 18, 104), pocketPos, molPos], false, 'centripetal');
  world.pathL = new THREE.CatmullRomCurve3([V3(0, 0, 0), world.V.clone(), V3(0, 0, 0), world.L.clone(), world.M.clone()], false, 'centripetal');
  world.built = true;
}

function disposeObj(o) {
  o.traverse((n) => {
    if (n.geometry && !n.geometry.userData.shared) n.geometry.dispose();
    if (n.material) (Array.isArray(n.material) ? n.material : [n.material]).forEach((m) => m.dispose());
  });
}
function disposeWorld() {
  if (!world.built) return;
  [world.protein, world.virion, world.storyMol.group].forEach((o) => { scene.remove(o); disposeObj(o); });
  world.built = false;
}
function disposeMol() {
  if (molObj) { molGroup.remove(molObj.group); disposeObj(molObj.group); molObj.dispose(); molObj = null; }
}

/* ------------------------------------------------------------------ state */
const st = {
  mode: 'off', fit: 0.4, active: true, sp: 0, getProgress: () => 0, rectEl: null, zoomK: 1, pointer: { x: 0, y: 0, sx: 0, sy: 0 },
  rot: { x: 0.2, y: 0, vx: 0, vy: 0.0, drag: false, idle: 0 }, last: 0, raf: 0, accum: 0, stage: 'ballstick', molData: null, wantFrame: false,
  showPocket: true, showLigand: true, story: { t: 0 },
};

export function init() {
  if (renderer) return;
  try {
    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, powerPreference: 'high-performance' });
  } catch (e) {
    document.documentElement.classList.add('no-webgl');
    return;
  }
  renderer.setClearColor(0x000000, 0);
  scene = new THREE.Scene();
  camera = new THREE.PerspectiveCamera(FOV, 1, 0.5, 2500);
  lights = new THREE.Group();
  lights.add(new THREE.AmbientLight('#7fa8d8', 0.9));
  const key = new THREE.DirectionalLight('#b9fff5', 2.4); key.position.set(3, 4, 5);
  const rim = new THREE.DirectionalLight('#ffb454', 1.6); rim.position.set(-5, -2, -3);
  lights.add(key, rim);
  scene.add(lights, molGroup);
  dust = buildDust();
  scene.add(dust);
  resize();
  addEventListener('resize', resize);
  document.addEventListener('visibilitychange', kick);
  window.addEventListener('pointermove', (e) => {
    st.pointer.x = (e.clientX / innerWidth) * 2 - 1;
    st.pointer.y = (e.clientY / innerHeight) * 2 - 1;
    if (reduced()) kick();
  }, { passive: true });
  matchMedia('(prefers-reduced-motion: reduce)').addEventListener('change', kick);
}

function resize() {
  if (!renderer) return;
  W = innerWidth; H = innerHeight;
  dpr = Math.min(devicePixelRatio || 1, isMobile() ? 1.5 : 2);
  renderer.setPixelRatio(dpr);
  renderer.setSize(W, H, false);
  camera.aspect = W / H;
  camera.updateProjectionMatrix();
  U.uPx.value = (H * dpr) / (2 * Math.tan((FOV * Math.PI) / 360));
  kick();
}

function applyView(cx, cy) {
  if (Math.abs(cx - W / 2) < 1 && Math.abs(cy - H / 2) < 1) camera.clearViewOffset();
  else camera.setViewOffset(W, H, W / 2 - cx, H / 2 - cy, W, H);
}

const running = () => renderer && st.mode !== 'off' && st.active && !document.hidden;
export function kick() {
  if (!st.raf && running()) { st.last = performance.now(); st.raf = requestAnimationFrame(frame); }
}

/* ------------------------------------------------------------------ frame */
function frame(now) {
  st.raf = 0;
  if (!running()) return;
  const dt = Math.min(0.05, (now - st.last) / 1000);
  st.last = now;
  const rm = reduced();
  if (st.mode === 'ambient') { st.accum += dt; if (st.accum < 1 / 30) { st.raf = requestAnimationFrame(frame); return; } st.accum = 0; }
  U.uTime.value = rm ? 0 : now / 1000;
  let moving = false;

  // pointer parallax (smoothed)
  const pk = rm ? 1 : 1 - Math.exp(-dt * 3.5);
  const P = st.pointer;
  P.sx += ((rm ? 0 : P.x) - P.sx) * pk; P.sy += ((rm ? 0 : P.y) - P.sy) * pk;
  if (Math.abs(P.x - P.sx) > 0.002 && !rm) moving = true;

  let cx = W / 2, cy = H / 2;
  dust.visible = true;
  dust.rotation.y = rm ? 0 : now * 0.000012;

  if (st.mode === 'story' && world.built) {
    const tgt = st.getProgress();
    st.sp = rm ? tgt : st.sp + (tgt - st.sp) * (1 - Math.exp(-dt * 3.4));
    if (Math.abs(tgt - st.sp) > 0.0004) moving = true; else st.sp = tgt;
    const t = Math.min(0.9999, Math.max(0, st.sp));
    const pos = world.pathP.getPoint(t), look = world.pathL.getPoint(t);
    const dir = look.clone().sub(pos), dist = dir.length();
    dir.normalize();
    const right = dir.clone().cross(UP).normalize(), up = right.clone().cross(dir);
    const amp = 0.05 * dist;
    pos.addScaledVector(right, P.sx * amp).addScaledVector(up, -P.sy * amp * 0.7);
    camera.position.copy(pos);
    camera.lookAt(look);
    U.uFocus.value = dist;
    // chapter visibility
    world.virion.material.uniforms.uOpacity.value = trap(0.08, 0.2, 0.3, 0.42, t) * 2.4;
    world.virion.rotation.y = rm ? 0.4 : now * 0.00003;
    const ribbonO = 1 - 0.7 * smooth(0.08, 0.2, t) * (1 - smooth(0.3, 0.42, t)) - 0.55 * smooth(0.78, 0.92, t);
    world.ribbon.material.uniforms.uOpacity.value = ribbonO;
    world.tube.material.opacity = 0.22 * ribbonO;
    world.pocketPts.material.uniforms.uOpacity.value = smooth(0.45, 0.62, t) * (1 - smooth(0.8, 0.92, t)) * 0.95;
    world.ligandHalo.material.uniforms.uOpacity.value = 0.25 + 0.5 * smooth(0.5, 0.7, t) * (1 - smooth(0.82, 0.95, t));
    world.storyMol.group.visible = t > 0.6;
    world.storyMol.group.rotation.y = rm ? 0.5 : now * 0.00035;
    world.storyMol.group.rotation.x = 0.35;
    world.virion.visible = world.virion.material.uniforms.uOpacity.value > 0.01;
    if (!rm) moving = true;
    if (isMobile()) { cx = W / 2; cy = H * 0.33; } else { cx = W * 0.64; cy = H * 0.5; }
    scene.fog = null;
  } else if ((st.mode === 'protein') && world.built) {
    const z = st.zoomK;
    handleRotation(dt, world.protein, rm);
    world.protein.rotation.x = st.rot.x - 0.0;
    const rect = rectOf();
    cx = rect.cx; cy = rect.cy;
    const f = (Math.min(rect.w, rect.h) * 0.47) / (H / 2);
    const dist = (31 * z) / (Math.tan((FOV * Math.PI) / 360) * f);
    camera.position.set(P.sx * 3, -P.sy * 2, dist);
    camera.lookAt(0, 0, 0);
    U.uFocus.value = dist;
    world.virion.visible = false;
    world.storyMol.group.visible = false;
    world.ribbon.material.uniforms.uOpacity.value = 1;
    world.tube.material.opacity = 0.22;
    world.pocketPts.material.uniforms.uOpacity.value = st.showPocket ? 0.95 : 0;
    world.ligand.group.visible = st.showLigand;
    world.ligandHalo.material.uniforms.uOpacity.value = st.showLigand ? 0.6 : 0;
    if (!rm || st.rot.drag || Math.abs(st.rot.vy) > 1e-4) moving = true;
  } else if (st.mode === 'mol' && molObj) {
    handleRotation(dt, molGroup, rm);
    molGroup.rotation.x = st.rot.x;
    const rect = rectOf();
    cx = rect.cx; cy = rect.cy;
    const f = (Math.min(rect.w, rect.h) * st.fit) / (H / 2);
    const dist = (molObj.radius * st.zoomK) / (Math.tan((FOV * Math.PI) / 360) * f);
    camera.position.set(P.sx * dist * 0.03, -P.sy * dist * 0.02, dist);
    camera.lookAt(0, 0, 0);
    U.uFocus.value = dist;
    dust.visible = true;
    if (!rm || st.rot.drag || Math.abs(st.rot.vy) > 1e-4) moving = true;
  } else {
    camera.position.set(Math.sin(now * 0.00007) * 6, Math.cos(now * 0.00005) * 3, 120);
    camera.lookAt(0, 0, 0);
    U.uFocus.value = 120;
  }
  applyView(cx, cy);
  renderer.render(scene, camera);
  if (!rm || moving) st.raf = requestAnimationFrame(frame);
}

function rectOf() {
  const el = st.rectEl;
  if (!el) return { cx: W / 2, cy: H / 2, w: W, h: H };
  const r = el.getBoundingClientRect();
  return { cx: r.left + r.width / 2, cy: r.top + r.height / 2, w: r.width, h: r.height };
}

function handleRotation(dt, obj, rm) {
  const r = st.rot;
  if (!r.drag) {
    r.idle += dt;
    if (!rm && r.idle > 2.2) r.vy += (0.35 - r.vy) * (1 - Math.exp(-dt * 1.5)); // resume slow spin
    else r.vy *= Math.exp(-dt * 4);
    r.vx *= Math.exp(-dt * 4);
  }
  r.y += r.vy * dt;
  r.x = Math.max(-1.3, Math.min(1.3, r.x + r.vx * dt));
  if (rm && !r.drag) { r.vy = 0; r.vx = 0; }
  obj.rotation.y = r.y;
}

/* ------------------------------------------------------------------ public API */
export function setMode(mode, opts = {}) {
  init();
  if (!renderer) return;
  const prev = st.mode;
  st.mode = mode;
  st.rectEl = opts.rectEl || null;
  st.getProgress = opts.progress || (() => 0);
  st.zoomK = 1;
  st.fit = opts.fit || 0.4;
  st.sp = st.getProgress();
  st.rot.x = 0.25; st.rot.y = 0; st.rot.vx = 0; st.rot.vy = reduced() ? 0 : 0.35; st.rot.idle = 3;
  canvas.style.opacity = mode === 'off' ? 0 : 1;
  molGroup.visible = mode === 'mol';
  if (mode === 'story' || mode === 'protein') {
    buildWorld();
    if (world.built) { world.protein.visible = true; world.ligand.group.visible = true; world.protein.rotation.set(0, 0, 0); }
  } else if (prev === 'story' || prev === 'protein') disposeWorld();
  if (mode !== 'mol') disposeMol();
  st.active = true;
  kick();
}
export const setActive = (v) => { st.active = v; if (v) kick(); };

export function showMolecule(cand, { confIndex = 0, style = 'ballstick' } = {}) {
  init();
  if (!renderer) return null;
  disposeMol();
  const cf = cand.conformer;
  molObj = buildMol({ atoms: cf.atoms, xyz: cf.confs[Math.min(confIndex, cf.confs.length - 1)], bonds: cf.bonds }, { style });
  molGroup.add(molObj.group);
  molGroup.rotation.set(0.25, 0, 0);
  st.molData = { cand, confIndex, style };
  kick();
  return molObj;
}
export const currentMol = () => molObj;
export const zoom = (k) => { st.zoomK = Math.max(0.45, Math.min(2.4, st.zoomK * k)); kick(); };
export const resetView = () => { st.zoomK = 1; st.rot.x = 0.25; st.rot.vx = 0; st.rot.vy = 0.35; st.rot.idle = 3; kick(); };
export const setProteinParts = (o) => { Object.assign(st, o); kick(); };

/** Drag to rotate, pinch to zoom, hover to pick atoms (mol mode). */
export function bindInteraction(el, { onHover } = {}) {
  const pts = new Map();
  let lastX = 0, lastY = 0, pinch = 0;
  const ray = new THREE.Raycaster(), ndc = new THREE.Vector2();
  const down = (e) => {
    el.setPointerCapture?.(e.pointerId);
    pts.set(e.pointerId, [e.clientX, e.clientY]);
    lastX = e.clientX; lastY = e.clientY;
    st.rot.drag = pts.size === 1; st.rot.idle = 0;
    el.classList.add('grab');
    kick();
  };
  const move = (e) => {
    if (pts.has(e.pointerId)) {
      pts.set(e.pointerId, [e.clientX, e.clientY]);
      if (pts.size === 2) {
        const [a, b] = [...pts.values()];
        const d = Math.hypot(a[0] - b[0], a[1] - b[1]);
        if (pinch) zoom(pinch / d);
        pinch = d;
        return;
      }
      const dx = e.clientX - lastX, dy = e.clientY - lastY;
      lastX = e.clientX; lastY = e.clientY;
      st.rot.y += dx * 0.009; st.rot.x = Math.max(-1.3, Math.min(1.3, st.rot.x + dy * 0.009));
      st.rot.vy = dx * 0.35; st.rot.vx = dy * 0.35;
      kick();
    } else if (onHover && molObj && st.mode === 'mol') {
      const r = el.getBoundingClientRect();
      ndc.set(((e.clientX - r.left) / r.width) * 2 - 1, -(((e.clientY - r.top) / r.height) * 2 - 1));
      // map through the shifted view: use full-viewport coordinates
      ndc.set((e.clientX / W) * 2 - 1, -((e.clientY / H) * 2 - 1));
      ray.setFromCamera(ndc, camera);
      const hit = ray.intersectObject(molObj.atomMesh)[0];
      const i = hit ? hit.instanceId : -1;
      molObj.hover(i);
      onHover(i >= 0 ? { index: i, z: molObj.atoms[i] } : null, e);
      kick();
    }
  };
  const up = (e) => {
    pts.delete(e.pointerId);
    pinch = 0;
    st.rot.drag = false; st.rot.idle = 0;
    el.classList.remove('grab');
  };
  el.addEventListener('pointerdown', down);
  el.addEventListener('pointermove', move);
  el.addEventListener('pointerup', up);
  el.addEventListener('pointercancel', up);
  el.addEventListener('pointerleave', () => onHover && onHover(null));
  el.addEventListener('keydown', (e) => {
    const k = { ArrowLeft: [-0.12, 0], ArrowRight: [0.12, 0], ArrowUp: [0, -0.12], ArrowDown: [0, 0.12] }[e.key];
    if (k) { st.rot.y += k[0]; st.rot.x = Math.max(-1.3, Math.min(1.3, st.rot.x + k[1])); st.rot.idle = 0; e.preventDefault(); kick(); }
    if (e.key === '+' || e.key === '=') zoom(0.88);
    if (e.key === '-') zoom(1.14);
  });
  return () => {};
}
