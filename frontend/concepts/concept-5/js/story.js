import { THREE, gl, disposeObject, wake } from './gl.js';
import { frameOf } from './mol.js';
import { ELEM_R, reduced, coarse } from './util.js';

const rnd = Math.random;
const gauss = () => (rnd() + rnd() + rnd() + rnd() - 2) * 0.9;

const VERT = /* glsl */`
attribute vec3 aB; attribute vec3 aC; attribute vec3 aD; attribute vec4 aR;
uniform float uMorph, uTime, uKeep, uSize, uAspect; uniform vec2 uMouse;
varying vec3 vCol; varying float vK;
void main(){
  float d = aR.x;
  float t0 = smoothstep(0.,1.,clamp((uMorph)*1.45 - d*0.45,0.,1.));
  float t1 = smoothstep(0.,1.,clamp((uMorph-1.)*1.45 - d*0.45,0.,1.));
  float t2 = smoothstep(0.,1.,clamp((uMorph-2.)*1.45 - d*0.45,0.,1.));
  vec3 p = mix(position, aB, t0); p = mix(p, aC, t1); p = mix(p, aD, t2);
  float tr = sin(3.14159*t0) + sin(3.14159*t1) + sin(3.14159*t2);
  vec3 dir = normalize(vec3(sin(aR.w*91.),cos(aR.w*57.),sin(aR.w*33.)) + 1e-3);
  p += dir * tr * (0.5 + aR.z) * 1.1;
  p += vec3(sin(uTime*.6+aR.w*40.), cos(uTime*.5+aR.w*23.), sin(uTime*.4+aR.w*31.)) * 0.035;
  vec4 mv = modelViewMatrix * vec4(p,1.);
  gl_Position = projectionMatrix * mv;
  vec2 ndc = gl_Position.xy / gl_Position.w;
  vec2 dv = (ndc - uMouse) * vec2(uAspect,1.);
  float dist = length(dv);
  float f = exp(-dist*dist*22.) * 0.16;
  gl_Position.xy += (dv/(dist+1e-3)) * f * gl_Position.w / vec2(uAspect,1.);
  vK = 1.0 - smoothstep(uKeep - 0.04, uKeep, aR.y);
  gl_PointSize = vK * uSize * (0.55 + aR.z*1.5) * (9.0 / -mv.z) * (1.0 + exp(-dist*dist*22.)*1.6);
  vec3 acid = vec3(.843,1.,.227), hot = vec3(1.,.231,.122), bone = vec3(.925,.906,.839);
  vCol = aR.w < .06 ? hot : (aR.w < .3 ? bone : acid);
  if (exp(-dist*dist*22.) > .35) vCol = mix(vCol, hot, .6);
}`;
const FRAG = /* glsl */`
varying vec3 vCol; varying float vK;
void main(){
  vec2 c = gl_PointCoord - .5; float r = length(c);
  if (r > .5 || vK < .01) discard;
  gl_FragColor = vec4(vCol, smoothstep(.5,.28,r) * .78);
}`;

export function protFrame(ca) { return frameOf(ca, 4.6); }

export function createStory({ ca, conf, mol, count }) {
  const N = count || (coarse() || innerWidth < 700 ? 4200 : 7600);
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(42, 1, 0.1, 100);
  camera.position.set(0, 0, 12);
  const A = new Float32Array(N * 3), B = new Float32Array(N * 3), C = new Float32Array(N * 3), Dd = new Float32Array(N * 3), R = new Float32Array(N * 4);

  // A: oblate lens cloud with an equatorial ring
  for (let i = 0; i < N; i++) {
    if (rnd() < 0.22) { const a = rnd() * 6.283, r = 6.0 + gauss() * 0.12; A.set([Math.cos(a) * r, Math.sin(a) * r * 0.62, gauss() * 0.15], i * 3); }
    else { const u = rnd() * 6.283, v = Math.acos(2 * rnd() - 1), r = 5.3 * Math.cbrt(rnd()); A.set([r * Math.sin(v) * Math.cos(u), r * Math.sin(v) * Math.sin(u) * 0.62, r * Math.cos(v) * 0.9], i * 3); }
  }
  // B: real Calpha trace
  if (ca && ca.length > 3) {
    const f = protFrame(ca);
    const pts = ca.map((p) => new THREE.Vector3((p[0] - f.c[0]) * f.s, (p[1] - f.c[1]) * f.s, (p[2] - f.c[2]) * f.s));
    const curve = new THREE.CatmullRomCurve3(pts, false, 'centripetal');
    for (let i = 0; i < N; i++) { const p = curve.getPoint(rnd()); B.set([p.x + gauss() * 0.11, p.y + gauss() * 0.11, p.z + gauss() * 0.11], i * 3); }
  } else B.set(A);
  // C: funnel (surface-weighted)
  for (let i = 0; i < N; i++) {
    const u = Math.pow(rnd(), 0.8); const y = 4.2 - 8.2 * u; const r = (0.22 + 4.3 * Math.pow(1 - u, 1.9)) * (0.82 + 0.18 * rnd());
    const a = rnd() * 6.283 + u * 5;
    C.set([Math.cos(a) * r, y, Math.sin(a) * r * 0.55], i * 3);
  }
  // D: one candidate molecule (real conformer)
  {
    const f = frameOf(conf, 4.0); const n = mol.atoms.length;
    const w = mol.atoms.map((z) => Math.pow(ELEM_R[z] ?? 0.4, 2)); const tw = w.reduce((a, b) => a + b, 0);
    const P = conf.map((p) => [(p[0] - f.c[0]) * f.s, (p[1] - f.c[1]) * f.s, (p[2] - f.c[2]) * f.s]);
    for (let i = 0; i < N; i++) {
      let p;
      if (rnd() < 0.62) {
        let x = rnd() * tw, k = 0; while (k < n - 1 && x > w[k]) { x -= w[k]; k++; }
        const r = (ELEM_R[mol.atoms[k]] ?? 0.4) * 0.62 * Math.cbrt(rnd());
        const u = rnd() * 6.283, v = Math.acos(2 * rnd() - 1);
        p = [P[k][0] + r * Math.sin(v) * Math.cos(u), P[k][1] + r * Math.sin(v) * Math.sin(u), P[k][2] + r * Math.cos(v)];
      } else {
        const b = mol.bonds[(rnd() * mol.bonds.length) | 0]; const t = rnd();
        p = [0, 1, 2].map((q) => P[b[0]][q] + (P[b[1]][q] - P[b[0]][q]) * t + gauss() * 0.04);
      }
      Dd.set(p, i * 3);
    }
  }
  for (let i = 0; i < N; i++) R.set([rnd(), rnd(), rnd(), rnd()], i * 4);

  const geo = new THREE.BufferGeometry();
  geo.setAttribute('position', new THREE.BufferAttribute(A, 3));
  geo.setAttribute('aB', new THREE.BufferAttribute(B, 3));
  geo.setAttribute('aC', new THREE.BufferAttribute(C, 3));
  geo.setAttribute('aD', new THREE.BufferAttribute(Dd, 3));
  geo.setAttribute('aR', new THREE.BufferAttribute(R, 4));
  geo.boundingSphere = new THREE.Sphere(new THREE.Vector3(), 20);
  const uni = { uMorph: { value: 0 }, uTime: { value: 0 }, uKeep: { value: 1 }, uSize: { value: 5 }, uAspect: { value: 1 }, uMouse: { value: new THREE.Vector2(9, 9) } };
  const mat = new THREE.ShaderMaterial({ vertexShader: VERT, fragmentShader: FRAG, uniforms: uni, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending });
  const pts = new THREE.Points(geo, mat);
  const group = new THREE.Group(); group.add(pts); scene.add(group);

  const S = { morph: 0, target: 0, keep: 1, keepT: 1, mx: 9, my: 9, mtx: 9, mty: 9, spin: 0, offset: 0, offsetT: 0, scale: 1, hold: false };
  const mod = {
    group, uni, state: S, count: N,
    setMorph(m, now) { S.target = m; if (now) S.morph = m; wake(); },
    setKeep(k, now) { S.keepT = k; if (now) S.keep = k; wake(); },
    setMouse(x, y) { S.mtx = x; S.mty = y; wake(); },
    setOffset(x, now) { S.offsetT = x; if (now) S.offset = x; wake(); },
    resize(w, h) {
      uni.uAspect.value = w / h; camera.aspect = w / h;
      camera.position.z = w / h < 0.8 ? 20 : w / h < 1.3 ? 13.5 : 12;
      uni.uSize.value = 5 * gl.dpr * (w < 700 ? 0.8 : 1);
      camera.updateProjectionMatrix();
    },
    frame(t, dt) {
      const still = reduced();
      const k = still ? 1 : 1 - Math.pow(0.0006, dt);
      const dm = S.target - S.morph; S.morph += dm * k;
      S.keep += (S.keepT - S.keep) * k; S.offset += (S.offsetT - S.offset) * k;
      S.mx += (S.mtx - S.mx) * 0.25; S.my += (S.mty - S.my) * 0.25;
      uni.uMorph.value = S.morph; uni.uKeep.value = S.keep; uni.uTime.value = still ? 0 : t;
      uni.uMouse.value.set(S.mx, S.my);
      group.position.x = S.offset;
      group.rotation.y = (still ? 0 : t * 0.07) + S.morph * 0.55; group.rotation.x = 0.12 * Math.sin(S.morph * 1.3);
      gl.renderer.setScissorTest(false); gl.renderer.setViewport(0, 0, gl.w, gl.h);
      gl.renderer.render(scene, camera);
      if (still) return Math.abs(dm) > 0.002 || Math.abs(S.keepT - S.keep) > 0.002;
      return true;
    },
    dispose() { disposeObject(scene); },
  };
  return mod;
}
