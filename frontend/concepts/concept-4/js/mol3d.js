// Soft pastel ball-and-stick viewer (Three.js) and a 2D canvas "stem" view of a protein CA trace.
import * as THREE from 'three';
import { reduced, clamp } from './util.js';

const COL = { 6: 0x9cc08a, 7: 0x8fa2e6, 8: 0xf08d6e, 16: 0xf3c76f, 17: 0x6fd0a0, 9: 0x8fd8d8, 35: 0xc59a6a, 1: 0xf2efe6, 15: 0xe6a96f };
const RAD = { 6: 0.34, 7: 0.33, 8: 0.31, 16: 0.44, 17: 0.43, 9: 0.27, 35: 0.5, 1: 0.2, 15: 0.44 };

export class MolViewer {
  constructor(host, { autoRotate = true, breathe = true, interactive = true } = {}) {
    this.host = host; this.auto = autoRotate; this.breathe = breathe; this.interactive = interactive;
    this.vel = { x: 0, y: 0 }; this.drag = null; this.vis = true; this.dead = false; this.raf = 0;
    const r = this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'low-power' });
    r.setPixelRatio(Math.min(devicePixelRatio || 1, 2)); r.setClearColor(0x000000, 0);
    r.domElement.className = 'gl'; r.domElement.setAttribute('role', 'img');
    r.domElement.setAttribute('aria-label', 'Interactive 3D ball-and-stick model of a computed molecular shape. Drag to rotate, or use the arrow keys.');
    r.domElement.tabIndex = 0;
    host.appendChild(r.domElement);
    this.scene = new THREE.Scene();
    this.cam = new THREE.PerspectiveCamera(32, 1, 0.1, 200);
    this.scene.add(new THREE.HemisphereLight(0xfffaf0, 0xbfd4b0, 1.9));
    const key = new THREE.DirectionalLight(0xfff0dc, 1.5); key.position.set(-4, 6, 8); this.scene.add(key);
    const rim = new THREE.DirectionalLight(0xffc9a4, 0.8); rim.position.set(6, -3, -5); this.scene.add(rim);
    this.pivot = new THREE.Group(); this.scene.add(this.pivot);
    this.pivot.rotation.set(0.3, -0.5, 0);
    this.q = this.pivot.quaternion;
    this._bind(); this._observe();
    this.resize();
  }
  setMolecule(atoms, bonds, confs, idx = 0) {
    this.atoms = atoms; this.bonds = bonds; this.confs = confs;
    this._clear();
    const n = atoms.length;
    const sph = new THREE.SphereGeometry(1, 20, 14);
    this.am = new THREE.InstancedMesh(sph, new THREE.MeshStandardMaterial({ roughness: 0.32, metalness: 0, transparent: true, opacity: 0.88 }), n);
    atoms.forEach((z, i) => this.am.setColorAt(i, new THREE.Color(COL[z] ?? 0xcbb8ea)));
    const cyl = new THREE.CylinderGeometry(1, 1, 1, 10, 1, true);
    const nb = bonds.reduce((a, b) => a + (b[2] >= 3 ? 3 : b[2] === 2 ? 2 : 1), 0);
    this.bm = new THREE.InstancedMesh(cyl, new THREE.MeshStandardMaterial({ color: 0xe8dcc4, roughness: 0.5, transparent: true, opacity: 0.8 }), nb);
    this.pivot.add(this.am, this.bm);
    this.setConformer(idx); this.fit();
  }
  setConformer(i) {
    const xyz = this.confs[i], m = new THREE.Matrix4(), q = new THREE.Quaternion(), s = new THREE.Vector3();
    const c = xyz.reduce((a, p) => [a[0] + p[0], a[1] + p[1], a[2] + p[2]], [0, 0, 0]).map((v) => v / xyz.length);
    const P = xyz.map((p) => new THREE.Vector3(p[0] - c[0], p[1] - c[1], p[2] - c[2]));
    this.radius = Math.max(...P.map((p) => p.length())) + 0.8;
    this.atoms.forEach((z, k) => { const r = RAD[z] ?? 0.36; m.compose(P[k], q.identity(), s.set(r, r, r)); this.am.setMatrixAt(k, m); });
    let bi = 0; const up = new THREE.Vector3(0, 1, 0), d = new THREE.Vector3(), mid = new THREE.Vector3(), off = new THREE.Vector3(), tmp = new THREE.Vector3(0.3, 0.7, 0.5);
    for (const [a, b, o] of this.bonds) {
      d.subVectors(P[b], P[a]); const len = d.length(); d.normalize();
      q.setFromUnitVectors(up, d); mid.addVectors(P[a], P[b]).multiplyScalar(0.5);
      const n = o >= 3 ? 3 : o === 2 ? 2 : 1, rad = n === 1 ? 0.1 : 0.065;
      off.crossVectors(d, tmp).normalize().multiplyScalar(0.14);
      for (let k = 0; k < n; k++) {
        const sh = n === 1 ? 0 : (k - (n - 1) / 2);
        const pos = mid.clone().addScaledVector(off, sh);
        m.compose(pos, q, s.set(rad, len, rad)); this.bm.setMatrixAt(bi++, m);
      }
    }
    this.am.instanceMatrix.needsUpdate = true; this.bm.instanceMatrix.needsUpdate = true;
    if (this.am.instanceColor) this.am.instanceColor.needsUpdate = true;
    this.render();
  }
  fit() { const d = this.radius / Math.tan((this.cam.fov * Math.PI) / 360) * (this.aspect < 1 ? 1.25 / Math.max(this.aspect, 0.7) : 1.12); this.cam.position.set(0, 0, d); this.cam.near = d * 0.2; this.cam.far = d * 3; this.cam.updateProjectionMatrix(); }
  resize() {
    const w = this.host.clientWidth || 300, h = this.host.clientHeight || 300;
    this.aspect = w / h; this.renderer.setSize(w, h, false); this.cam.aspect = this.aspect;
    if (this.radius) this.fit(); this.cam.updateProjectionMatrix(); this.render();
  }
  rotate(dx, dy) {
    const qy = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(0, 1, 0), dx);
    const qx = new THREE.Quaternion().setFromAxisAngle(new THREE.Vector3(1, 0, 0), dy);
    this.q.premultiply(qy).premultiply(qx);
  }
  _bind() {
    const el = this.renderer.domElement;
    el.style.touchAction = 'pan-y';
    el.addEventListener('pointerdown', (e) => { this.drag = { x: e.clientX, y: e.clientY, id: e.pointerId }; this.vel = { x: 0, y: 0 }; el.setPointerCapture(e.pointerId); el.classList.add('grab'); });
    el.addEventListener('pointermove', (e) => {
      if (!this.drag) return;
      const dx = (e.clientX - this.drag.x) * 0.011, dy = e.pointerType === 'touch' ? 0 : (e.clientY - this.drag.y) * 0.011;
      this.drag.x = e.clientX; this.drag.y = e.clientY; this.vel = { x: dx, y: dy }; this.rotate(dx, dy); this.render();
    });
    const up = () => { this.drag = null; el.classList.remove('grab'); this.kick(); };
    el.addEventListener('pointerup', up); el.addEventListener('pointercancel', up);
    el.addEventListener('keydown', (e) => {
      const k = { ArrowLeft: [-0.2, 0], ArrowRight: [0.2, 0], ArrowUp: [0, -0.2], ArrowDown: [0, 0.2] }[e.key];
      if (k) { e.preventDefault(); this.rotate(k[0], k[1]); this.render(); }
    });
    el.addEventListener('dblclick', () => { this.pivot.rotation.set(0.3, -0.5, 0); this.render(); });
    this.ro = new ResizeObserver(() => this.resize()); this.ro.observe(this.host);
  }
  _observe() {
    this.io = new IntersectionObserver(([e]) => { this.vis = e.isIntersecting; this.kick(); }, { rootMargin: '60px' });
    this.io.observe(this.host);
    this._vc = () => this.kick(); document.addEventListener('visibilitychange', this._vc);
  }
  kick() { if (!this.raf && !this.dead && !reduced.matches) this.raf = requestAnimationFrame((t) => this.frame(t)); }
  frame(now) {
    this.raf = 0; if (this.dead || !this.vis || document.hidden) return;
    const t = now / 1000;
    if (!this.drag) {
      this.rotate(this.vel.x, this.vel.y); this.vel.x *= 0.94; this.vel.y *= 0.94;
      if (this.auto) this.rotate(0.0035, 0.0006);
    }
    const s = this.breathe ? 1 + 0.028 * Math.sin(t * 1.25) : 1;
    this.pivot.scale.setScalar(s);
    this.renderer.render(this.scene, this.cam); this.raf = requestAnimationFrame((n) => this.frame(n));
  }
  render() { this.renderer.render(this.scene, this.cam); }
  _clear() { for (const m of [this.am, this.bm]) if (m) { this.pivot.remove(m); m.geometry.dispose(); m.material.dispose(); m.dispose(); } }
  dispose() {
    this.dead = true; cancelAnimationFrame(this.raf); this.io.disconnect(); this.ro.disconnect();
    document.removeEventListener('visibilitychange', this._vc); this._clear();
    this.renderer.dispose(); this.renderer.forceContextLoss(); this.renderer.domElement.remove();
  }
}

// 2D canvas: alpha-carbon trace drawn as plant stems, pocket atoms, crystallised ligand. Experimental structure, not a candidate pose.
export class ProteinStem {
  constructor(canvas, s) {
    this.cv = canvas; this.ctx = canvas.getContext('2d'); this.s = s; this.yaw = 0.6; this.pitch = 0.35; this.vis = true; this.drag = null; this.dead = false; this.raf = 0;
    const all = s.ca; this.c = all.reduce((a, p) => [a[0] + p[0], a[1] + p[1], a[2] + p[2]], [0, 0, 0]).map((v) => v / all.length);
    this.ext = s.max_extent / 2 + 4;
    canvas.style.touchAction = 'pan-y';
    canvas.addEventListener('pointerdown', (e) => { this.drag = { x: e.clientX, y: e.clientY }; canvas.setPointerCapture(e.pointerId); });
    canvas.addEventListener('pointermove', (e) => { if (!this.drag) return; this.yaw += (e.clientX - this.drag.x) * 0.01; if (e.pointerType !== 'touch') this.pitch = clamp(this.pitch + (e.clientY - this.drag.y) * 0.01, -1.3, 1.3); this.drag.x = e.clientX; this.drag.y = e.clientY; this.draw(); });
    const up = () => { this.drag = null; }; canvas.addEventListener('pointerup', up); canvas.addEventListener('pointercancel', up);
    canvas.tabIndex = 0;
    canvas.addEventListener('keydown', (e) => { const k = { ArrowLeft: -0.2, ArrowRight: 0.2 }[e.key]; if (k) { e.preventDefault(); this.yaw += k; this.draw(); } });
    this.io = new IntersectionObserver(([e]) => { this.vis = e.isIntersecting; this.kick(); }); this.io.observe(canvas);
    this.ro = new ResizeObserver(() => { this.size(); this.draw(); }); this.ro.observe(canvas);
    this._vc = () => this.kick(); document.addEventListener('visibilitychange', this._vc);
    this.size(); this.draw(); this.kick();
  }
  size() { const d = Math.min(devicePixelRatio || 1, 2); this.d = d; this.W = this.cv.width = this.cv.clientWidth * d; this.H = this.cv.height = this.cv.clientHeight * d; }
  kick() { if (!this.raf && !this.dead && !reduced.matches) this.raf = requestAnimationFrame(() => this.frame()); }
  frame() { this.raf = 0; if (this.dead || !this.vis || document.hidden) return; if (!this.drag) this.yaw += 0.0035; this.draw(); this.raf = requestAnimationFrame(() => this.frame()); }
  proj(p) {
    const x = p[0] - this.c[0], y = p[1] - this.c[1], z = p[2] - this.c[2];
    const cy = Math.cos(this.yaw), sy = Math.sin(this.yaw), cp = Math.cos(this.pitch), sp = Math.sin(this.pitch);
    const x1 = x * cy + z * sy, z1 = -x * sy + z * cy, y1 = y * cp - z1 * sp, z2 = y * sp + z1 * cp;
    const k = Math.min(this.W, this.H) / (this.ext * 2.3), f = 1 + z2 / (this.ext * 5);
    return [this.W / 2 + x1 * k * f, this.H / 2 + y1 * k * f, z2];
  }
  draw() {
    const { ctx, s, W, H, d } = this; ctx.clearRect(0, 0, W, H);
    const P = s.ca.map((p) => this.proj(p));
    const segs = []; for (let i = 0; i < P.length - 1; i++) segs.push([P[i], P[i + 1], i / P.length]);
    segs.sort((a, b) => a[0][2] + a[1][2] - b[0][2] - b[1][2]);
    ctx.lineCap = 'round';
    const dep = (z) => clamp(0.5 + z / (this.ext * 1.6), 0, 1);
    for (const [a, b, u] of segs) {
      const k = dep((a[2] + b[2]) / 2);
      ctx.strokeStyle = `hsla(${95 + u * 45},${38 + k * 14}%,${52 - k * 14}%,${0.45 + k * 0.5})`;
      ctx.lineWidth = (2 + k * 4.5) * d; ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke();
    }
    ctx.fillStyle = 'rgba(112,92,185,.55)';
    for (const p of s.pocket.xyz) { const q = this.proj(p); ctx.beginPath(); ctx.arc(q[0], q[1], (1.6 + dep(q[2]) * 1.4) * d, 0, 7); ctx.fill(); }
    const L = s.ligand, LP = L.xyz.map((p) => this.proj(p));
    ctx.strokeStyle = 'rgba(224,92,60,.9)'; ctx.lineWidth = 3 * d;
    for (const [a, b] of L.bonds) { ctx.beginPath(); ctx.moveTo(LP[a][0], LP[a][1]); ctx.lineTo(LP[b][0], LP[b][1]); ctx.stroke(); }
    L.atoms.forEach((z, i) => { ctx.beginPath(); ctx.arc(LP[i][0], LP[i][1], (z === 6 ? 4 : 4.6) * d, 0, 7); ctx.fillStyle = z === 7 ? '#6b7fd8' : z === 8 ? '#e0452b' : '#f08a62'; ctx.fill(); });
  }
  dispose() { this.dead = true; cancelAnimationFrame(this.raf); this.io.disconnect(); this.ro.disconnect(); document.removeEventListener('visibilitychange', this._vc); }
}
