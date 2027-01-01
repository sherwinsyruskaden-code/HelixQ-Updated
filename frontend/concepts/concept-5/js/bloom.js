import { THREE, gl, disposeObject, wake } from './gl.js';
import { buildMolecule, frameOf, lights } from './mol.js';
import { reduced } from './util.js';

/* One shared WebGL context: renders the hovered candidate into a scissored rectangle under the cursor. */
export function createBloom() {
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(36, 1, 0.1, 50);
  camera.position.set(0, 0, 9.5);
  lights(scene);
  const cache = new Map();
  let cur = null, rect = null, s = 0, target = 0, spin = 0;

  const get = (c) => {
    if (cache.has(c.id)) return cache.get(c.id);
    const conf = c.conformer; const fr = frameOf(conf.confs[0], 2.6);
    const m = buildMolecule({ atoms: conf.atoms, bonds: conf.bonds }, conf.confs[0], fr);
    m.group.visible = false; scene.add(m.group); cache.set(c.id, m);
    return m;
  };
  const mod = {
    show(c, x, y, size) { if (cur && cur.group) cur.group.visible = false; cur = get(c); cur.group.visible = true; rect = { x, y, size }; target = 1; wake(); },
    move(x, y, size) { if (rect) { rect.x = x; rect.y = y; rect.size = size; wake(); } },
    hide() { target = 0; wake(); },
    frame(t, dt) {
      const k = reduced() ? 1 : 1 - Math.pow(0.0008, dt);
      s += (target - s) * k;
      if (target === 0 && s < 0.01) { gl.renderer.setScissorTest(false); gl.renderer.setViewport(0, 0, gl.w, gl.h); gl.renderer.clear(); s = 0; return false; }
      spin += dt * 0.8;
      if (cur && rect) {
        const e = 1 - Math.pow(1 - s, 3);
        cur.group.rotation.set(0.35, spin, 0, 'YXZ'); cur.group.scale.setScalar(0.2 + 0.8 * e);
        const sz = rect.size, yy = gl.h - rect.y - sz;
        gl.renderer.setScissorTest(false); gl.renderer.setViewport(0, 0, gl.w, gl.h); gl.renderer.clear();
        gl.renderer.setScissorTest(true);
        gl.renderer.setViewport(rect.x, yy, sz, sz); gl.renderer.setScissor(rect.x, yy, sz, sz);
        gl.renderer.render(scene, camera);
      }
      return true;
    },
    dispose() { disposeObject(scene); cache.clear(); },
  };
  return mod;
}
