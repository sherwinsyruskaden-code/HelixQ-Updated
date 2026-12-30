// The "descent": a replay of a real run. Particle counts are scaled from the run's real stage counts;
// every number printed beside a gate is the real count from target.stages (and counts up as particles cross).
import { fmt, reduced } from './util.js';

const SPEED = 0.105; // gate units per second
const G = [0.2, 0.34, 0.46, 0.58, 0.745, 0.865]; // gate heights (0 top, 1 bottom)
const SP0 = 4.8, SP1 = 7.4, NP = 240;
const num = (s) => +String(s).replace(/,/g, '');

export function runFacts(t) {
  const st = t.stages;
  const gen = st[3], val = st[4], pred = st[5], nov = st[6], sel = st[7];
  const rejected = Object.values(val.rejected_by || {}).reduce((a, b) => a + b, 0);
  const groups = {};
  for (const [k, v] of Object.entries(val.rejected_by || {})) {
    const key = k.startsWith('hard to synthesise') ? 'hard to synthesise (SA score above 6)' : k;
    groups[key] = (groups[key] || 0) + v;
  }
  const scored = (pred.detail.match(/([\d,]+) compounds scored/) || [])[1];
  const above = (pred.detail.match(/([\d,]+) at or above/) || [])[1];
  const checked = Object.values(nov.counts || {}).reduce((a, b) => a + b, 0);
  return {
    generated: gen.generated, unique: gen.unique_valid, dup: gen.generated - gen.unique_valid, rejected, passed: gen.unique_valid - rejected, groups,
    scored: scored ? num(scored) : gen.unique_valid - rejected, above: above ? num(above) : null,
    checked, counts: nov.counts || {}, pool: sel.pool, k: sel.k, solver: sel.solver, optimal: sel.proved_optimal, config: sel.config,
  };
}

export function createDescent(canvas, t, hooks = {}) {
  const f = runFacts(t);
  const ctx = canvas.getContext('2d');
  let W = 0, H = 0, dpr = 1, raf = 0, T = 0, last = 0, playing = false, stage = -1, done = false, disposed = false;
  const rng = (() => { let s = 99; return () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296); })();

  // sprites
  const sprite = (rgb) => {
    const c = document.createElement('canvas'); c.width = c.height = 48;
    const g = c.getContext('2d'), gr = g.createRadialGradient(24, 24, 0, 24, 24, 24);
    gr.addColorStop(0, `rgba(${rgb},1)`); gr.addColorStop(0.25, `rgba(${rgb},.55)`); gr.addColorStop(1, `rgba(${rgb},0)`);
    g.fillStyle = gr; g.fillRect(0, 0, 48, 48);
    return c;
  };
  const SP = { blue: sprite('88,130,230'), teal: sprite('46,230,214'), amber: sprite('255,180,84'), red: sprite('255,110,96'), grey: sprite('140,160,185'), white: sprite('235,250,255') };

  // phase 1 particles with fates
  const fate = [];
  const nDup = Math.max(1, Math.round((NP * f.dup) / f.generated));
  const nRej = Math.max(1, Math.round((NP * f.rejected) / f.generated));
  const nTop = 3;
  for (let i = 0; i < NP; i++) fate.push(i < nDup ? 1 : i < nDup + nRej ? 2 : i < nDup + nRej + nTop ? 9 : 4);
  for (let i = fate.length - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); [fate[i], fate[j]] = [fate[j], fate[i]]; }
  const P1 = fate.map((fa, i) => ({ fa, s: SP0 + (i / NP) * (SP1 - SP0) + rng() * 0.2, u: (rng() + rng() + rng() - 1.5) / 1.5, dir: rng() < 0.5 ? -1 : 1, ph: rng() * 6.28 }));

  // phase 2 dots (one dot = one compound): 60 checked; outcomes from real counts
  const outcomes = [];
  for (const [k, n] of Object.entries(f.counts)) for (let i = 0; i < n; i++) outcomes.push(k);
  for (let i = outcomes.length - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); [outcomes[i], outcomes[j]] = [outcomes[j], outcomes[i]]; }
  let poolSeen = 0, selSeen = 0;
  const lastP1 = SP1 + 0.2 + (G[3] - 0.03) / SPEED;
  const T2 = lastP1 + 0.3;
  const P2 = outcomes.map((o, i) => {
    let kind = o, rank = -1;
    if (o === 'potentially_novel') { poolSeen++; if (poolSeen <= f.k) { /* chosen below */ } }
    return { o, kind, rank, x: ((i % 12) + 0.5) / 12 * 2 - 1 + (rng() - 0.5) * 0.1, y0: G[3] + 0.012 + Math.floor(i / 12) * 0.012, ph: rng() * 6.28 };
  });
  // choose which of the pool are selected: spread across the pool so the picture is not ordered
  const poolIdx = P2.map((p, i) => (p.o === 'potentially_novel' ? i : -1)).filter((i) => i >= 0);
  const stride = poolIdx.length / f.k;
  for (let r = 0; r < f.k; r++) { const p = P2[poolIdx[Math.floor(r * stride)]]; if (p) { p.sel = true; p.rank = r + 1; } }
  const tGate5 = (G[4] - G[3] - 0.012) / SPEED, tGate6 = (G[5] - G[3] - 0.012) / SPEED;
  const tSettle = T2 + tGate6 + 2.2;
  const END = tSettle + 1.2;
  const starts = [0, 1.5, 3.0, SP0 - 0.4, SP0 + (G[1] - 0.03) / SPEED - 0.5, SP0 + (G[2] - 0.03) / SPEED - 0.3, SP0 + (G[3] - 0.03) / SPEED - 0.3, T2 + tGate5 + 0.8];
  const stageAt = (x) => { let s = 0; for (let i = 0; i < starts.length; i++) if (x >= starts[i]) s = i; return s; };

  const flash = new Array(6).fill(0);
  const tally = new Array(6).fill(0).map(() => [0, 0]); // [passed, removed] fractions

  function resize() {
    const r = canvas.getBoundingClientRect();
    dpr = Math.min(devicePixelRatio || 1, 2);
    W = r.width; H = r.height;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    draw();
  }
  const ro = new ResizeObserver(resize);
  ro.observe(canvas);

  const hw = (y) => W * (0.30 - 0.19 * Math.min(1, Math.max(0, (y - 0.12) / (G[3] - 0.12))));
  const cx = () => W * 0.5;
  const px = (u, y) => cx() + u * hw(y);

  function dot(img, x, y, r, a = 1) {
    ctx.globalAlpha = Math.max(0, Math.min(1, a));
    ctx.drawImage(img, x - r, y - r, r * 2, r * 2);
  }

  function draw() {
    if (!W) return;
    ctx.clearRect(0, 0, W, H);
    ctx.globalCompositeOperation = 'lighter';
    const Y = (u) => u * H;
    // funnel outline
    ctx.globalAlpha = 1;
    ctx.strokeStyle = 'rgba(80,200,210,.16)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let y = 0.02; y <= G[3] + 0.001; y += 0.01) { const x = cx() - hw(y); y === 0.02 ? ctx.moveTo(x, Y(y)) : ctx.lineTo(x, Y(y)); }
    ctx.stroke();
    ctx.beginPath();
    for (let y = 0.02; y <= G[3] + 0.001; y += 0.01) { const x = cx() + hw(y); y === 0.02 ? ctx.moveTo(x, Y(y)) : ctx.lineTo(x, Y(y)); }
    ctx.stroke();

    const small = W < 560;
    // phase 1
    let crossed = [[0, 0], [0, 0], [0, 0], [0, 0]]; // per gate: [survivor crossings, removed crossings]
    const total = [[0, 0], [0, 0], [0, 0], [0, 0]];
    P1.forEach((p) => {
      const age = T - p.s;
      const gateIdx = p.fa === 1 ? 0 : p.fa === 2 ? 1 : p.fa === 4 ? 3 : -1;
      for (let g = 0; g < 4; g++) {
        const exits = gateIdx === g;
        if (g < 2 && !exits) { /* survivors of gates 0-1 */ }
        // a particle is counted at gate g only if it was still in the stream there
        const present = gateIdx === -1 || gateIdx >= g;
        if (!present) continue;
        total[g][exits ? 1 : 0]++;
        const yG = 0.03 + (G[g] - 0.03);
        if (age * SPEED + 0.03 >= yG) crossed[g][exits ? 1 : 0]++;
      }
      if (age < 0) return;
      let y = 0.03 + age * SPEED;
      let x = px(p.u, Math.min(y, G[3]));
      let col = y < G[2] ? SP.blue : SP.teal;
      let a = Math.min(1, age * 2);
      let r = 7;
      if (gateIdx >= 0 && y > G[gateIdx]) {
        const d = y - G[gateIdx];
        x = px(p.u, G[gateIdx]) + p.dir * d * W * (gateIdx === 3 ? 1.3 : 0.95) * (gateIdx === 0 ? -Math.sign(p.dir) : 1);
        if (gateIdx === 0) x = px(p.u, G[0]) - Math.abs(d) * W * 0.9;
        if (gateIdx === 1) x = px(p.u, G[1]) + Math.abs(d) * W * 0.9;
        a = Math.max(0, 1 - d / 0.13);
        col = gateIdx === 1 ? SP.red : gateIdx === 0 ? SP.grey : SP.blue;
        y = G[gateIdx] + d * 0.7;
      } else if (p.fa === 9 && y > G[3]) a = 0; // survivors hand over to the one-dot-per-compound view
      if (y > G[2] && col === SP.blue) col = SP.teal;
      dot(col, x + Math.sin(T * 2 + p.ph) * 1.2, Y(y), r, a * (col === SP.blue ? 0.7 : 0.9));
    });
    for (let g = 0; g < 4; g++) {
      tally[g][0] = total[g][0] ? crossed[g][0] / total[g][0] : 0;
      tally[g][1] = total[g][1] ? crossed[g][1] / total[g][1] : 0;
      if (crossed[g][0] + crossed[g][1] > 0 && (tally[g][0] > 0 && tally[g][0] < 1)) flash[g] = 1;
    }

    // phase 2
    const age2 = T - T2;
    if (age2 > -0.4) {
      const zoomA = Math.min(1, (age2 + 0.4) * 1.6);
      ctx.globalAlpha = zoomA;
      let p5 = [0, 0], p6 = [0, 0], t5 = [0, 0], t6 = [0, 0];
      const nSel = P2.filter((p) => p.sel).length;
      P2.forEach((p, i) => {
        const a2 = age2 - i * 0.012;
        const inPool = p.o === 'potentially_novel';
        t5[inPool ? 0 : 1]++;
        if (inPool) t6[p.sel ? 0 : 1]++;
        if (a2 < 0) return;
        let y = p.y0 + a2 * SPEED;
        const bx = px(p.x * 0.9, G[3]);
        let x = bx, col = SP.teal, a = 1, r = 6;
        if (y >= G[4]) { if (inPool) p5[0]++; else p5[1]++; }
        if (y >= G[5] && inPool) { if (p.sel) p6[0]++; else p6[1]++; }
        if (!inPool && y > G[4]) {
          const d = y - G[4];
          x = bx + (p.o === 'exact_known' ? -1 : 1) * d * W * 1.2;
          col = p.o === 'exact_known' ? SP.red : SP.grey; a = Math.max(0, 1 - d / 0.12); y = G[4] + d * 0.6;
        } else if (inPool && !p.sel && y > G[5]) {
          const d = y - G[5];
          x = bx + (p.x > 0 ? 1 : -1) * d * W * 1.1; a = Math.max(0, 1 - d / 0.1); col = SP.grey; y = G[5] + d * 0.6;
        } else if (p.sel && y > G[5]) {
          const rowY = 0.955, k = p.rank - 1;
          const tx = W * (0.12 + (0.76 * k) / Math.max(1, nSel - 1)), settle = Math.min(1, (T - (T2 + tGate6 + 0.15)) / 1.6);
          const e = settle <= 0 ? 0 : 1 - Math.pow(1 - settle, 3);
          x = bx + (tx - bx) * e; y = Math.min(y, G[5] + 0.002) + (rowY - G[5]) * e; col = SP.amber; r = 9 + 5 * e;
        }
        if (p.sel && y < G[5]) { col = SP.white; r = 6.5; }
        dot(col, x, Y(y), r, a);
        if (p.sel && y > G[5] + 0.02 && a2 > tGate6 + 1.5) {
          ctx.globalAlpha = 1; ctx.globalCompositeOperation = 'source-over';
          ctx.fillStyle = 'rgba(255,214,150,.95)'; ctx.font = `500 ${small ? 9 : 11}px "IBM Plex Mono", monospace`; ctx.textAlign = 'center';
          ctx.fillText(String(p.rank), x, Y(0.99)); ctx.globalCompositeOperation = 'lighter';
        }
      });
      tally[4] = [t5[0] ? p5[0] / t5[0] : 0, t5[1] ? p5[1] / t5[1] : 0];
      tally[5] = [t6[0] ? p6[0] / t6[0] : 0, t6[1] ? p6[1] / t6[1] : 0];
    }
    ctx.globalAlpha = 1;
    ctx.globalCompositeOperation = 'source-over';

    // gates
    const rejCount = (i) => [
      [f.unique, f.dup, 'DUPLICATES AND INVALID', 'unique valid', 'removed'],
      [f.passed, f.rejected, 'STRUCTURE RULES', 'pass', 'rejected'],
      [f.scored, 0, 'AFFINITY MODEL', 'scored', f.above != null ? `${fmt(f.above)} at or above median active` : ''],
      [f.checked, f.passed - f.checked, 'TOP BY PREDICTED POTENCY', 'sent to novelty check', 'not sent'],
      [f.counts.potentially_novel || 0, f.checked - (f.counts.potentially_novel || 0), 'NOVELTY CHECK', 'potentially novel', 'known or insufficient evidence'],
      [f.k, f.pool - f.k, 'DIVERSE SELECTION', 'shortlisted', 'not selected'],
    ][i];
    G.forEach((gy, i) => {
      const reveal = i < 4 ? T >= SP0 - 0.5 : T >= T2 - 0.6;
      if (!reveal) return;
      const y = Y(gy), on = i < 4 ? hw(gy) : hw(G[3]);
      const hotA = 0.25 + 0.6 * flash[i];
      flash[i] *= 0.94;
      const g = ctx.createLinearGradient(cx() - on * 1.15, 0, cx() + on * 1.15, 0);
      g.addColorStop(0, 'rgba(46,230,214,0)'); g.addColorStop(0.5, `rgba(120,255,240,${hotA})`); g.addColorStop(1, 'rgba(46,230,214,0)');
      ctx.fillStyle = g; ctx.fillRect(cx() - on * 1.15, y - 1, on * 2.3, 2);
      const [pass, rem, name, passL, remL] = rejCount(i);
      const tp = tally[i][0], tr = tally[i][1];
      ctx.font = `500 ${small ? 9 : 11}px "IBM Plex Mono", monospace`;
      ctx.textAlign = 'left'; ctx.fillStyle = 'rgba(143,170,190,.95)';
      const lx = small ? 4 : 8;
      ctx.fillText(`${String(i + 1).padStart(2, '0')}  ${name}`, lx, y - 7);
      ctx.fillStyle = 'rgba(232,244,250,.95)';
      ctx.font = `500 ${small ? 11 : 13}px "IBM Plex Mono", monospace`;
      ctx.fillText(`${fmt(Math.round(pass * tp))} ${passL}`, lx, y + 16);
      if (rem > 0) { ctx.fillStyle = i === 1 ? 'rgba(255,140,125,.95)' : 'rgba(150,170,190,.95)'; ctx.fillText(`${fmt(Math.round(rem * tr))} ${remL}`, lx, y + 33); }
      else if (remL) { ctx.fillStyle = 'rgba(150,170,190,.95)'; ctx.fillText(remL, lx, y + 33); }
    });
    // scale caption
    ctx.font = `400 ${small ? 9 : 10.5}px "IBM Plex Mono", monospace`;
    ctx.fillStyle = 'rgba(143,170,190,.8)'; ctx.textAlign = 'right';
    if (T > SP0 - 0.5) ctx.fillText(T < T2 - 0.4 ? `1 dot is about ${fmt(f.generated / NP, 0)} compounds` : '1 dot is 1 compound', W - 6, 16);
  }

  function frame(now) {
    raf = 0;
    if (disposed) return;
    const dt = Math.min(0.05, (now - last) / 1000);
    last = now;
    if (playing) T = Math.min(END, T + dt);
    const s = stageAt(T);
    if (s !== stage) { stage = s; hooks.onStage && hooks.onStage(s); }
    draw();
    if (T >= END && !done) { done = true; playing = false; hooks.onDone && hooks.onDone(); }
    if (playing) raf = requestAnimationFrame(frame);
  }
  const kick = () => { if (!raf && !disposed) { last = performance.now(); raf = requestAnimationFrame(frame); } };

  return {
    stageStarts: starts,
    play() { if (reduced()) { T = END; playing = false; kick(); return; } done = false; playing = true; kick(); },
    pause() { playing = false; },
    toggle() { playing ? this.pause() : this.play(); return playing; },
    get playing() { return playing; },
    restart() { T = 0; done = false; stage = -1; playing = !reduced(); kick(); if (reduced()) { T = END; kick(); } },
    skip() { T = END; playing = false; done = false; kick(); },
    reset() { T = 0; done = false; stage = -1; playing = false; kick(); },
    get done() { return done || T >= END; },
    redraw: resize,
    dispose() { disposed = true; cancelAnimationFrame(raf); ro.disconnect(); },
    facts: f,
  };
}
