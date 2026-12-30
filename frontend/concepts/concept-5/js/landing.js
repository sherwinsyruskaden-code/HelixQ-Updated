import { $, $$, clamp, lerp, fmt, f2, byKey, targets, esc, state, stageCounts, pad2 } from './util.js';
import { mount, setVisible, gl } from './gl.js';
import { createStory } from './story.js';
import { hub, ptr, splitLetters, fit } from './fx.js';

const KEYS = [[0, 0], [0.14, 0], [0.27, 1], [0.44, 1], [0.55, 2], [0.72, 2], [0.83, 3], [1, 3]];
const morphAt = (p) => {
  for (let i = 1; i < KEYS.length; i++) if (p <= KEYS[i][0]) { const [a, ma] = KEYS[i - 1], [b, mb] = KEYS[i]; return b === a ? mb : lerp(ma, mb, (p - a) / (b - a)); }
  return 3;
};
const WIN = [[0.2, 0.46], [0.5, 0.73], [0.78, 1.01]];
const bump = (p, [a, b], e = 0.035) => clamp((p - a) / e) * clamp((b - p) / e);

const STAGES = [
  ['Target', '#/discover', 'Identify the protein and load the measured chemistry for it from ChEMBL.'],
  ['Generate', '#/discover/generate', 'Make analogues and fragment recombinations of known active compounds.'],
  ['Filter', '#/discover/filter', 'Drop duplicates, invalid structures and molecules that fail the structure rules.'],
  ['Predict', '#/discover/predict', 'A per-target model estimates potency and gives a 90 % interval.'],
  ['Check', '#/discover/check', 'Look each top candidate up in ChEMBL and PubChem.'],
  ['Choose', '#/results', 'A QUBO selector picks up to ten candidates that are good and different from each other.'],
];

export function landing(root) {
  const cv = byKey('covid19_mpro');
  const cnt = stageCounts(cv);
  const cand = cv.candidates[0];
  const st = cv.structure;

  root.innerHTML = `
  <section class="story" id="story" aria-label="Scroll story: one particle cloud becomes a protein, a funnel and a molecule">
    <div class="sticky">
      <div class="hero" id="hero">
        <h1 aria-label="AffinityLens">
          <span class="kin l1" id="l1" aria-hidden="true">${splitLetters('AFFINITY')}</span>
          <span class="kin l2" id="l2" aria-hidden="true">${splitLetters('LENS')}</span>
        </h1>
        <p class="hero-sub"><b>Target protein in. Up to ten varied candidates out.</b><span>Scroll to scrub one object through the whole pipeline.</span></p>
        <p class="hero-tag mono">Design preview of the interface / real outputs from four demonstration targets</p>
      </div>

      <article class="chap c1" data-i="0" aria-labelledby="c1h">
        <p class="eyebrow mono">01 / Target</p>
        <h2 id="c1h" class="giant">One<br>protein</h2>
        <p class="body">${esc(cv.name)}, ${cv.profile.length} residues, ${cv.profile.mass_kda} kDa. The trace is the experimental structure <b>${esc(st.pdb_id)}</b> (${esc(st.method.toLowerCase().replace('x-ray diffraction', 'X-ray'))}, ${esc(st.resolution)} A), ${st.ca.length} C-alpha positions as exported.</p>
        <p class="note mono">Experimental structure of the target with a known ligand. Not a candidate pose.</p>
      </article>

      <article class="chap c2" data-i="1" aria-labelledby="c2h">
        <p class="eyebrow mono">02 to 05 / The funnel</p>
        <h2 id="c2h" class="giant"><span class="n">${fmt(cnt.generated)}</span><span class="arr">to</span><span class="n hot">${cnt.shortlisted}</span></h2>
        <dl class="funnel">
          <div><dt>Generated</dt><dd>${fmt(cnt.generated)}</dd></div>
          <div><dt>Unique, valid</dt><dd>${fmt(cnt.unique)}</dd></div>
          <div><dt>Pass structure rules</dt><dd>${fmt(cnt.pass)}</dd></div>
          <div><dt>Potentially novel pool</dt><dd>${cnt.pool}</dd></div>
          <div><dt>Shortlisted</dt><dd>${cnt.shortlisted}</dd></div>
        </dl>
        <p class="note mono">Real counts from the ${esc(cv.name.split('(')[0].trim())} run ${esc(cv.run)}. Particle layout is illustrative, not to scale.</p>
      </article>

      <article class="chap c3" data-i="2" aria-labelledby="c3h">
        <p class="eyebrow mono">06 / Choose</p>
        <h2 id="c3h" class="giant">One<br>molecule</h2>
        <p class="body"><b>${esc(cand.id)}</b>, rank ${cand.rank}. Predicted ${esc(cv.unit)} <b>${cand.pred.toFixed(1)}</b>, 90 % interval ${cand.low.toFixed(1)} to ${cand.high.toFixed(1)}. A model estimate, not efficacy.</p>
        <p class="note mono">Computed ${esc(cand.conformer.method)} conformer, a shape the model made. Not a binding pose.</p>
        <a class="btn mag" href="#/candidate/${esc(cand.id)}" data-cursor="OPEN ${esc(cand.id)}">Open this candidate</a>
      </article>

      <div class="readout mono" aria-hidden="true">
        <span data-s="0">Cloud</span><i></i><span data-s="1">Protein</span><i></i><span data-s="2">Funnel</span><i></i><span data-s="3">Molecule</span>
        <em id="morphv">0.00</em>
      </div>
      <div class="scrollcue mono" id="cue" aria-hidden="true">Scroll <span></span></div>
    </div>
  </section>

  <section class="six" aria-labelledby="sixh">
    <p class="eyebrow mono">The index is the interface</p>
    <h2 id="sixh" class="sr">Six pipeline stages</h2>
    <ol class="sixlist">
      ${STAGES.map(([w, href, d], i) => `<li><a href="${href}" data-cursor="ENTER ${w.toUpperCase()}" class="sixrow"><span class="num mono">${pad2(i + 1)}</span><span class="word">${w}</span><span class="desc">${d}</span><span class="go mono" aria-hidden="true">enter</span></a></li>`).join('')}
    </ol>
  </section>

  <section class="limits" aria-labelledby="limh">
    <div class="limits-in">
      <p class="eyebrow mono">Read the limits first</p>
      <h2 id="limh" class="giant sm">What the numbers<br>do and do not say</h2>
      <div class="lim-grid">
        ${targets.map((t) => `<div class="lim"><p class="mono tg">${esc(t.disease)}</p><p class="big">${t.model.spearman.toFixed(2)}</p><p class="mono sub">Spearman, 95 % CI ${t.model.spearman_ci.map((x) => x.toFixed(2)).join(' to ')}</p><p class="mono sub">RMSE ${t.model.rmse.toFixed(2)} vs nearest-neighbour ${t.model.rmse_nearest_neighbour_baseline.toFixed(2)}${t.model.beats_nearest_neighbour ? '' : ' (not clearly better)'}</p></div>`).join('')}
      </div>
      <p class="prose">Scaffold-grouped validation on measured ChEMBL data. For ${targets.filter((t) => !t.model.beats_nearest_neighbour).length} of ${targets.length} targets the model is flagged as not beating a nearest-neighbour lookup. A predicted potency is an estimate with an interval. It is not evidence of efficacy, and a compound not found in ChEMBL or PubChem is not thereby proven new.</p>
      <a class="btn big mag" href="#/discover" data-cursor="START REPLAY">Start a replay of a real run</a>
    </div>
  </section>
  <footer class="foot mono"><span>AffinityLens concept 5 / experimental</span><span>${esc(window.AL_DATA.note)}</span></footer>`;

  // ---------- layout: fit hero type to the width ----------
  const l1 = $('#l1'), l2 = $('#l2');
  const layout = () => {
    const w = $('#hero').clientWidth - (innerWidth < 760 ? 24 : 44);
    if (w < 100) return;
    fit(l1, w); l2.style.fontSize = (parseFloat(l1.style.fontSize) * 0.7).toFixed(2) + 'px';
  };
  layout();
  document.fonts?.load('100px Anton').then(layout, () => {});
  document.fonts?.addEventListener?.('loadingdone', layout);
  addEventListener('resize', layout);

  // ---------- WebGL story ----------
  const conf = cand.conformer;
  const mod = createStory({ ca: st.ca, conf: conf.confs[0], mol: { atoms: conf.atoms, bonds: conf.bonds } });
  const ok = !!mount(mod);
  const story = $('#story');
  const chaps = $$('.chap', root), spans = $$('.readout span', root), mv = $('#morphv'), cue = $('#cue'), hero = $('#hero');
  const io = new IntersectionObserver(([e]) => { setVisible(e.isIntersecting); }, { rootMargin: '10% 0px' });
  io.observe(story);
  if (!ok) story.classList.add('nogl');

  const update = () => {
    const r = story.getBoundingClientRect();
    const p = clamp(-r.top / (r.height - innerHeight));
    const m = morphAt(p);
    mod.setMorph(m);
    if (innerWidth > 900) { const O = [0, 2.5, -2.5, 2.5], i = Math.min(2, Math.floor(m)); mod.setOffset(lerp(O[i], O[i + 1], m - i)); } else mod.setOffset(0);
    mv.textContent = m.toFixed(2);
    spans.forEach((s, i) => s.classList.toggle('on', Math.abs(m - i) < 0.5));
    chaps.forEach((c, i) => {
      const b = bump(p, WIN[i]);
      c.style.opacity = b; c.style.transform = `translateY(${(1 - b) * 40}px)`; c.style.visibility = b > 0.01 ? 'visible' : 'hidden';
      c.style.pointerEvents = b > 0.6 ? 'auto' : 'none';
    });
    const hb = 1 - clamp(p / 0.12);
    hero.style.opacity = hb; hero.style.transform = `translateY(${(1 - hb) * -60}px)`; hero.style.visibility = hb > 0.01 ? 'visible' : 'hidden';
    cue.style.opacity = clamp(1 - p * 14);
    mod.setMouse(ptr.nx, ptr.ny);
  };
  const off = hub(update);
  update();
  const onScroll = () => update();
  addEventListener('scroll', onScroll, { passive: true });
  addEventListener('resize', onScroll);

  return {
    unmount() { off(); io.disconnect(); removeEventListener('scroll', onScroll); removeEventListener('resize', onScroll); removeEventListener('resize', layout); document.fonts?.removeEventListener?.('loadingdone', layout); },
  };
}
