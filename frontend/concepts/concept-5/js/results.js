import { $, $$, esc, fmt, f1, f2, byKey, targets, state, setKey, setCompare, pad2, NOVELTY, noveltyShort, exportData, coarse, clamp } from './util.js';
import { mount, setVisible } from './gl.js';
import { createBloom } from './bloom.js';
import { ptr } from './fx.js';

export const intervalBar = (c, lo, hi) => {
  const x = (v) => ((v - lo) / (hi - lo)) * 100;
  return `<span class="ibar" role="img" aria-label="Predicted ${c.pred.toFixed(1)}, 90 % interval ${c.low.toFixed(1)} to ${c.high.toFixed(1)}"><i style="left:${x(c.low)}%;width:${x(c.high) - x(c.low)}%"></i><b style="left:${x(c.pred)}%"></b></span>`;
};

export function results(root, params) {
  const t = byKey(params.key) || byKey(state.key);
  setKey(t.key);
  const C = t.candidates;
  const lo = Math.floor(Math.min(...C.map((c) => c.low)) * 2) / 2, hi = Math.ceil(Math.max(...C.map((c) => c.high)) * 2) / 2;
  const m = t.model;
  let sel = state.compare.filter((id) => C.some((c) => c.id === id)).slice(0, 4);

  root.innerHTML = `
  <div class="res">
    <header class="res-head">
      <p class="eyebrow mono">06 / Choose / run ${esc(t.run)}</p>
      <h1 class="giant sm kin" aria-label="Shortlist">SHORT<br>LIST</h1>
      <div class="res-meta">
        <p class="res-t"><b>${esc(t.disease)}</b> / ${esc(t.name)}</p>
        <div class="tsw" role="group" aria-label="Switch target">${targets.map((x) => `<a href="#/results/${x.key}" class="chip ${x.key === t.key ? 'on' : ''}" ${x.key === t.key ? 'aria-current="true"' : ''} data-cursor="${esc(x.disease.toUpperCase())}">${esc(x.disease)}</a>`).join('')}</div>
        <p class="honest mono">Predicted ${esc(t.unit)} is a model estimate with a 90 % interval, not efficacy. Model on ${fmt(m.n_compounds)} measured compounds: Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}], RMSE ${f2(m.rmse)} versus ${f2(m.rmse_nearest_neighbour_baseline)} for a nearest-neighbour lookup${m.beats_nearest_neighbour ? '' : ', so it is not clearly better than simple look-up here'}. "Potentially novel" means not found in ChEMBL or PubChem.</p>
        <div class="exports">
          <button type="button" class="btn sm mag" id="x-csv" data-cursor="DOWNLOAD">Download CSV</button>
          <button type="button" class="btn sm mag" id="x-json" data-cursor="DOWNLOAD">Download JSON</button>
          <label class="mono chk"><input type="checkbox" id="x-sel"> selected only (<span id="x-n">0</span>)</label>
        </div>
      </div>
    </header>

    <p class="hint mono" id="hint">${coarse() ? 'Tap a row for its structure. Use Compare to add 2 to 4 candidates.' : 'Hover a row: its 2D structure and computed 3D shape bloom under the cursor. Drag the handle onto the scale, or press Compare.'}</p>

    <ol class="rank" id="rank">
      ${C.map((c) => `
      <li class="rrow" data-id="${esc(c.id)}">
        <a class="rnum" href="#/candidate/${esc(c.id)}" data-lens="OPEN ${esc(c.id)}" aria-label="Rank ${c.rank}, ${esc(c.id)}: open candidate"><span class="kin2">${pad2(c.rank)}</span></a>
        <div class="rinfo">
          <p class="rid mono">${esc(c.id)} <span>/ ${esc(c.method)}</span></p>
          <p class="rpred"><b>${c.pred.toFixed(1)}</b> <span class="mono">${esc(t.unit)} [${c.low.toFixed(1)} to ${c.high.toFixed(1)}] 90 % interval</span></p>
          ${intervalBar(c, lo, hi)}
          <p class="rchips mono"><span class="chip ${c.novelty === 'potentially_novel' ? 'good' : ''}">${esc(noveltyShort(c.novelty))}</span><span class="chip">${c.feasibility === 'passed' ? 'Structure rules passed' : esc(c.feasibility)}</span><span class="chip">MW ${c.mw}</span><span class="chip">QED ${c.qed}</span></p>
        </div>
        <div class="rthumb" aria-hidden="true">${c.svg}</div>
        <div class="ract">
          <button type="button" class="grip" aria-hidden="true" tabindex="-1" data-cursor="DRAG TO SCALE" title="Drag onto the scale">&#8942;&#8942;</button>
          <button type="button" class="cmp mag" aria-pressed="false" data-id="${esc(c.id)}" data-cursor="COMPARE">Compare</button>
        </div>
      </li>`).join('')}
    </ol>

    <section class="cmp-sec" id="cmp" aria-labelledby="cmph" hidden>
      <h2 id="cmph" class="giant sm">Compare</h2>
      <div id="cmp-body"></div>
    </section>
  </div>

  <aside class="scale" id="scale" aria-label="Comparison scale. Drop 2 to 4 candidates here.">
    <svg viewBox="0 0 320 90" class="beamsvg" aria-hidden="true">
      <polygon points="160,86 148,86 160,52 172,86" fill="currentColor"/>
      <g id="beam" style="transform-origin:160px 52px"><line x1="14" y1="52" x2="306" y2="52" stroke="currentColor" stroke-width="3"/></g>
    </svg>
    <div class="pans" id="pans"></div>
    <p class="mono sc-t" id="sc-t">Drop 2 to 4 candidates here</p>
    <div class="sc-a"><a class="btn sm mag" href="#cmp" id="sc-go" hidden data-cursor="COMPARE">Compare table</a><button type="button" id="sc-clear" class="linkish" hidden>Clear</button></div>
  </aside>`;

  // ---------- GL bloom ----------
  const bloom = createBloom();
  const glOk = !!mount(bloom);
  const card = $('#bloom2d');
  let hov = null;
  const fine = !coarse();
  const place = () => {
    const W = innerWidth, H = innerHeight, size = 250, cw = 270;
    let x = ptr.x + 34, y = ptr.y - 60;
    if (x + cw + 10 > W) x = ptr.x - 34 - cw;
    y = clamp(y, 70, H - size - 210);
    return { x, y, size, cw };
  };
  const move = () => {
    if (!hov) return;
    const p = place();
    card.style.transform = `translate(${p.x}px,${p.y}px)`;
    bloom.move(p.x + (270 - p.size) / 2, p.y + 190, p.size);
  };
  const show = (c) => {
    if (hov === c) return;
    hov = c;
    const p = place();
    card.innerHTML = `<div class="b2">${c.svg}</div><p class="mono bl">${esc(c.id)} / computed shape, not a binding pose</p>`;
    card.classList.add('on'); card.style.transform = `translate(${p.x}px,${p.y}px)`;
    if (glOk) { bloom.show(c, p.x + (270 - p.size) / 2, p.y + 190, p.size); }
  };
  const hide = () => { hov = null; card.classList.remove('on'); bloom.hide(); };
  if (fine) {
    const list = $('#rank');
    list.addEventListener('pointerover', (e) => { const r = e.target.closest('.rrow'); if (r) show(C.find((c) => c.id === r.dataset.id)); });
    list.addEventListener('pointerleave', hide);
    list.addEventListener('pointermove', move);
    list.addEventListener('focusin', (e) => { const r = e.target.closest('.rrow'); if (r) { const b = r.getBoundingClientRect(); ptr.x = b.left + 160; ptr.y = b.top + 60; show(C.find((c) => c.id === r.dataset.id)); move(); } });
    list.addEventListener('focusout', hide);
    addEventListener('scroll', () => hov && move(), { passive: true });
  } else {
    $$('.rrow', root).forEach((r) => r.addEventListener('click', (e) => { if (!e.target.closest('a,button')) r.classList.toggle('open'); }));
  }

  // ---------- compare + scale ----------
  const scale = $('#scale');
  const sync = () => {
    setCompare(sel);
    $$('.cmp', root).forEach((b) => { const on = sel.includes(b.dataset.id); b.setAttribute('aria-pressed', String(on)); b.textContent = on ? 'Selected' : 'Compare'; b.closest('.rrow').classList.toggle('picked', on); });
    $('#x-n').textContent = sel.length;
    const picked = sel.map((id) => C.find((c) => c.id === id)).sort((a, b) => a.pred - b.pred);
    $('#pans').innerHTML = picked.map((c) => `<span class="pan"><b>${pad2(c.rank)}</b><em class="mono">${c.pred.toFixed(1)}</em></span>`).join('');
    const tilt = picked.length > 1 ? clamp((picked[picked.length - 1].pred - picked[0].pred) * 7, -16, 16) : 0;
    $('#beam').style.transform = `rotate(${tilt}deg)`;
    $('#sc-t').textContent = sel.length < 2 ? `Drop 2 to 4 candidates here (${sel.length} so far)` : `${sel.length} on the scale. Heavier = higher predicted ${t.unit}; tilt ignores uncertainty.`;
    $('#sc-go').hidden = sel.length < 2; $('#sc-clear').hidden = !sel.length;
    scale.classList.toggle('has', sel.length > 0);
    renderCompare();
  };
  const toggle = (id) => {
    if (sel.includes(id)) sel = sel.filter((x) => x !== id);
    else if (sel.length >= 4) { $('#live').textContent = 'The scale holds at most 4 candidates.'; scale.animate([{ transform: 'translateX(-50%) translateX(-6px)' }, { transform: 'translateX(-50%) translateX(6px)' }, { transform: 'translateX(-50%)' }], { duration: 260 }); return; }
    else sel = [...sel, id];
    sync();
  };
  $$('.cmp', root).forEach((b) => b.addEventListener('click', () => toggle(b.dataset.id)));
  $('#sc-clear').addEventListener('click', () => { sel = []; sync(); });

  function renderCompare() {
    const sec = $('#cmp'); const P = sel.map((id) => C.find((c) => c.id === id));
    sec.hidden = P.length < 2;
    if (P.length < 2) return;
    const overlap = P.every((a) => P.every((b) => a.low <= b.high && b.low <= a.high));
    const row = (l, f) => `<tr><th scope="row">${l}</th>${P.map((c) => `<td>${f(c)}</td>`).join('')}</tr>`;
    $('#cmp-body').innerHTML = `
      <div class="cmp-struct">${P.map((c) => `<figure><div class="b2">${c.svg}</div><figcaption class="mono">${pad2(c.rank)} / ${esc(c.id)}</figcaption></figure>`).join('')}</div>
      <div class="cmp-int"><p class="mono lbl">Predicted ${esc(t.unit)} with 90 % interval, shared axis ${lo.toFixed(1)} to ${hi.toFixed(1)}</p>
        ${P.map((c) => `<div class="irow"><span class="mono">${pad2(c.rank)}</span>${intervalBar(c, lo, hi)}<span class="mono">${c.pred.toFixed(1)} [${c.low.toFixed(1)}, ${c.high.toFixed(1)}]</span></div>`).join('')}
        <p class="verdict">${overlap ? 'All intervals overlap. The model cannot separate these candidates on predicted potency; the ranking is not evidence that one is stronger.' : 'Some intervals do not overlap, but a prediction interval is still not a measurement.'}</p></div>
      <div class="tablewrap"><table class="cmp-t mono"><caption class="sr">Comparison of selected candidates</caption>
        <thead><tr><th></th>${P.map((c) => `<th scope="col">${esc(c.id)}</th>`).join('')}</tr></thead><tbody>
        ${row('Rank', (c) => c.rank)}${row('Predicted ' + esc(t.unit), (c) => c.pred.toFixed(1))}${row('90 % interval', (c) => `${c.low.toFixed(1)} to ${c.high.toFixed(1)}`)}${row('Ensemble spread', (c) => c.spread)}
        ${row('Novelty', (c) => esc(noveltyShort(c.novelty)))}${row('Feasibility', (c) => esc(c.feasibility))}${row('MW', (c) => c.mw)}${row('logP', (c) => c.logp)}${row('TPSA', (c) => c.tpsa)}${row('QED', (c) => c.qed)}${row('Synthetic accessibility', (c) => c.sa)}
        ${row('Nearest training similarity', (c) => c.nearest_training_similarity)}${row('Nearest shortlisted similarity', (c) => c.nearest_shortlisted_similarity)}${row('Origin', (c) => esc(c.method))}
        </tbody></table></div>`;
  }

  // drag-and-drop onto the scale (pointer events; the Compare button is the accessible route)
  const ghost = $('#drag-ghost');
  let drag = null;
  const onDown = (e) => {
    const g = e.target.closest('.grip'); if (!g || e.button !== 0) return;
    const id = g.closest('.rrow').dataset.id; const c = C.find((x) => x.id === id);
    drag = { id }; hide();
    ghost.textContent = `${pad2(c.rank)}  ${c.id}`; ghost.classList.add('on');
    scale.classList.add('target'); document.body.classList.add('dragging');
    g.setPointerCapture(e.pointerId); e.preventDefault(); onMoveD(e);
  };
  const onMoveD = (e) => {
    if (!drag) return;
    ghost.style.transform = `translate(${e.clientX + 14}px,${e.clientY + 14}px)`;
    const r = scale.getBoundingClientRect();
    scale.classList.toggle('over', e.clientX > r.left - 20 && e.clientX < r.right + 20 && e.clientY > r.top - 20 && e.clientY < r.bottom + 20);
  };
  const onUp = (e) => {
    if (!drag) return;
    const over = scale.classList.contains('over');
    ghost.classList.remove('on'); scale.classList.remove('target', 'over'); document.body.classList.remove('dragging');
    const id = drag.id; drag = null;
    if (over && !sel.includes(id)) toggle(id);
  };
  $('#rank').addEventListener('pointerdown', onDown);
  addEventListener('pointermove', onMoveD); addEventListener('pointerup', onUp); addEventListener('pointercancel', onUp);

  // exports (real files built in the browser)
  const list = () => ($('#x-sel').checked && sel.length ? sel.map((id) => C.find((c) => c.id === id)) : C);
  $('#x-csv').addEventListener('click', () => exportData(t, list(), 'csv'));
  $('#x-json').addEventListener('click', () => exportData(t, list(), 'json'));

  sync();
  return { unmount() { removeEventListener('pointermove', onMoveD); removeEventListener('pointerup', onUp); removeEventListener('pointercancel', onUp); card.classList.remove('on'); } };
}
