import { D, T, f1, f2, nf, esc, molSVG, dumbbell, dumbbellLegend, strip, validationChart, NOVELTY } from "./charts.js";
import { state, saveSel, setTarget, $, $$, arrow, download } from "./core.js";

const csvCell = (v) => { const s = String(v ?? ""); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
export function exportData(t, kind, list = t.candidates) {
  const cols = ["rank", "id", "smiles", "pred", "low", "high", "spread", "novelty", "feasibility", "sa", "qed", "mw", "logp", "tpsa", "method", "nearest_training_similarity", "nearest_shortlisted_similarity", "why"];
  const base = `affinitylens_${t.key}`;
  if (kind === "csv") {
    const head = ["target", "unit", ...cols].join(",");
    const rows = list.map((c) => [t.key, t.unit, ...cols.map((k) => c[k])].map(csvCell).join(","));
    download(base + ".csv", [head, ...rows].join("\n"), "text/csv");
  } else {
    const obj = { source: "AffinityLens recorded run (design preview export)", run: t.run, target: { key: t.key, name: t.name, accession: t.accession, chembl: t.chembl }, unit: t.unit, note: "Predicted potency is a model estimate with a 90% interval; conformers are computed shapes, not binding poses.", model: t.model, candidates: list.map(({ svg, ...c }) => c) };
    download(base + ".json", JSON.stringify(obj, null, 2), "application/json");
  }
}
const warn = (c) => (c.why.match(/Structural warnings: ([^.]*(?:\.[0-9][^.]*)*)\./) || [])[1];

export function results(t) {
  const m = t.model;
  const html = `
<section data-toc="Summary" id="summary">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Results</span><span>${esc(t.disease)} &middot; run ${esc(t.run)}</span></div>
  <div class="tabs" role="group" aria-label="Choose a target">${D.targets.map((x, i) => `<button type="button" data-k="${x.key}" aria-pressed="${x.key === t.key}"><i>${"abcd"[i]}</i>${esc(x.disease)}</button>`).join("")}</div>
  <div class="g">
    <div style="grid-column:1/9"><h1 class="dh split" style="font-size:clamp(2.8rem,6.8vw,6.8rem)">${esc(t.name.replace(/\s*\(.*$/, ""))}: <em>ten entries.</em></h1>
      <p class="stand rv" data-io style="margin-top:20px">Predicted ${t.unit} for each shortlisted candidate, set against the median of the compounds measured so far (${t.evidence.median_pact}). Every estimate carries its 90&nbsp;% interval.</p></div>
    <aside class="margin rv" data-io style="grid-column:10/-1;align-self:end"><p><span class="n">1</span><b>Model quality.</b> Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}], RMSE ${f2(m.rmse)}. ${m.beats_nearest_neighbour ? "Better than" : "Not better than"} a nearest-neighbour baseline (RMSE ${f2(m.rmse_nearest_neighbour_baseline)}).</p><p><span class="n">2</span>Estimates are for binding strength against this one protein. They are not evidence of efficacy.</p></aside>
  </div>
  <div class="exportbar rv" data-io style="margin-top:22px"><button class="btn btn--sm" id="expCsv" type="button">Download CSV</button><button class="btn btn--sm btn--ghost" id="expJson" type="button">Download JSON</button></div>
</section>

<section class="sec" data-toc="All ten at a glance" id="glance" style="padding-top:clamp(40px,6vw,80px)">
  <div class="runhead"><span><b>&sect;&thinsp;2</b>&nbsp; At a glance</span><span>Fig. 1</span></div>
  <figure class="fig rv" data-io>${dumbbell(t)}${dumbbellLegend}<figcaption class="fig__cap"><b>Fig. 1</b><span>Model estimate (diamond) with its 90&nbsp;% prediction interval (bar) for the ${t.candidates.length} shortlisted candidates. Select a row to open the entry.</span></figcaption></figure>
</section>

<section class="sec" data-toc="The entries" id="entries" style="padding-top:clamp(40px,6vw,80px)">
  <div class="runhead"><span><b>&sect;&thinsp;3</b>&nbsp; Table of entries</span><span>Tick two to four to set them side by side</span></div>
  <ol class="toc">${t.candidates.map((c, i) => { const w = warn(c); return `
    <li class="entry rv" data-io style="--d:${Math.min(i, 3)}">
      <div class="entry__rank num">${c.rank}<small>of ${t.candidates.length}</small></div>
      <figure class="fig" style="margin:0"><a href="#/candidate/${c.id}" aria-label="Open entry ${c.id}"><div class="plateframe mol mol--bg" style="padding:4%">${molSVG(c.svg)}</div></a></figure>
      <div>
        <label class="pick"><input type="checkbox" data-id="${c.id}" ${state.sel.has(c.id) ? "checked" : ""}> Set side by side</label>
        <h3><a href="#/candidate/${c.id}">${c.id}</a></h3>
        <div class="pk num">${f1(c.pred)}<small>predicted ${t.unit}</small></div>
        <div class="iv num">90&nbsp;% interval ${f1(c.low)} to ${f1(c.high)}</div>
        ${strip(t, c, 320)}
        <div class="tags"><span class="tag tag--blue" title="Not found in the databases searched. Not proof of novelty.">Potentially novel</span><span class="tag tag--mute">Passed structure rules</span>${w ? `<span class="tag tag--red">Warning: ${esc(w)}</span>` : ""}</div>
      </div>
      <div><p class="k" style="margin:0 0 6px">Why it ranked</p><p class="why">${esc(c.why)}</p><p class="note" style="margin:0 0 12px">${esc(c.method)}. MW ${c.mw}, logP ${c.logp}, QED ${c.qed}.</p><a class="link" href="#/candidate/${c.id}">Read the entry</a></div>
    </li>`; }).join("")}</ol>
  <p class="note" style="margin-top:24px"><b>Reading the tags.</b> &ldquo;Potentially novel&rdquo; means the structure was not found in ChEMBL or PubChem, which is weaker than being new. &ldquo;Passed structure rules&rdquo; means no hard rejection; it is not a synthesis route.</p>
</section>
<div class="dock" id="dock" role="region" aria-label="Comparison"><span id="dockTxt"></span><a class="btn btn--sm" id="dockGo" href="#">Compare ${arrow}</a><button class="x" id="dockClr" type="button">Clear</button></div>`;

  function mount(root) {
    $$(".tabs button", root).forEach((b) => b.addEventListener("click", () => { location.hash = `#/results/${b.dataset.k}`; }));
    $("#expCsv", root).addEventListener("click", () => exportData(t, "csv"));
    $("#expJson", root).addEventListener("click", () => exportData(t, "json"));
    const mine = () => t.candidates.map((c) => c.id).filter((id) => state.sel.has(id));
    const upd = () => {
      const ids = mine(), dock = $("#dock", root);
      dock.classList.toggle("on", ids.length > 0);
      $("#dockTxt", root).textContent = ids.length < 2 ? `${ids.length} selected. Choose at least two to compare.` : `${ids.length} selected: ${ids.join(", ")}`;
      const go = $("#dockGo", root); go.setAttribute("aria-disabled", String(ids.length < 2)); go.href = ids.length < 2 ? "#" : `#/compare/${t.key}?ids=${ids.join(",")}`;
      $$(".pick input", root).forEach((i) => (i.disabled = !i.checked && ids.length >= 4));
    };
    $$(".pick input", root).forEach((i) => i.addEventListener("change", () => { i.checked ? state.sel.add(i.dataset.id) : state.sel.delete(i.dataset.id); saveSel(); upd(); }));
    $("#dockGo", root).addEventListener("click", (e) => { if (mine().length < 2) e.preventDefault(); });
    $("#dockClr", root).addEventListener("click", () => { mine().forEach((id) => state.sel.delete(id)); saveSel(); $$(".pick input", root).forEach((i) => (i.checked = false)); upd(); });
    upd();
    return () => {};
  }
  return { title: `Results · ${t.disease}`, html, mount, folio: `Results · ${t.disease}` };
}

export function compare(t, ids) {
  let list = ids.map((id) => t.candidates.find((c) => c.id === id)).filter(Boolean).slice(0, 4);
  if (list.length < 2) list = t.candidates.slice(0, 2);
  const rows = [["Predicted " + t.unit, (c) => f1(c.pred)], ["90 % interval", (c) => `${f1(c.low)} to ${f1(c.high)}`], ["Novelty", (c) => NOVELTY[c.novelty] + " (not found in databases searched)"], ["Feasibility", (c) => c.feasibility === "passed" ? "Passed structure rules" : c.feasibility], ["Molecular weight", (c) => c.mw], ["logP", (c) => c.logp], ["TPSA", (c) => c.tpsa], ["QED", (c) => c.qed], ["Synthetic accessibility (1 easy to 10 hard)", (c) => c.sa], ["Similarity to nearest measured compound", (c) => c.nearest_training_similarity], ["Similarity to nearest shortlisted", (c) => c.nearest_shortlisted_similarity], ["Generated by", (c) => esc(c.method)]];
  const html = `
<section data-toc="The spread" id="spread">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Side by side</span><span>${esc(t.disease)}</span></div>
  <div class="g"><div style="grid-column:1/10"><h1 class="dh split" style="font-size:clamp(2.8rem,6.8vw,6.8rem)">A <em>plate spread</em> of ${list.length}.</h1></div>
  <p class="stand rv" data-io style="grid-column:1/9;margin-top:18px">Structures are drawn to the same scale of page, not of molecule. Compare the intervals as well as the estimates: overlapping intervals mean the model cannot separate the candidates.</p></div>
  <div class="spread spread--${list.length} rv" data-io style="--cols:${list.length}">${list.map((c) => `<section aria-label="${c.id}"><p class="k" style="margin:0 0 6px">Rank ${c.rank}</p><h3><a href="#/candidate/${c.id}" style="text-decoration:none">${c.id}</a></h3><div class="plateframe mol mol--bg" style="padding:4%;margin:14px 0">${molSVG(c.svg)}</div>${strip(t, c, 300)}</section>`).join("")}</div>
</section>
<section class="sec" data-toc="Measured against each other" id="table">
  <div class="runhead"><span><b>&sect;&thinsp;2</b>&nbsp; Table</span><span>Model estimates, not measurements</span></div>
  <div style="overflow-x:auto" class="rv" data-io><table class="dtable"><thead><tr><th scope="col" style="border-top:2px solid var(--ink)"></th>${list.map((c) => `<th scope="col" style="width:auto;border-top:2px solid var(--ink);color:var(--ink)">${c.id}</th>`).join("")}</tr></thead><tbody>${rows.map(([l, f]) => `<tr><th scope="row">${l}</th>${list.map((c) => `<td>${f(c)}</td>`).join("")}</tr>`).join("")}</tbody></table></div>
  <figure class="fig rv" data-io style="margin-top:44px">${dumbbell(t, list, { rowH: 46 })}${dumbbellLegend}<figcaption class="fig__cap"><b>Fig. 2</b><span>The selected candidates on one axis. The dashed line is the median of the measured actives for this target.</span></figcaption></figure>
  <p style="margin-top:30px"><a class="btn btn--ghost" href="#/results/${t.key}">Back to the results</a> &nbsp; <button class="btn btn--sm" id="expSel" type="button">Download these ${list.length} as CSV</button></p>
</section>`;
  return { title: "Side by side", html, folio: "Plate spread", mount: (root) => { $("#expSel", root).addEventListener("click", () => exportData(t, "csv", list)); return () => {}; } };
}
