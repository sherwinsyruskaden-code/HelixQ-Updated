import { D, T, f1, f2, nf, esc, molSVG, dumbbell, dumbbellLegend, strip, validationChart, NOVELTY } from "./charts.js";
import { state, saveSel, setTarget, $, $$, arrow, download } from "./core.js";
import { api, reloadData } from "./live.js";
import { provenancePanel } from "./reliability.js";
import { fitMols } from "./core.js";

const csvCell = (v) => { const s = Array.isArray(v) ? v.join("; ") : String(v ?? ""); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
export function exportData(t, kind, list = null) {
  if (!list) {  // the saved shortlist: the server writes it, with every field
    const a = document.createElement("a");
    a.href = `/api/runs/${t.run}/export.${kind}`; a.download = ""; document.body.appendChild(a); a.click(); a.remove();
    return;
  }
  // a selection made with the optimiser exists only in the browser, so it is written here
  const cols = ["rank", "id", "smiles", "pred", "low", "high", "spread", "in_domain", "nearest_training_similarity", "score", "novelty", "novelty_matches", "feasibility", "warnings", "sa", "qed", "mw", "logp", "tpsa", "method", "nearest_shortlisted_similarity", "why"];
  const base = `affinitylens_${t.key}_custom`;
  if (kind === "csv") {
    const head = ["target", "unit", ...cols].join(",");
    const rows = list.map((c) => [t.key, t.unit, ...cols.map((k) => c[k])].map(csvCell).join(","));
    download(base + ".csv", [head, ...rows].join("\n"), "text/csv");
  } else {
    const obj = { source: "AffinityLens optimiser re-run", run: t.run, target: { key: t.key, name: t.name, accession: t.accession, chembl: t.chembl }, unit: t.unit, note: "Predicted values are model estimates with a 90% interval; conformers are computed shapes, not binding poses.", support: t.support, model: t.model, candidates: list.map(({ svg, conformer, ...c }) => c) };
    download(base + ".json", JSON.stringify(obj, null, 2), "application/json");
  }
}
const warn = (c) => (c.why.match(/Structural warnings: ([^.]*(?:\.[0-9][^.]*)*)\./) || [])[1];

export function results(t) {
  const m = t.model;
  const html = `
<section data-toc="Summary" id="summary">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Results</span><span>${esc(t.disease)} &middot; run ${esc(t.run)}</span></div>
  <div class="tabs" role="group" aria-label="Choose a target">${D.targets.map((x, i) => `<button type="button" data-k="${x.key}" aria-pressed="${x.key === t.key}"><i>${"abcdefgh"[i]}</i>${esc(x.disease)}</button>`).join("")}</div>
  <div class="g">
    <div style="grid-column:1/9"><h1 class="dh split" style="font-size:clamp(2.8rem,6.8vw,6.8rem)">${esc(t.name.replace(/\s*\(.*$/, ""))}: <em>ten entries.</em></h1>
      <p class="stand rv" data-io style="margin-top:20px">Predicted ${t.unit} for each shortlisted candidate, set against the median of the compounds measured so far (${t.evidence.median_pact}). Every estimate carries its 90&nbsp;% interval.</p></div>
    <aside class="margin rv" data-io style="grid-column:10/-1;align-self:end"><p><span class="n">1</span><b>Model quality.</b> Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}], RMSE ${f2(m.rmse)}. ${m.beats_nearest_neighbour ? "Better than" : "Not better than"} a nearest-neighbour baseline (RMSE ${f2(m.rmse_nearest_neighbour_baseline)}).</p><p><span class="n">2</span>Estimates are for binding strength against this one protein. They are not evidence of efficacy.</p></aside>
  </div>
  <p class="msg ${t.support.tier === 'validated' ? 'ok' : 'bad'}" style="margin-top:22px"><b>${esc(t.support.label)}.</b> ${esc(t.support.summary)} ${t.support.checks.filter((c) => c.warn).map((c) => esc(c.detail)).join(" ")}</p>
  ${provenancePanel(t.support, t.unit)}
  ${coverage(t)}
  <div class="exportbar rv" data-io style="margin-top:22px"><button class="btn btn--sm" id="expCsv" type="button">Download CSV</button><button class="btn btn--sm btn--ghost" id="expJson" type="button">Download JSON</button><a class="btn btn--sm btn--ghost" href="#/methods/guide">How to read these results</a></div>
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

<section class="sec" data-toc="Shortlist optimiser" id="optimiser" style="padding-top:clamp(40px,6vw,80px)">
  <div class="runhead"><span><b>&sect;&thinsp;4</b>&nbsp; Shortlist optimiser</span><span>QUBO</span></div>
  <h2 class="h2 split">How varied should <em>the list be?</em></h2>
  <p class="stand">Prediction, ranking and selection are separate steps. The model predicts, a score ranks, and then an optimiser (a QUBO, solved exactly) picks a set that avoids near-duplicates. Its benefit is a more varied list; it does not raise predicted potency. Change the weights and run it again on the same ${t.selection.pool || ""} candidates.</p>
  <div class="opt g">
    <div style="grid-column:1/6" id="optCtl">
      ${[["k", "Shortlist size", 3, 20, 1, "How many compounds are chosen."], ["kappa", "Uncertainty weight", 0, 3, 0.1, "Before the optimiser runs, each score is the predicted value minus this number times the disagreement between the five models. Higher values favour compounds the models agree on. It does not affect the similarity penalty."], ["lam", "Similarity penalty", 0, 4, 0.1, "How strongly two similar compounds are penalised for being chosen together. Zero gives the plain top scores."], ["tau", "Similarity threshold", 0.1, 0.8, 0.05, "Pairs less similar than this are not penalised."]].map(([id, lab, lo, hi, st, hint]) => `<label class="sl"><span>${lab}</span><output id="o_${id}" class="num"></output><input type="range" id="s_${id}" min="${lo}" max="${hi}" step="${st}"><small class="hint">${hint}</small></label>`).join("")}
      <div class="exportbar" style="margin-top:14px"><button class="btn" id="optGo" type="button">Run the optimiser ${arrow}</button><button class="btn btn--ghost btn--sm" id="optReset" type="button">Reset to the saved weights</button></div>
      <p class="msg" id="optMsg" role="status"></p>
    </div>
    <div style="grid-column:7/-1" id="optOut" aria-live="polite"></div>
  </div>
</section>
<div class="dock" id="dock" role="region" aria-label="Comparison"><span id="dockTxt"></span><a class="btn btn--sm" id="dockGo" href="#">Compare ${arrow}</a><button class="x" id="dockClr" type="button">Clear</button></div>`;

  function mount(root) {
    $$(".tabs button", root).forEach((b) => b.addEventListener("click", () => { location.hash = `#/results/${b.dataset.k}`; }));
    for (const b of $$(".recheck", root)) {
      b.addEventListener("click", async () => {
        const msg = $("#covMsg", root), all = $$(".recheck", root);
        all.forEach((x) => { x.disabled = true; });
        msg.className = "msg";
        msg.textContent = "Searching ChEMBL and PubChem. This can take a couple of minutes.";
        try {
          const r = await api(`/api/runs/${t.run}/recheck-novelty`, { mode: b.dataset.mode, limit: 60 });
          msg.textContent = `Asked about ${r.asked}, answered ${r.answered}, ${r.changed} changed. Reloading.`;
          await reloadData();
          location.reload();
        } catch (e) {
          msg.className = "msg bad";
          msg.textContent = e.message;
          all.forEach((x) => { x.disabled = false; });
        }
      });
    }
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
    // optimiser
    const cfg0 = (t.selection && t.selection.config) || { k: 10, kappa: 1, lam: 1, tau: 0.4 };
    const sliders = ["k", "kappa", "lam", "tau"];
    const setCtl = (c) => sliders.forEach((k) => { $("#s_" + k, root).value = c[k]; $("#o_" + k, root).textContent = c[k]; });
    sliders.forEach((k) => $("#s_" + k, root).addEventListener("input", (e) => { $("#o_" + k, root).textContent = e.target.value; }));
    setCtl(cfg0);
    $("#optReset", root).addEventListener("click", () => setCtl(cfg0));
    let lastSel = null;
    $("#optGo", root).addEventListener("click", async () => {
      const b = $("#optGo", root), m = $("#optMsg", root);
      b.disabled = true; m.className = "msg"; m.textContent = "Running the optimiser…";
      try {
        const r = await api(`/api/runs/${t.run}/rerank`, { k: +$("#s_k", root).value, kappa: +$("#s_kappa", root).value, lam: +$("#s_lam", root).value, tau: +$("#s_tau", root).value });
        lastSel = r.candidates;
        const saved = new Set(t.candidates.map((c) => c.id)), now = new Set(r.candidates.map((c) => c.id));
        const kept = [...now].filter((i) => saved.has(i)).length;
        const meanP = r.candidates.reduce((a, c) => a + c.pred, 0) / Math.max(1, r.candidates.length);
        m.textContent = "";
        $("#optOut", root).innerHTML = `<p class="k" style="margin:0 0 8px">Result</p><p>${r.candidates.length} chosen from ${r.pool} potentially novel candidates. Solver: ${esc(r.solver || "none")}${r.proved_optimal ? ", proved optimal" : ""}. Mean predicted ${t.unit} ${f2(meanP)}. ${kept} of ${r.candidates.length} are also in the saved shortlist.</p>
          <div class="optgrid">${r.candidates.map((c) => `<figure class="optc"><div class="mol mol--bg">${molSVG(c.svg)}</div><figcaption><b>${c.rank}. ${c.id}</b><span class="num">${f1(c.pred)} [${f1(c.low)}, ${f1(c.high)}]</span>${saved.has(c.id) ? "" : `<em>new</em>`}</figcaption></figure>`).join("")}</div>
          <div style="overflow-x:auto"><table class="dtable"><thead><tr><th scope="col" style="border-top:2px solid var(--ink)">Method</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Objective</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Mean ${t.unit}</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Mean similarity</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Near-duplicate pairs</th></tr></thead><tbody>${r.comparison.map((x) => `<tr><th scope="row" style="width:auto">${esc(x.selector.replace(/_/g, " "))}${x.proved_optimal ? " (optimal)" : ""}</th><td class="num">${f2(x.objective)}</td><td class="num">${f2(x.mean_predicted)}</td><td class="num">${f2(x.mean_pairwise_similarity)}</td><td class="num">${x.n_redundant_pairs}</td></tr>`).join("")}</tbody></table></div>
          <p class="exportbar" style="margin-top:14px"><button class="btn btn--sm btn--ghost" id="optCsv" type="button">Download this selection as CSV</button></p>`;
        fitMols($("#optOut", root));
        $("#optCsv", root).addEventListener("click", () => exportData(t, "csv", lastSel));
      } catch (e) { m.className = "msg bad"; m.textContent = e.message; }
      b.disabled = false;
    });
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

/** What the novelty search covered, and the buttons to finish it. */
function coverage(t) {
  const st = (t.stages || []).find((x) => /novelty/i.test(x.stage));
  if (!st || !st.counts) return "";
  if (st.checked == null) return `<p class="hint" style="margin-top:22px"><b>Novelty search coverage.</b> This run was made before coverage was recorded. Run discovery again to see how many candidates were searched.</p>`;
  const n = (k) => st.counts[k] || 0, unchecked = st.not_checked || 0, failed = n("insufficient_evidence");
  const known = n("known_drug") + n("exact_known") + n("equivalent_known");
  return `<div class="reli" style="margin-top:22px"><p><b>Novelty search coverage.</b> ${st.checked} of ${st.checked + unchecked} generated candidates were searched in ChEMBL and PubChem: ${n("potentially_novel")} not found, ${known} already known, ${failed} could not be searched because a database did not answer. ${unchecked} were never sent and are not treated as novel.</p>
    <p class="hint">Not being found is weaker than being new: the databases cover only part of chemical space, and a structure can be absent yet obvious to a chemist.</p>
    <p>${failed ? `<button class="btn btn--sm recheck" data-mode="retry" type="button">Retry ${failed} failed lookups</button> ` : ""}${unchecked ? `<button class="btn btn--sm btn--ghost recheck" data-mode="more" type="button">Search 60 more candidates</button>` : ""}</p>
    <p class="msg" id="covMsg" role="status"></p></div>`;
}
