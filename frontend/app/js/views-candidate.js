import { D, T, f1, f2, nf, esc, molSVG, drawMol, dumbbell, dumbbellLegend, strip, NOVELTY } from "./charts.js";
import { state, $, $$, reduce, arrow, download, fitMols } from "./core.js";
import { mountPlate } from "./plate.js";
import { reliability } from "./reliability.js";
import { externalNote, mountExternalNote } from "./panels.js";

export function candidate(t, c) {
  const i = t.candidates.indexOf(c), prev = t.candidates[i - 1], next = t.candidates[i + 1];
  const m = t.model, cf = c.conformer, s = t.structure;
  const warn = (c.warnings && c.warnings.length ? c.warnings.join("; ") : null) || (c.why.match(/Structural warnings: ([^.]*(?:\.[0-9][^.]*)*)\./) || [])[1];
  const html = `
<section data-toc="Abstract" id="abs">
  <div class="runhead"><span><b>Entry ${c.rank}</b> of ${t.candidates.length} &middot; ${esc(t.disease)}</span><span><a href="#/results/${t.key}" style="text-decoration:none">&larr; Results</a></span></div>
  <div class="g">
    <div style="grid-column:1/-1"><p class="k" style="margin-bottom:10px">Candidate for ${esc(t.name.replace(/\s*\(.*$/, ""))}</p>
      <h1 class="dh art-h1 split"><span class="ln">${c.id}</span></h1></div>
    <div style="grid-column:1/9" class="rv" data-io>
      <p class="stand drop" style="margin-top:22px">Predicted ${t.unit} <b class="num" style="font-style:normal">${f1(c.pred)}</b>, with a 90&nbsp;% interval of ${f1(c.low)} to ${f1(c.high)}. This is a model estimate for binding to one protein; the compound has not been made or tested.</p>
    </div>
    <div style="grid-column:1/-1" class="byline rv" data-io><span>Method <b>${esc(c.method)}</b></span><span>Novelty <b>${NOVELTY[c.novelty]}</b></span><span>Structure rules <b>${c.feasibility === "passed" ? "Passed" : esc(c.feasibility)}</b></span>${warn ? `<span style="color:var(--red-d)">Warning <b style="color:var(--red-d)">${esc(warn)}</b></span>` : ""}</div>
  </div>
</section>

<section class="sec" data-toc="The figure" id="figure" style="padding-top:clamp(30px,4vw,56px)">
  <div class="g">
    <figure class="fig rv" data-io style="grid-column:1/10">
      <div class="plateframe viewer" id="viewer">
        <div class="mol2d mol mol--bg" id="mol2d" hidden >${molSVG(c.svg)}</div>
        <div class="vctl"><div class="seg" role="group" aria-label="View mode"><button type="button" data-mode="3d" aria-pressed="true">3D</button><button type="button" data-mode="2d" aria-pressed="false">2D</button></div>
          <div class="seg" id="confSeg" role="group" aria-label="Conformer">${cf.confs.map((_, k) => `<button type="button" data-c="${k}" aria-pressed="${k === 0}" title="Relative MMFF94 energy ${cf.rel_energy[k]}">Conformer ${k + 1}</button>`).join("")}</div>
          <div class="seg" id="camSeg" role="group" aria-label="Camera"><button type="button" data-a="rot" aria-pressed="true">Rotate</button><button type="button" data-a="in" aria-label="Zoom in">+</button><button type="button" data-a="out" aria-label="Zoom out">&minus;</button></div></div>
        <div class="vfoot"><span id="vScale"></span><span class="disclaim" id="vDisc"><b>Computed shape, not a binding pose.</b> ${esc(cf.method)} conformer of the isolated molecule; not confirmed by experiment.</span></div>
      </div>
      <figcaption class="fig__cap"><b>Plate II</b><span id="figCap"></span></figcaption>
    </figure>
    <aside class="margin rv" data-io style="grid-column:10/-1;align-self:start;--d:2">
      <p><span class="n">1</span><b>Reading the plate.</b> Heavy atoms only; hydrogens are omitted. Oxygen is red, nitrogen blue, carbon dark.</p>
      <p><span class="n">2</span><b>Conformers.</b> ${cf.confs.length} low-energy shapes were computed. Relative energies: ${cf.rel_energy.map((e, k) => `${k + 1}: ${e}`).join("; ")} (${esc(cf.method)}).</p>
      <p><span class="n">3</span>The viewer shows the molecule alone. It is not docked into any protein.</p>
    </aside>
  </div>
</section>

<section class="sec" data-toc="Predicted potency" id="potency">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Predicted potency</span><span>Fig. 1</span></div>
  <div class="g">
    <div style="grid-column:1/6"><h2 class="h2 split">${f1(c.pred)} <em>give or take</em> ${f1((c.high - c.low) / 2)}.</h2>
      <p>The model estimates a ${t.unit} of ${f1(c.pred)}. With 90&nbsp;% probability under the model the value lies between ${f1(c.low)} and ${f1(c.high)}. The median measured active for this target is ${t.evidence.median_pact}.</p>
      <p>The model spread exported with this prediction is ${c.spread} log units. The interval shown is the model's 90&nbsp;% prediction interval; the typical validation error for this target is RMSE ${f2(m.rmse)}.</p>
      ${externalNote()}
      <p style="color:var(--ink2)">The nearest compound in the training set has structural similarity ${c.nearest_training_similarity} to this candidate. The farther a candidate is from the measured chemistry, the less the estimate should be trusted.</p>
      ${reliability(c, t.unit)}</div>
    <figure class="fig rv" data-io style="grid-column:7/-1">${dumbbell(t, t.candidates, { w: 640, rowH: 30 })}${dumbbellLegend}<figcaption class="fig__cap"><b>Fig. 1</b><span>Entry ${c.rank} among the shortlist. All ten estimates and intervals for ${esc(t.name.replace(/\s*\(.*$/, ""))}.</span></figcaption></figure>
  </div>
</section>

<section class="sec" data-toc="Why it ranked" id="why">
  <div class="runhead"><span><b>&sect;&thinsp;2</b>&nbsp; Why it ranked</span><span>Transparent reasoning</span></div>
  <div class="g">
    <div style="grid-column:1/7"><p class="stand drop rv" data-io>${esc(c.why)}</p>
      <p class="rv" data-io style="color:var(--ink2)">The shortlist is chosen by an optimiser that trades predicted potency against similarity, so that the ten entries are different from each other. Its most similar neighbour among the shortlisted candidates scores ${c.nearest_shortlisted_similarity}.</p></div>
    <div style="grid-column:8/-1" class="rv" data-io><table class="dtable"><tbody>
      <tr><th>Predicted ${t.unit}</th><td class="hi">${f1(c.pred)}</td></tr>
      <tr><th>Molecular weight</th><td>${c.mw}</td></tr><tr><th>logP</th><td>${c.logp}</td></tr><tr><th>TPSA</th><td>${c.tpsa}</td></tr>
      <tr><th>QED (drug-likeness, 0 to 1)</th><td>${c.qed}</td></tr><tr><th>Synthetic accessibility (1 easy to 10 hard)</th><td>${c.sa}</td></tr>
      <tr><th>Similarity to nearest measured compound</th><td>${c.nearest_training_similarity}</td></tr><tr><th>Similarity to nearest shortlisted</th><td>${c.nearest_shortlisted_similarity}</td></tr>
      <tr><th>SMILES</th><td style="word-break:break-all;font-family:ui-monospace,Consolas,monospace;font-size:12px">${esc(c.smiles)}<br><button class="btn btn--sm btn--ghost" id="copySmiles" type="button" style="margin-top:8px">Copy SMILES</button></td></tr></tbody></table></div>
  </div>
</section>

<section class="sec" data-toc="Novelty and feasibility" id="novelty">
  <div class="runhead"><span><b>&sect;&thinsp;3</b>&nbsp; Novelty and feasibility</span><span>What was checked</span></div>
  <div class="g"><div style="grid-column:1/6"><h2 class="h2 split">Not found, <em>not proved new.</em></h2></div>
    <div style="grid-column:6/-1" class="rv" data-io>
      <p><span class="tag tag--blue">${NOVELTY[c.novelty]}</span> ${c.novelty === "potentially_novel" ? "The structure was not found in the databases below. A database search can only fail to find something; it cannot show that nobody has made it." : esc(NOVELTY[c.novelty]) + ". See the evidence below."}</p>
      <ul class="checks">${(c.novelty_evidence || []).map((e) => `<li><b>${esc(e.source)}</b>: ${e.result === "none" ? "no match" : e.result === "exact" ? "exact match" : e.result === "connectivity" ? "same skeleton (stereo or isotope variant)" : "could not be searched (" + esc(e.error || "error") + ")"}${e.url ? ` &middot; <a href="${esc(e.url)}" target="_blank" rel="noopener">${esc(e.id || "record")}</a>` : ""}</li>`).join("")}</ul>
      <p><span class="tag tag--mute">Passed structure rules</span> No hard rejection (synthetic accessibility score ${c.sa}, limit 6; no PAINS alert).${warn ? ` <span class="tag tag--red">Warning</span> The checker flagged: ${esc(warn)}.` : ""} A score is not a synthesis route.</p></div></div>
</section>

<section class="sec" data-toc="The target" id="target">
  <div class="runhead"><span><b>&sect;&thinsp;4</b>&nbsp; The target</span><span>${s ? "Plate III" : "No structure exported"}</span></div>
  ${s ? `<div class="g"><div style="grid-column:1/6"><h2 class="h2 split">The protein, <em>as measured.</em></h2>
      <p>The experimental structure ${s.pdb_id} of the target, with ${esc(s.ligand_id)}, the inhibitor that was crystallised in it. It is shown so that you can see what the target looks like; this candidate has <b>not</b> been placed in it.</p></div>
    <figure class="fig" style="grid-column:7/-1"><div class="plateframe" id="plate" tabindex="0" role="img" aria-label="Rotatable engraved plate of the target protein C-alpha trace"></div><figcaption class="fig__cap"><b>Plate III</b><span>${esc(s.title)}. PDB ${s.pdb_id}, ${esc(s.method.toLowerCase())}, ${s.resolution}&nbsp;&Aring;. Experimental structure of the target with its own known ligand; not a candidate pose.</span></figcaption></figure></div>`
    : `<div class="g"><div style="grid-column:1/7"><h2 class="h2">No structure <em>yet.</em></h2><p>An experimental structure of the target is not available for ${esc(t.name.replace(/\s*\(.*$/, ""))} yet.</p></div></div>`}
</section>

<section class="sec" data-toc="Limitations" id="limits">
  <div class="runhead"><span><b>&sect;&thinsp;5</b>&nbsp; Limitations</span><span>Read before use</span></div>
  <ol class="limits rv" data-io>
    <li><div><b>An estimate, not a result.</b><span>${t.unit} ${f1(c.pred)} is the model's estimate. The compound has not been synthesised or measured, and potency is not efficacy.</span></div></li>
    <li><div><b>Model quality for this target.</b><span>Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}]; RMSE ${f2(m.rmse)}. ${m.beats_nearest_neighbour ? "It beats a nearest-neighbour baseline." : "It does not beat a nearest-neighbour baseline, so this estimate leans on similarity to known compounds."}</span></div></li>
    <li><div><b>The 3D shape is computed.</b><span>A ${esc(cf.method)} conformer of the isolated molecule. It is not a binding pose and no interactions with the target are implied.</span></div></li>
    <li><div><b>Novelty is database-relative.</b><span>Absence from ChEMBL and PubChem does not establish that the structure is new.</span></div></li>
  </ol>
  <nav class="pager" aria-label="Neighbouring entries">${prev ? `<a href="#/candidate/${prev.id}"><span class="k">&larr; Previous page</span><b>${prev.id}</b></a>` : `<a href="#/results/${t.key}"><span class="k">&larr; Contents</span><b>All results</b></a>`}${next ? `<a href="#/candidate/${next.id}"><span class="k">Turn the page &rarr;</span><b>${next.id}</b></a>` : `<a href="#/results/${t.key}"><span class="k">End &rarr;</span><b>All results</b></a>`}</nav>
</section>`;

  function mount(root) {
    const cl = [];
    mountExternalNote(root, t);
    let viewer = null, mode = "3d", conf = 0, gone = false, ppa = 0;
    const host = $("#viewer", root), m2 = $("#mol2d", root), seg = $$("[data-mode]", root);
    const cap = () => ($("#figCap", root).innerHTML = mode === "3d" ? `Computed ${esc(cf.method)} conformer ${conf + 1} of ${cf.confs.length} for ${c.id}, drawn ball-and-stick from heavy-atom coordinates. A possible shape of the isolated molecule, not a docking or binding pose, and not an experimentally confirmed structure. Drag to turn.` : `Two-dimensional depiction of ${c.id} (RDKit). Bonds draw themselves on entry. Atoms: oxygen red, nitrogen blue.`);
    const setScale = () => { $("#vScale", root).innerHTML = mode === "3d" && ppa ? `<span class="scalebar" style="width:${(5 * ppa).toFixed(0)}px"></span>5 &Aring;` : ""; };
    async function show(md) {
      mode = md; seg.forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.mode === md)));
      m2.hidden = md !== "2d"; if (md === "2d") fitMols(m2); $("#confSeg", root).style.visibility = md === "3d" ? "" : "hidden"; $("#camSeg", root).style.visibility = md === "3d" ? "" : "hidden";
      $("#vDisc", root).hidden = md !== "3d";
      if (md === "2d") { drawMol(m2, reduce ? 1 : 0); if (!reduce) { const t0 = performance.now(); const f = (n) => { const p = Math.min(1, (n - t0) / 1600); drawMol(m2, p); if (p < 1 && mode === "2d" && !gone) requestAnimationFrame(f); }; requestAnimationFrame(f); } }
      if (md === "3d" && !viewer) {
        const mod = await import("./viewer.js"); if (gone) return;
        viewer = mod.mountViewer(host, cf, (p) => { ppa = p; setScale(); });
        const cv = host.querySelector("canvas"); cv.style.zIndex = 0; host.querySelectorAll(".vctl,.vfoot").forEach((e) => (e.style.zIndex = 2));
      }
      if (viewer) host.querySelector("canvas").style.display = md === "3d" ? "" : "none";
      setScale(); cap();
    }
    seg.forEach((b) => b.addEventListener("click", () => show(b.dataset.mode)));
    $$("#confSeg button", root).forEach((b) => b.addEventListener("click", () => { conf = +b.dataset.c; $$("#confSeg button", root).forEach((x) => x.setAttribute("aria-pressed", String(x === b))); viewer && viewer.setConf(conf); cap(); }));
    $$("#camSeg button", root).forEach((b) => b.addEventListener("click", () => {
      if (!viewer) return;
      if (b.dataset.a === "in") viewer.zoomBy(1.25); else if (b.dataset.a === "out") viewer.zoomBy(0.8);
      else { const on = viewer.toggleAuto(); b.setAttribute("aria-pressed", String(on)); b.textContent = on ? "Rotate" : "Rotation off"; }
    }));
    $("#copySmiles", root).addEventListener("click", async (e) => { try { await navigator.clipboard.writeText(c.smiles); e.target.textContent = "Copied"; } catch { e.target.textContent = "Copy not permitted"; } setTimeout(() => (e.target.textContent = "Copy SMILES"), 1600); });
    show("3d");
    if (s) { const pl = mountPlate($("#plate", root), s); cl.push(() => pl.destroy()); }
    return () => { gone = true; viewer && viewer.destroy(); cl.forEach((f) => f()); };
  }
  return { title: c.id, html, mount, folio: `${c.id} · Entry ${c.rank}` };
}
