import { D, T, f1, f2, nf, esc, molSVG, drawMol, validationChart, validationLegend, dumbbell, dumbbellLegend, funnel, funnelNodes, strip, NOVELTY } from "./charts.js";
import { state, setTarget, $, $$, reduce, arrow, fitMols } from "./core.js";
import { mountPlate } from "./plate.js";
import { mountStory } from "./story.js";

const tabsHTML = (id) => `<div class="tabs" role="group" aria-label="Choose a demonstration target" data-tabs="${id}">${D.targets.map((t, i) => `<button type="button" data-k="${t.key}" aria-pressed="${t.key === state.target}"><i>${"abcd"[i]}</i>${esc(t.disease)}</button>`).join("")}</div>`;

export function home() {
  const sum = (f) => D.targets.reduce((a, t) => a + f(t), 0);
  const nTargets = D.targets.length, nCand = sum((t) => t.candidates.length), nMeas = sum((t) => t.model.n_compounds), nGen = sum((t) => t.stages.find((s) => s.stage.startsWith("Generate")).generated);
  const heroT = T("covid19_mpro"), hc = heroT.candidates[0];
  const noBeat = D.targets.filter((t) => !t.model.beats_nearest_neighbour).length;
  const s = T("covid19_mpro").structure;
  const html = `
<section class="hero" data-toc="Abstract" id="abstract">
  <div class="hero__top"><span>Vol. I &middot; No. 1 &mdash; Target in, ten candidates out</span><span>Four demonstration targets</span></div>
  <div class="g" style="align-items:start">
    <h1 class="dh split" style="grid-column:1/-1;grid-row:1;font-size:clamp(3.2rem,8.4vw,8.4rem);position:relative;z-index:1;pointer-events:none"><span class="ln">Ten candidates,</span><span class="ln">each with its</span><span class="ln"><em>error bars.</em></span></h1>
    <figure class="fig hero__fig rv" style="--d:3;grid-column:9/-1;grid-row:1/span 3;margin-top:calc(min(8.4vw,8.4rem)*.98);position:relative;z-index:2">
      <div class="plateframe mol mol--bg" id="heroMol">${molSVG(hc.svg)}</div>
      <div class="gauge">${strip(heroT, hc, 300)}</div>
      <figcaption class="fig__cap"><b>Fig. 1</b><span>${hc.id}, rank 1 for ${esc(heroT.disease)} (${esc(heroT.name.replace(/\s*\(.*$/, ""))}). Predicted ${heroT.unit} ${f1(hc.pred)}, 90&nbsp;% interval ${f1(hc.low)} to ${f1(hc.high)}. A computed structure, not a synthesised compound; the dashed line marks the median of the measured actives (${heroT.evidence.median_pact}).</span></figcaption>
    </figure>
    <div style="grid-column:1/7;grid-row:2;margin-top:clamp(18px,2.4vw,40px)" class="rv" data-io>
      <p class="stand drop">AffinityLens takes one target protein and returns up to ten varied, drug-like candidates. Each arrives with a predicted potency, the interval around it, and a plain record of how it got there.</p>
      <p style="font-size:1rem;color:var(--ink2)">It reads measured chemistry from ChEMBL, trains and checks a model for that one target, generates analogues, filters them, scores them, searches the public databases, and picks a spread of structures rather than ten near-copies.</p>
      <div class="hero__cta"><a class="btn" href="#/discover">Start a discovery run ${arrow}</a><a class="link" href="#/results/covid19_mpro">Read the sample results</a></div>
    </div>
    <aside class="margin rv" style="--d:2;grid-column:7/9;grid-row:2;margin-top:clamp(18px,2.4vw,40px)"><p><span class="n">1</span><b>Reading this page.</b> Every figure comes from a recorded run. Where an estimate appears, its interval is printed beside it.</p><p><span class="n">2</span><b>Design preview.</b> This is a static prototype: it replays real runs but cannot start a new one.</p></aside>
  </div>
  <div class="stats rv" data-io>
    <div><b class="num">${nTargets}</b><span>demonstration targets, each with its own validated model</span></div>
    <div><b class="num">${nCand}</b><span>shortlisted candidates across the four runs</span></div>
    <div><b class="num">${nf(nMeas)}</b><span>measured compounds used to train and check the models</span></div>
    <div><b class="num">${nf(nGen)}</b><span>candidate structures generated, then filtered down</span></div>
  </div>
</section>

<section class="story" id="story" data-toc="Pathogen to molecule" aria-label="Scroll story: from the pathogen to a candidate molecule">
  <div class="story__stick">
    <canvas aria-hidden="true"></canvas>
    <div class="story__text">
      <div class="runhead"><span>From pathogen to molecule</span><span>Scroll</span></div>
      <div class="story__steps">
        <div data-step class="on"><h2 class="h2">Start with <em>the pathogen.</em></h2><p>${esc(heroT.disease)} is caused by SARS-CoV-2. Its main protease cuts the viral polyprotein into working pieces, which makes it a drug target.</p><small>Virion drawn as a schematic for orientation. Not to scale, not experimental data.</small></div>
        <div data-step><h2 class="h2">Zoom to <em>one protein.</em></h2><p>The main protease, as measured by X-ray crystallography (PDB ${s.pdb_id}, ${s.resolution}&nbsp;&Aring;). Each line is the backbone of one chain of ${s.n_residues} residues.</p><small>Experimental structure, C-alpha trace.</small></div>
        <div data-step><h2 class="h2">Find <em>the pocket.</em></h2><p>Blue dots are the ${s.n_pocket_residues} residues lining the site where the crystallised inhibitor ${s.ligand_id} (red) sits. That site is what a candidate has to suit.</p><small>The red ligand belongs to the experiment. It is not a candidate.</small></div>
        <div data-step><h2 class="h2">End with <em>a molecule.</em></h2><p>${hc.id} is the top-ranked candidate: predicted ${heroT.unit} ${f1(hc.pred)}, 90&nbsp;% interval ${f1(hc.low)} to ${f1(hc.high)}.</p><small>A computed shape (${esc(hc.conformer.method)} conformer) of the isolated molecule, shown apart from the protein. Not docked, not a binding pose.</small></div>
      </div>
      <ol class="story__marks" aria-label="Story stages">
        <li><button type="button" data-mark class="on">Pathogen</button></li><li><button type="button" data-mark>Protein</button></li><li><button type="button" data-mark>Pocket</button></li><li><button type="button" data-mark>Molecule</button></li>
      </ol>
    </div>
    <div class="story__bar" aria-hidden="true"><i></i></div>
  </div>
</section>

<section class="sec" data-toc="The method" id="method">
  <div class="runhead"><span><b>&sect;&thinsp;2</b>&nbsp; The method</span><span>Fig. 2</span></div>
  <div class="g">
    <div style="grid-column:1/9">
      <h2 class="h2 split">From a protein name to a <em>short list</em>, in eight written steps.</h2>
      <p class="stand">The run is a funnel. Thousands of generated structures go in; ten leave, and the page records what was dropped, and why, at every stage.</p>
    </div>
    <aside class="margin rv" style="grid-column:10/-1;align-self:end"><p><span class="n">3</span>Candidates come from small edits to known actives (analogues) and from recombining fragments. Neither route is guided by a protein pose.</p></aside>
  </div>
  <div class="rv" style="margin-top:28px" data-io>${tabsHTML("funnel")}
    <figure class="fig"><div id="funnelHost" data-scrub="clip">${funnel(T(state.target))}</div>
      <figcaption class="fig__cap"><b>Fig. 2</b><span id="funnelCap"></span></figcaption></figure>
  </div>
</section>

<section class="sec" data-toc="How good is the model" id="evidence">
  <div class="runhead"><span><b>&sect;&thinsp;3</b>&nbsp; Evidence</span><span>Fig. 3</span></div>
  <div class="g">
    <div style="grid-column:1/8"><h2 class="h2 split">The model is checked <em>before</em> it is trusted.</h2></div>
    <div style="grid-column:1/6" class="rv" data-io>
      <p class="drop">For each target, compounds are held out in groups that share a scaffold, so the model is tested on chemistry it has not seen in training. We report rank correlation and error with 95&nbsp;% confidence intervals, and set them against two simple baselines.</p>
      <p>${noBeat === 3 ? "On three of the four targets" : `On ${noBeat} of the four targets`} the model does <em>not</em> beat a nearest-neighbour lookup. That is a finding, not a footnote: on those targets the ranking is useful but most of its skill comes from similarity to known compounds.</p>
    </div>
    <aside class="margin rv" style="grid-column:7/10;align-self:start;--d:2"><p><span class="n">4</span><b>Spearman</b> asks whether the model orders compounds correctly. <b>RMSE</b> is the typical size of the error, in log units of potency.</p></aside>
    <blockquote class="pull rv" style="grid-column:10/-1;align-self:start;margin-top:8px;--d:3">&ldquo;Where a simple baseline matches the model, we say so.&rdquo;<small>Editorial policy</small></blockquote>
  </div>
  <figure class="fig rv" style="margin-top:36px" data-io>${validationChart()}${validationLegend}
    <figcaption class="fig__cap"><b>Fig. 3</b><span>Per-target validation, scaffold-grouped. Left: Spearman correlation with its 95&nbsp;% interval. Right: RMSE with its interval; the cross is the error of always predicting the training mean, the diamond is the error of copying the most similar measured compound.</span></figcaption></figure>
</section>

<section class="sec" data-toc="Plate I: the target" id="plate-sec">
  <div class="runhead"><span><b>&sect;&thinsp;4</b>&nbsp; Plate I</span><span>Experimental structure ${s.pdb_id}</span></div>
  <div class="g">
    <div style="grid-column:1/6">
      <h2 class="h2 split">A target, <em>drawn from experiment.</em></h2>
      <p class="drop">The plate shows the C-alpha trace of the SARS-CoV-2 main protease as measured by X-ray crystallography (${s.resolution}&nbsp;&Aring; resolution), with the inhibitor that was crystallised in it. Pale dots are the ${s.n_pocket_residues} residues lining that ligand.</p>
      <p style="color:var(--ink2);font-size:.98rem">This is the target as it was observed. The candidates in this preview are <b>not</b> placed in it: AffinityLens predicts potency from measured chemistry, not from docking.</p>
    </div>
    <figure class="fig rv" style="grid-column:7/-1" data-io>
      <div class="plateframe" id="plate" tabindex="0" role="img" aria-label="Rotatable engraved plate of the C-alpha trace of the main protease with its crystallised ligand"></div>
      <figcaption class="fig__cap"><b>Plate I</b><span>${esc(s.title)}. PDB ${s.pdb_id}, chain ${s.chain}, ${esc(s.method.toLowerCase())}. ${s.ca.length} C-alpha positions shown (as exported, of ${s.n_residues} residues); ligand ${s.ligand_id} is the crystallised inhibitor, not a candidate. Drag to turn; scroll to rotate.</span></figcaption></figure>
  </div>
</section>

<section class="sec" data-toc="The shortlist" id="shortlist">
  <div class="runhead"><span><b>&sect;&thinsp;5</b>&nbsp; The shortlist</span><span>Fig. 4</span></div>
  <div class="g">
    <div style="grid-column:1/9"><h2 class="h2 split">Estimates that <em>show their width.</em></h2>
      <p class="stand">Ten candidates, each with the interval the model assigns it. A wide bar means the model is less sure; none of them is a measurement. Rank comes from an optimiser that trades potency against variety, so the estimates need not fall in strict order.</p></div>
  </div>
  <div class="rv" data-io style="margin-top:12px">${tabsHTML("short")}
    <figure class="fig"><div id="dumbHost" data-io>${dumbbell(T(state.target))}</div>${dumbbellLegend}
      <figcaption class="fig__cap"><b>Fig. 4</b><span id="dumbCap"></span></figcaption></figure>
    <div class="cands" id="candStrip"></div>
  </div>
</section>

<section class="sec" data-toc="What this does not say" id="limits">
  <div class="runhead"><span><b>&sect;&thinsp;6</b>&nbsp; Limits</span><span>Read before use</span></div>
  <div class="g"><div style="grid-column:1/6"><h2 class="h2 split">What this page <em>does not</em> claim.</h2></div>
  <ol class="limits rv" data-io style="grid-column:6/-1;margin-top:10px">
    <li><div><b>Predicted potency is not efficacy.</b><span>It is a model estimate of binding strength for one protein. It says nothing about safety, selectivity, absorption or whether a compound would work in a patient.</span></div></li>
    <li><div><b>&ldquo;Potentially novel&rdquo; is not &ldquo;new&rdquo;.</b><span>It means the structure was not found in the databases searched (ChEMBL, PubChem). Absence from a database is not proof that nobody has made it.</span></div></li>
    <li><div><b>3D shapes are computed, not observed.</b><span>A conformer is one low-energy shape of a candidate in isolation. It is not a binding pose and has not been confirmed experimentally.</span></div></li>
    <li><div><b>The model can be no better than its neighbours.</b><span>On most targets a nearest-neighbour baseline performs as well. Candidates far from the measured compounds deserve the least trust.</span></div></li>
  </ol></div>
</section>

<section class="sec cta" data-toc="Begin" id="begin">
  <div class="runhead" style="border-color:var(--paper);color:var(--paper)"><span><b>&sect;&thinsp;7</b>&nbsp; Begin</span><span style="color:#b9b09b">Replay of a real run</span></div>
  <h2 class="h2 split">Choose a target. <em>Watch the notebook write itself.</em></h2>
  <p style="max-width:34em">The discovery page replays a recorded run step by step with the real counts. Open any result to read the whole entry for a candidate.</p>
  <p><a class="btn" href="#/discover">Open the notebook ${arrow}</a></p>
</section>`;

  function mount(root) {
    const cl = [];
    // hero molecule draws itself on arrival
    const hm = $("#heroMol", root);
    if (reduce) drawMol(hm, 1);
    else { drawMol(hm, 0); const t0 = performance.now() + 450; const step = (n) => { const p = Math.min(1, Math.max(0, (n - t0) / 2600)); drawMol(hm, 1 - Math.pow(1 - p, 2.2)); if (p < 1) id = requestAnimationFrame(step); }; var id = requestAnimationFrame(step); cl.push(() => cancelAnimationFrame(id)); }
    cl.push(mountStory(root, s, hc));
    // plate
    const pl = mountPlate($("#plate", root), s);
    cl.push(() => pl.destroy());
    cl.push(((h) => { addEventListener("scroll", h, { passive: true }); return () => removeEventListener("scroll", h); })(() => { const r = $("#plate", root).getBoundingClientRect(); pl.setScroll(Math.min(1, Math.max(0, (innerHeight - r.top) / (innerHeight + r.height)))); }));
    // target tabs
    const redraw = () => {
      const t = T(state.target), nodes = funnelNodes(t);
      $("#funnelHost", root).innerHTML = funnel(t);
      $("#funnelHost", root).classList.remove("in"); void $("#funnelHost", root).offsetWidth; $("#funnelHost", root).classList.add("in");
      $("#funnelCap", root).innerHTML = `${esc(t.name)}: ${nf(nodes[0].n)} candidates made, ${nf(nodes[1].n)} unique and valid, ${nf(nodes[2].n)} passing the structure rules and scored, the top ${nodes[3].n} checked for novelty, ${nf(nodes[4].n)} potentially novel, ${nodes[5].n} selected. Ribbon widths are logarithmic; hatched ribbons are what was dropped. Counts from run <code>${esc(t.run)}</code>.`;
      $("#dumbHost", root).innerHTML = dumbbell(t);
      $("#dumbHost", root).classList.remove("in"); void $("#dumbHost", root).offsetWidth; $("#dumbHost", root).classList.add("in");
      $("#dumbCap", root).innerHTML = `${esc(t.name)}: predicted ${t.unit} with the 90&nbsp;% interval for each shortlisted candidate. Model quality for this target: Spearman ${f2(t.model.spearman)} [${f2(t.model.spearman_ci[0])}, ${f2(t.model.spearman_ci[1])}]; ${t.model.beats_nearest_neighbour ? "better than" : "not better than"} the nearest-neighbour baseline.`;
      $("#candStrip", root).innerHTML = t.candidates.slice(0, 5).map((c) => `<a href="#/candidate/${c.id}"><div class="mol">${molSVG(c.svg)}</div><b>${f1(c.pred)}</b><small>${c.id} &middot; ${f1(c.low)}&ndash;${f1(c.high)}</small></a>`).join("");
      $$("[data-tabs] button", root).forEach((b) => b.setAttribute("aria-pressed", String(b.dataset.k === state.target)));
      fitMols($("#candStrip", root));
    };
    $$("[data-tabs] button", root).forEach((b) => b.addEventListener("click", () => { setTarget(b.dataset.k); redraw(); }));
    redraw();
    return () => cl.forEach((f) => f());
  }
  return { title: "Index", html, mount, folio: "Index · Vol. I" };
}
