import { D, T, f2, nf, esc, validationChart, validationLegend, funnelNodes } from "./charts.js";
import { $, $$, arrow } from "./core.js";
import { api } from "./live.js";

const tbl = (t) => `<h4 style="margin:26px 0 8px">${esc(t.title)}</h4><div style="overflow-x:auto"><table class="dtable bt"><thead><tr>${t.header.map((h) => `<th scope="col">${esc(h)}</th>`).join("")}</tr></thead><tbody>${t.rows.map((r) => `<tr>${r.map((c, i) => (i ? `<td>${esc(c)}</td>` : `<th scope="row">${esc(c)}</th>`)).join("")}</tr>`).join("")}</tbody></table></div>`;

const SECTIONS = [
  ["guide", "How to read a result", false],
  ["qubo", "QUBO optimiser", false],
  ["evaluation", "Model evaluation", false],
  ["datasets", "Datasets", false],
  ["uncertainty", "Uncertainty", false],
  ["validation", "Discovery model validation", false],
  ["benchmarks", "Davis and KIBA research benchmarks", false],
  ["limits", "Methods and limits", false],
];

export function methods(slug) {
  const sel = D.targets[0].stages.find((s) => s.stage.startsWith("Rank")).config;
  const body = {
    guide: `<dl class="glossary">
      <dt>Where the candidates come from</dt><dd>They are generated, not found. Known active compounds for the target are edited by small chemical changes (swap a group, move an atom, add a fluorine) and recombined from fragments (BRICS). Every structure is standardised, checked for valid chemistry and removed if it repeats. They are candidates to consider, not discoveries.</dd>
      <dt>What the model predicts</dt><dd>One XGBoost model per target, an ensemble of five, learned from compounds whose activity was measured in laboratory assays recorded in ChEMBL. It predicts a number for a new structure: how strongly it is expected to bind or inhibit this one protein.</dd>
      <dt>Fingerprints and RDKit</dt><dd>RDKit is open-source chemistry software. It turns each structure into a 2048-position fingerprint that records which small substructures are present, plus nine descriptors such as weight and polarity. The model sees only these numbers. Similarity between two molecules is the overlap of their fingerprints (Tanimoto, 0 to 1).</dd>
      <dt>Units and what is measured</dt><dd>pIC50, pKi and similar values are the negative base-10 logarithm of the concentration needed for an effect. One unit higher means ten times more potent. Values on this site are predictions unless a card says &ldquo;measured&rdquo;. Each candidate page shows the closest compound that was measured, so you can compare.</dd>
      <dt>Uncertainty</dt><dd>Each prediction has a 90&nbsp;% interval. On compounds held out during validation, about 90&nbsp;% of true values fell inside intervals of this kind. That is an average over many compounds, not a promise about one. Molecules unlike the training data get wider intervals and a warning, and the average coverage there is lower.</dd>
      <dt>The shortlist optimiser</dt><dd>Picking the ten highest scores tends to return ten near-copies. The optimiser instead maximises total score minus a penalty for similar pairs, written as a QUBO and solved exactly on an ordinary computer (mixed-integer programming). It is classical optimisation. No quantum computer is used and no quantum advantage is claimed.</dd>
      <dt>What the novelty check shows</dt><dd>&ldquo;Potentially novel&rdquo; means an exact structure search in ChEMBL and PubChem found nothing. It does not mean patentable, never made, or inventive, because the databases hold only part of chemistry. A search that failed is reported as such and is never counted as novel.</dd>
      <dt>Why predicted activity is not a drug</dt><dd>A prediction concerns binding strength to one protein. Whether a compound is absorbed, reaches the target, avoids other proteins, is safe and can be made is not predicted here. Only laboratory experiments can establish activity.</dd></dl>`,
    validation: `<div id="dval"><p>Loading the recorded validation.</p></div>`,
    benchmarks: `<div id="bench"><p>Loading the recorded results.</p></div>`,
    qubo: `<p>The final ten are chosen by an optimiser, not by sorting on predicted potency. It maximises the predicted potency of the chosen set and penalises pairs that are structurally similar, so that the shortlist stays varied. The same problem can be written as a QUBO and solved exactly or by annealing.</p>
      <table class="dtable"><tbody><tr><th>Shortlist size k</th><td>${sel.k}</td></tr><tr><th>Potency weight kappa</th><td>${sel.kappa}</td></tr><tr><th>Similarity penalty lambda</th><td>${sel.lam}</td></tr><tr><th>Similarity threshold tau</th><td>${sel.tau}</td></tr><tr><th>Penalty per structural warning</th><td>${sel.warn_penalty}</td></tr><tr><th>Applicability-domain penalty</th><td>${sel.ad_penalty}</td></tr><tr><th>Solver in the recorded runs</th><td>${esc(sel.solver)} (proved optimal in all four runs: ${D.targets.every((t) => t.stages.find((s) => s.stage.startsWith("Rank")).proved_optimal)})</td></tr></tbody></table>`,
    evaluation: `<p>Each model is checked on compounds whose scaffolds were held out of training. Intervals are 95&nbsp;%. Two baselines are reported alongside: predicting the training mean, and copying the nearest measured compound.</p><figure class="fig">${validationChart()}${validationLegend}</figure>`,
    datasets: `<p>Measured chemistry comes from ChEMBL (CC BY-SA 3.0), biochemical assays with exact values. Records for a different assay target, invalid structures and potential duplicates are removed before training.</p>
      <div style="overflow-x:auto"><table class="dtable"><thead><tr><th scope="col" style="border-top:2px solid var(--ink)">Target</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Records</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Used</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Duplicates removed</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Median</th></tr></thead><tbody>${D.targets.map((t) => `<tr><th scope="row" style="width:auto">${esc(t.name.replace(/\s*\(.*$/, ""))}<br><span style="font-weight:400;text-transform:none;letter-spacing:0">${t.chembl}</span></th><td>${nf(t.evidence.records)}</td><td>${nf(t.evidence.compounds)}</td><td>${nf(t.evidence.excluded_potential_duplicate)}</td><td>${t.evidence.median_pact} ${t.unit}</td></tr>`).join("")}</tbody></table></div>`,
    uncertainty: `<p>Every predicted potency is shown with a 90&nbsp;% prediction interval, and the spread between the five models. The interval is calibrated on held-out compounds and is wider for compounds unlike the training set. A narrow interval is not a guarantee: it only reflects how the model behaved on the compounds it was checked on. The evaluation is under Discovery model validation. Candidates that are structurally far from the measured compounds should be trusted least; each entry reports its similarity to the nearest measured compound.</p>`,
    limits: `<ol class="limits"><li><div><b>Potency is not efficacy.</b><span>Predictions concern binding strength to one protein only.</span></div></li><li><div><b>Candidates are not placed in the protein.</b><span>No docking or pose is claimed. The experimental structure shown is for the target with its own known ligand.</span></div></li><li><div><b>Conformers are computed.</b><span>MMFF94 shapes of isolated molecules.</span></div></li><li><div><b>&ldquo;Potentially novel&rdquo; is database-relative.</b><span>Not found in ChEMBL or PubChem; not proof of novelty.</span></div></li><li><div><b>Unvalidated targets.</b><span>Only the four demonstration targets have validated models in this preview.</span></div></li></ol>`,
  };
  const html = `
<section data-toc="Introduction" id="top">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Research and methods</span><span>Appendix</span></div>
  <div class="g"><div style="grid-column:1/10"><h1 class="dh split" style="font-size:clamp(3rem,7.4vw,7.4rem)"><span class="ln">Research</span> <span class="ln">and <em>methods.</em></span></h1></div>
    <p class="stand rv" data-io style="grid-column:1/9;margin-top:22px">The technical record behind the shortlist. Open an entry to read it; every table in Benchmarks is a recorded run from this repository.</p></div>
</section>
<section class="sec" id="record" style="padding-top:34px">
  ${SECTIONS.map(([id, title, pre], i) => `<details class="mx rv" data-io data-toc="${title}" id="mx-${id}"><summary><i>${i + 1}</i><b>${title}</b>${pre ? '<span class="preview">Design preview</span>' : "<span></span>"}</summary><div class="mx__body">${body[id]}</div></details>`).join("")}
  <p style="margin-top:40px"><a class="btn" href="#/discover">Back to the notebook ${arrow}</a></p>
</section>`;
  return {
    title: "Research and methods", html, folio: "Appendix", anchor: slug ? "mx-" + slug : null,
    mount(root) {
      api("/api/benchmarks").then((b) => {
        const dv = $("#dval", root), h = $("#bench", root);
        if (dv) {
          const f = (x, n = 2) => (x == null ? "n/a" : (+x).toFixed(n));
          const ci = (c) => (c ? `[${f(c[0])}, ${f(c[1])}]` : "");
          dv.innerHTML = `<p>These are the models that produce every shortlist in this application. Each target has its own model, trained only on that protein&rsquo;s measured compounds from ChEMBL. ${esc(b.discovery[0]?.architecture || "")} The protein sequence identifies the target and selects the model; it is not a model input.</p><p>${esc(b.discovery[0]?.validation || "")} Baselines: predicting the training mean, and copying the nearest measured compound. A difference interval below zero means the model has lower error.</p>` +
            `<div style="overflow-x:auto"><table class="dtable bt"><thead><tr><th scope="col">Target</th><th scope="col">Compounds</th><th scope="col">Assay and unit</th><th scope="col">Spearman [95 % CI]</th><th scope="col">RMSE [95 % CI]</th><th scope="col">Mean baseline RMSE</th><th scope="col">Nearest-compound RMSE</th><th scope="col">Model minus mean [CI]</th><th scope="col">Model minus nearest [CI]</th><th scope="col">Interval &plusmn; in domain</th><th scope="col">Interval &plusmn; out of domain</th><th scope="col">Held-out coverage</th><th scope="col">Status</th></tr></thead><tbody>${b.discovery.map((r) => `<tr><th scope="row">${esc(r.name)}</th><td>${r.n_compounds}</td><td>${esc(r.assay)}, ${esc(r.unit)}</td><td>${f(r.spearman)} ${ci(r.spearman_ci)}</td><td>${f(r.rmse)} ${ci(r.rmse_ci)}</td><td>${f(r.rmse_mean_baseline)}</td><td>${f(r.rmse_knn_baseline)}</td><td>${ci(r.vs_mean_ci)}</td><td>${ci(r.vs_knn_ci)}</td><td>${f(r.interval_half_width_in_domain ?? r.interval_half_width_90)}</td><td>${f(r.interval_half_width_out_of_domain ?? r.interval_half_width_90)}</td><td>${f(r.interval_coverage_domain_aware ?? r.interval_coverage_mean)}</td><td>${esc(r.status)}</td></tr>`).join("")}</tbody></table></div>` +
            `<p style="margin-top:18px">Limits: ${esc(b.discovery[0]?.limits || "")} The interval has one width for compounds that resemble the training set and a wider one for those that do not; it does not otherwise vary by compound. Held-out coverage is the share of held-out compounds inside the interval, averaged over folds. It is measured, not assumed to equal 90 %, and the out-of-domain group is small, so its coverage is less certain.</p>`;
        }
        if (h) {
          const m = b.research.qubo_meta || {};
          h.innerHTML = `<p><b>These are research models on a kinase benchmark. They are not the models that produce the discovery shortlists, and their numbers must not be compared with the table above.</b></p><p>Test results compare models on pairs the model never saw, split five ways: random pairs, unseen drugs, unseen scaffolds, unseen proteins and both unseen. Values are c_rmse for Davis and rmse for KIBA, with entity-bootstrap 95 % intervals. The optimiser study replays shortlist selection on ${m.n_proteins || 25} proteins with known measurements, using lambda ${m.lam}, tau ${m.tau}.</p>` + b.research.test_results.map(tbl).join("") + "<h3 style='margin-top:34px'>Shortlist optimiser study</h3>" + b.research.qubo.map(tbl).join("");
        }
      }).catch(() => { for (const id of ["#dval", "#bench"]) { const h = $(id, root); if (h) h.textContent = "The recorded results could not be loaded."; } });
      if (slug && $("#mx-" + slug, root)) $("#mx-" + slug, root).open = true;
      $$("details", root).forEach((d) => d.addEventListener("toggle", () => { /* no-op: native */ }));
      return () => {};
    },
  };
}
