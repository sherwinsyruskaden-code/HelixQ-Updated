import { D, T, f2, nf, esc, validationChart, validationLegend, funnelNodes } from "./charts.js";
import { $, $$, arrow } from "./core.js";
import { api } from "./live.js";

const tbl = (t) => `<h4 style="margin:26px 0 8px">${esc(t.title)}</h4><div style="overflow-x:auto"><table class="dtable bt"><thead><tr>${t.header.map((h) => `<th scope="col">${esc(h)}</th>`).join("")}</tr></thead><tbody>${t.rows.map((r) => `<tr>${r.map((c, i) => (i ? `<td>${esc(c)}</td>` : `<th scope="row">${esc(c)}</th>`)).join("")}</tr>`).join("")}</tbody></table></div>`;

const SECTIONS = [
  ["qubo", "QUBO optimiser", false],
  ["evaluation", "Model evaluation", false],
  ["datasets", "Datasets", false],
  ["uncertainty", "Uncertainty", false],
  ["benchmarks", "Benchmarks", false],
  ["limits", "Methods and limits", false],
];

export function methods(slug) {
  const sel = D.targets[0].stages.find((s) => s.stage.startsWith("Rank")).config;
  const body = {
    benchmarks: `<div id="bench"><p>Loading the recorded results.</p></div>`,
    qubo: `<p>The final ten are chosen by an optimiser, not by sorting on predicted potency. It maximises the predicted potency of the chosen set and penalises pairs that are structurally similar, so that the shortlist stays varied. The same problem can be written as a QUBO and solved exactly or by annealing.</p>
      <table class="dtable"><tbody><tr><th>Shortlist size k</th><td>${sel.k}</td></tr><tr><th>Potency weight kappa</th><td>${sel.kappa}</td></tr><tr><th>Similarity penalty lambda</th><td>${sel.lam}</td></tr><tr><th>Similarity threshold tau</th><td>${sel.tau}</td></tr><tr><th>Penalty per structural warning</th><td>${sel.warn_penalty}</td></tr><tr><th>Applicability-domain penalty</th><td>${sel.ad_penalty}</td></tr><tr><th>Solver in the recorded runs</th><td>${esc(sel.solver)} (proved optimal in all four runs: ${D.targets.every((t) => t.stages.find((s) => s.stage.startsWith("Rank")).proved_optimal)})</td></tr></tbody></table>`,
    evaluation: `<p>Each model is checked on compounds whose scaffolds were held out of training. Intervals are 95&nbsp;%. Two baselines are reported alongside: predicting the training mean, and copying the nearest measured compound.</p><figure class="fig">${validationChart()}${validationLegend}</figure>`,
    datasets: `<p>Measured chemistry comes from ChEMBL (CC BY-SA 3.0), biochemical assays with exact values. Records for a different assay target, invalid structures and potential duplicates are removed before training.</p>
      <div style="overflow-x:auto"><table class="dtable"><thead><tr><th scope="col" style="border-top:2px solid var(--ink)">Target</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Records</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Used</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Duplicates removed</th><th scope="col" style="border-top:2px solid var(--ink);width:auto">Median</th></tr></thead><tbody>${D.targets.map((t) => `<tr><th scope="row" style="width:auto">${esc(t.name.replace(/\s*\(.*$/, ""))}<br><span style="font-weight:400;text-transform:none;letter-spacing:0">${t.chembl}</span></th><td>${nf(t.evidence.records)}</td><td>${nf(t.evidence.compounds)}</td><td>${nf(t.evidence.excluded_potential_duplicate)}</td><td>${t.evidence.median_pact} ${t.unit}</td></tr>`).join("")}</tbody></table></div>`,
    uncertainty: `<p>Every predicted potency is shown with a 90&nbsp;% prediction interval. A narrow interval is not a guarantee: it only reflects how the model behaves on the compounds it was checked on. Candidates that are structurally far from the measured compounds should be trusted least; each entry reports its similarity to the nearest measured compound.</p>`,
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
        const h = $("#bench", root);
        if (!h) return;
        const m = b.qubo_meta || {};
        h.innerHTML = `<p>Test results compare models on pairs the model never saw, split five ways: random pairs, unseen drugs, unseen scaffolds, unseen proteins and both unseen. The optimiser study replays shortlist selection on ${m.n_proteins || 25} proteins with known measurements, using lambda ${m.lam}, tau ${m.tau}.</p>` + b.test_results.map(tbl).join("") + "<h3 style='margin-top:34px'>Shortlist optimiser study</h3>" + b.qubo.map(tbl).join("");
      }).catch(() => { const h = $("#bench", root); if (h) h.textContent = "The recorded results could not be loaded."; });
      if (slug && $("#mx-" + slug, root)) $("#mx-" + slug, root).open = true;
      $$("details", root).forEach((d) => d.addEventListener("toggle", () => { /* no-op: native */ }));
      return () => {};
    },
  };
}
