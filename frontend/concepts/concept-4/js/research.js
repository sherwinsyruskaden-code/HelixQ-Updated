import { D, $, $$, esc, fmt, int, pipe, blobRadius } from './util.js';

const PREVIEW = '<span class="chip lil">Design preview</span>';
export function mount(root, open) {
  const ev = D.targets.map((t) => `<tr><th scope="row">${esc(t.disease)}</th><td class="mono">${int(t.model.n_compounds)}</td><td class="mono">${fmt(t.model.spearman)} [${fmt(t.model.spearman_ci[0])}, ${fmt(t.model.spearman_ci[1])}]</td><td class="mono">${fmt(t.model.rmse)}</td><td class="mono">${fmt(t.model.rmse_nearest_neighbour_baseline)}</td><td>${t.model.beats_nearest_neighbour ? 'Yes' : 'No'}</td></tr>`).join('');
  const qubo = D.targets.map((t) => { const p = pipe(t), c = p.config; return `<tr><th scope="row">${esc(t.disease)}</th><td class="mono">${p.pool}</td><td class="mono">${c.k}</td><td class="mono">${c.kappa} / ${c.lam} / ${c.tau}</td><td class="mono">${c.warn_penalty} / ${c.ad_penalty}</td><td>${esc(p.solver)}${p.optimal ? ', proved optimal' : ''}</td></tr>`; }).join('');
  const ds = D.targets.map((t) => { const e = t.evidence; return `<tr><th scope="row">${esc(t.disease)}</th><td class="mono">${esc(t.chembl)}</td><td class="mono">${int(e.records)}</td><td class="mono">${int(e.compounds)}</td><td class="mono">${int(e.excluded_assay_not_for_target + e.excluded_potential_duplicate + e.excluded_invalid_smiles)}</td><td class="mono">${e.median_pact}</td></tr>`; }).join('');
  const items = [
    ['benchmarks', 'Benchmarks', `<p>${PREVIEW}</p><p>A public benchmark leaderboard is planned. No external benchmark numbers are shown in this preview, because none were exported with the data. What does exist is the per-target held-out evaluation under Model evaluation.</p>`],
    ['qubo', 'QUBO optimiser', `<p>The shortlist is chosen by a quadratic unconstrained binary optimisation: reward predicted potency, penalise similarity between chosen pairs, penalise warnings and out-of-domain compounds, and pick exactly k. These are the real settings of each run.</p><div class="tbl"><table><thead><tr><th>Target</th><th>Pool</th><th>k</th><th>kappa / lambda / tau</th><th>Warning / domain penalty</th><th>Solver</th></tr></thead><tbody>${qubo}</tbody></table></div>`],
    ['evaluation', 'Model evaluation', `<p>Scaffold-grouped evaluation: molecules sharing a core are never split between training and testing, which is harder than a random split. Brackets are confidence intervals for the metrics.</p><div class="tbl"><table><thead><tr><th>Target</th><th>Compounds</th><th>Spearman [CI]</th><th>RMSE</th><th>Nearest-neighbour RMSE</th><th>Beats it?</th></tr></thead><tbody>${ev}</tbody></table></div><p class="small">For three of the four targets the model does not beat the nearest-neighbour baseline. That is shown rather than hidden.</p>`],
    ['datasets', 'Datasets', `<p>Measured chemistry comes from ChEMBL (CC BY-SA 3.0): biochemical assays with exact values and a pChEMBL value. Novelty checks use ChEMBL and PubChem.</p><div class="tbl"><table><thead><tr><th>Target</th><th>ChEMBL id</th><th>Records</th><th>Compounds kept</th><th>Excluded (assay, duplicate, invalid)</th><th>Median pActivity</th></tr></thead><tbody>${ds}</tbody></table></div>`],
    ['uncertainty', 'Uncertainty', `<p>Each predicted potency carries a 90 % interval. Wide intervals are common here: the intervals in the stored runs span roughly 2 to 3 log units (a 100- to 1,700-fold range in concentration). Compounds far from the training chemistry are penalised in selection through the domain penalty. An interval is a model statement, not a measured error bar.</p>`],
    ['limits', 'Methods and limits', `<ul><li>Predicted potency is a model estimate, not efficacy or safety.</li><li>Conformers are computed shapes and not binding poses; no docking is shown.</li><li>Potentially novel means not found in the databases searched.</li><li>Experimental protein structures show the target with its own crystallised ligand.</li><li>This site is a static design preview: it replays stored runs and cannot run a model.</li></ul>`],
  ];
  root.innerHTML = `<div class="wrap research"><nav class="crumbs mono"><a href="#/">Home</a> / Research and methods</nav>
    <header><p class="eyebrow mono">Under the hood</p><h1>Research and methods</h1><p class="lede">The technical features behind a shortlist. Tables use the real stored runs; entries marked design preview describe planned features.</p></header>
    <ul class="r-list">${items.map(([k, l, body], n) => `<li class="r-item ${open === k ? 'open' : ''}" id="r-${k}" data-r data-i="${n}"><h2><button aria-expanded="${open === k}" aria-controls="b-${k}"><span>${l}</span><i class="plus" aria-hidden="true"></i></button></h2><div class="r-body" id="b-${k}" ${open === k ? '' : 'hidden'}><div class="r-in">${body}</div></div></li>`).join('')}</ul></div>`;
  root.addEventListener('click', (e) => {
    const b = e.target.closest('.r-item h2 button'); if (!b) return;
    const li = b.closest('.r-item'), body = $('.r-body', li), o = !li.classList.contains('open');
    li.classList.toggle('open', o); b.setAttribute('aria-expanded', o);
    if (o) { body.hidden = false; body.style.height = '0px'; requestAnimationFrame(() => { body.style.height = body.scrollHeight + 'px'; }); setTimeout(() => (body.style.height = ''), 520); }
    else { body.style.height = body.scrollHeight + 'px'; requestAnimationFrame(() => { body.style.height = '0px'; }); setTimeout(() => { body.hidden = true; body.style.height = ''; }, 450); }
  });
  if (open) setTimeout(() => $('#r-' + open, root)?.scrollIntoView({ block: 'center' }), 600);
  return {};
}
