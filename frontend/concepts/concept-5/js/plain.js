import { $, $$, esc, fmt, f2, byKey, targets, state, setKey, stageCounts, findCandidate, NOVELTY, pad2, exportData } from './util.js';
import { methods } from './methods.js';

const stageLinks = ['Target', 'Generate', 'Filter', 'Predict', 'Check', 'Choose'];

function targetTable(sel) {
  return `<table class="pt"><caption>Demonstration targets (verified facts)</caption><thead><tr><th>Disease</th><th>Target</th><th>Organism</th><th>UniProt</th><th>ChEMBL</th><th>Length (aa)</th><th>Mass (kDa)</th><th>pI</th><th>Compounds</th><th>Model status</th></tr></thead><tbody>
  ${targets.map((t) => `<tr${t.key === sel ? ' class="sel"' : ''}><th scope="row"><a href="#/discover?k=${t.key}" data-k="${t.key}">${esc(t.disease)}</a></th><td>${esc(t.name)}</td><td>${esc(t.organism)}</td><td>${esc(t.accession)}</td><td>${esc(t.chembl)}</td><td>${t.profile.length}</td><td>${t.profile.mass_kda}</td><td>${t.profile.pi}</td><td>${fmt(t.model.n_compounds)}</td><td>${esc(t.model.status)}</td></tr>`).join('')}
  </tbody></table>`;
}

export function plainLanding(root) {
  const t = byKey('covid19_mpro'), c = stageCounts(t);
  root.innerHTML = `<div class="plainpage"><h1>AffinityLens</h1>
  <p class="lead">AffinityLens turns a target protein into a short list of up to ten varied drug-like candidates. It identifies the protein, loads measured chemistry from ChEMBL, trains and validates a per-target model, generates candidates, filters them with structure rules, predicts potency with an uncertainty interval, checks novelty against ChEMBL and PubChem, and selects a diverse set with a QUBO selector.</p>
  <h2>Pipeline stages</h2>
  <ol><li><a href="#/discover">Target</a>: identify the protein and load measured chemistry.</li><li><a href="#/discover/generate">Generate</a>: analogues and fragment recombinations.</li><li><a href="#/discover/filter">Filter</a>: structure rules.</li><li><a href="#/discover/predict">Predict</a>: potency with a 90 % interval.</li><li><a href="#/discover/check">Check</a>: novelty against ChEMBL and PubChem.</li><li><a href="#/results">Choose</a>: a diverse shortlist of up to ten.</li></ol>
  <h2>Example run: ${esc(t.name)}</h2>
  <table class="pt"><caption>Real counts from run ${esc(t.run)}</caption><tbody>
  <tr><th scope="row">Generated</th><td>${fmt(c.generated)}</td></tr><tr><th scope="row">Unique valid</th><td>${fmt(c.unique)}</td></tr><tr><th scope="row">Passed structure rules</th><td>${fmt(c.pass)}</td></tr><tr><th scope="row">Potentially novel pool</th><td>${c.pool}</td></tr><tr><th scope="row">Shortlisted</th><td>${c.shortlisted}</td></tr></tbody></table>
  <h2>Model quality</h2>
  <table class="pt"><thead><tr><th>Target</th><th>Spearman [95 % CI]</th><th>RMSE</th><th>Nearest-neighbour RMSE</th><th>Beats nearest neighbour</th></tr></thead><tbody>
  ${targets.map((x) => `<tr><th scope="row">${esc(x.disease)}</th><td>${f2(x.model.spearman)} [${f2(x.model.spearman_ci[0])}, ${f2(x.model.spearman_ci[1])}]</td><td>${f2(x.model.rmse)}</td><td>${f2(x.model.rmse_nearest_neighbour_baseline)}</td><td>${x.model.beats_nearest_neighbour ? 'yes' : 'no'}</td></tr>`).join('')}</tbody></table>
  <p class="limits">Limits: predicted potency is a model estimate, not efficacy. Computed 3D shapes are not binding poses. "Potentially novel" means not found in the databases searched. <a href="#/methods">Research and methods</a>.</p></div>`;
}

export function plainDiscover(root, params) {
  const t = byKey(params.key || state.key) || targets[0]; setKey(t.key);
  const R = t.stages, c = stageCounts(t);
  root.innerHTML = `<div class="plainpage"><h1>Discovery${params.stage ? ': ' + esc(params.stage) : ''}</h1>
  <p class="lead"><b>Replay of a real run.</b> The prototype runs no backend; the table shows the stored result of the real pipeline run ${esc(t.run)}.</p>
  ${targetTable(t.key)}
  <h2>${esc(t.name)}</h2><p>${esc(t.rationale)}</p>
  <table class="pt"><caption>Stages and real counts</caption><thead><tr><th>#</th><th>Stage</th><th>Detail</th><th>Real seconds</th></tr></thead><tbody>
  ${R.map((s, i) => `<tr><th scope="row">${i + 1}</th><td>${esc(s.stage)}</td><td>${esc(i === 1 ? fmt(t.evidence.compounds) + ' compounds with exact ' + t.evidence.measurement + ' values (ChEMBL biochemical assays)' : s.detail)}</td><td>${s.seconds}</td></tr>`).join('')}
  </tbody></table>
  <p><a class="pbtn" href="#/results/${t.key}">See the ${c.shortlisted} candidates</a></p></div>`;
  $$('[data-k]', root).forEach((a) => a.addEventListener('click', (e) => { e.preventDefault(); setKey(a.dataset.k); plainDiscover(root, {}); }));
}

export function plainResults(root, params) {
  const t = byKey(params.key) || byKey(state.key); setKey(t.key);
  const m = t.model;
  root.innerHTML = `<div class="plainpage"><h1>Shortlist: ${esc(t.disease)}</h1>
  <p>${targets.map((x) => `<a href="#/results/${x.key}" ${x.key === t.key ? 'aria-current="true"' : ''}>${esc(x.disease)}</a>`).join(' | ')}</p>
  <p class="lead">Predicted ${esc(t.unit)} is a model estimate with a 90 % interval, not efficacy. Model: Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}], RMSE ${f2(m.rmse)}, nearest-neighbour RMSE ${f2(m.rmse_nearest_neighbour_baseline)}${m.beats_nearest_neighbour ? '' : ' (model not clearly better)'}. Run ${esc(t.run)}.</p>
  <p><button type="button" class="pbtn" id="pc">Download CSV</button> <button type="button" class="pbtn" id="pj">Download JSON</button></p>
  <div class="tablewrap"><table class="pt"><caption>Top ${t.candidates.length} candidates</caption><thead><tr><th>Compare</th><th>Rank</th><th>ID</th><th>2D</th><th>Predicted ${esc(t.unit)}</th><th>90 % interval</th><th>Novelty</th><th>Feasibility</th><th>MW</th><th>logP</th><th>TPSA</th><th>QED</th><th>SA</th><th>Origin</th><th>Why</th></tr></thead><tbody>
  ${t.candidates.map((c) => `<tr><td><input type="checkbox" class="pcmp" value="${esc(c.id)}" aria-label="Compare ${esc(c.id)}"></td><th scope="row">${c.rank}</th><td><a href="#/candidate/${esc(c.id)}">${esc(c.id)}</a></td><td class="p2d">${c.svg}</td><td>${c.pred.toFixed(1)}</td><td>${c.low.toFixed(1)} to ${c.high.toFixed(1)}</td><td>${esc(NOVELTY[c.novelty] || c.novelty)}</td><td>${esc(c.feasibility)}</td><td>${c.mw}</td><td>${c.logp}</td><td>${c.tpsa}</td><td>${c.qed}</td><td>${c.sa}</td><td>${esc(c.method)}</td><td>${esc(c.why)}</td></tr>`).join('')}
  </tbody></table></div>
  <div id="pcmp-out" aria-live="polite"></div></div>`;
  $('#pc').addEventListener('click', () => exportData(t, t.candidates, 'csv'));
  $('#pj').addEventListener('click', () => exportData(t, t.candidates, 'json'));
  const upd = () => {
    const ids = $$('.pcmp:checked', root).map((x) => x.value).slice(0, 4);
    $$('.pcmp', root).forEach((x) => { x.disabled = !x.checked && ids.length >= 4; });
    const P = ids.map((id) => t.candidates.find((c) => c.id === id));
    $('#pcmp-out').innerHTML = P.length < 2 ? '<p>Tick 2 to 4 candidates to compare them.</p>' : `<table class="pt"><caption>Comparison</caption><thead><tr><th></th>${P.map((c) => `<th>${esc(c.id)}</th>`).join('')}</tr></thead><tbody>${[['Rank', (c) => c.rank], ['Predicted', (c) => c.pred.toFixed(1)], ['90 % interval', (c) => `${c.low.toFixed(1)} to ${c.high.toFixed(1)}`], ['Novelty', (c) => NOVELTY[c.novelty]], ['MW', (c) => c.mw], ['logP', (c) => c.logp], ['TPSA', (c) => c.tpsa], ['QED', (c) => c.qed], ['SA', (c) => c.sa]].map(([l, f]) => `<tr><th scope="row">${l}</th>${P.map((c) => `<td>${esc(f(c))}</td>`).join('')}</tr>`).join('')}</tbody></table>`;
  };
  $$('.pcmp', root).forEach((x) => x.addEventListener('change', upd)); upd();
}

export function plainCandidate(root, params) {
  const hit = findCandidate(params.id);
  if (!hit) { root.innerHTML = `<div class="plainpage"><h1>Not found</h1><p><a href="#/results/${state.key}">Back to shortlist</a></p></div>`; return; }
  const { t, c } = hit, cf = c.conformer;
  root.innerHTML = `<div class="plainpage"><p><a href="#/results/${t.key}">Back to the shortlist</a></p><h1>${esc(c.id)}</h1>
  <p class="lead">Rank ${c.rank} for ${esc(t.name)}. Predicted ${esc(t.unit)} ${c.pred.toFixed(1)}, 90 % interval ${c.low.toFixed(1)} to ${c.high.toFixed(1)}. A model estimate, not efficacy.</p>
  <div class="p2d big">${c.svg}</div>
  <p>${esc(c.why)}</p>
  <table class="pt"><caption>Facts</caption><tbody>
  ${[['SMILES', c.smiles], ['Origin', c.method], ['Novelty', NOVELTY[c.novelty] || c.novelty], ['Feasibility', c.feasibility], ['Ensemble spread', c.spread], ['Synthetic accessibility', c.sa + ' / 10'], ['QED', c.qed], ['Molecular weight', c.mw], ['logP', c.logp], ['TPSA', c.tpsa], ['Nearest training similarity', c.nearest_training_similarity], ['Nearest shortlisted similarity', c.nearest_shortlisted_similarity], ['Conformers', `${cf.confs.length} (${cf.method}), relative energy ${cf.rel_energy.map((e) => e.toFixed(1)).join(' / ')}`], ['Heavy atoms', cf.atoms.length]].map(([k, v]) => `<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}
  </tbody></table>
  <h2>Limitations</h2><ul><li>A model estimate with an interval, not a measurement and not efficacy.</li><li>The 3D shape is a computed ${esc(cf.method)} conformer, not a binding pose. The 3D viewer is not part of plain view; coordinates for every conformer are in the JSON download.</li><li>"Potentially novel" means not found in ChEMBL or PubChem.</li><li>Model for this target: Spearman ${f2(t.model.spearman)}, RMSE ${f2(t.model.rmse)} against ${f2(t.model.rmse_nearest_neighbour_baseline)} for nearest neighbour.</li></ul>
  ${t.structure ? `<h2>Target structure</h2><p>PDB ${esc(t.structure.pdb_id)}: ${esc(t.structure.title)}. ${esc(t.structure.method.toLowerCase())}, ${esc(t.structure.resolution)} A, chain ${esc(t.structure.chain)}, crystallised ligand ${esc(t.structure.ligand_id)}. An experimental structure with its own ligand, not a pose of this candidate.</p>` : ''}
  <p><button type="button" class="pbtn" id="pj">Download JSON</button> <button type="button" class="pbtn" id="pc">Download CSV</button></p></div>`;
  $('#pj').addEventListener('click', () => { exportData(t, [c], 'json'); });
  $('#pc').addEventListener('click', () => { exportData(t, [c], 'csv'); });
}

export function plainMethods(root, params) { methods(root, params, { plain: true }); }
