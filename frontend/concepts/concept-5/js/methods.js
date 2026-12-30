import { esc, fmt, f2, targets } from './util.js';
import { splitLetters } from './fx.js';

const REAL = '<span class="chip good">Real data</span>';
const PREVIEW = '<span class="chip warn">Design preview</span>';

export function methodEntries() {
  return [
    ['Model evaluation', REAL, `<p>Scaffold-grouped validation of the per-target potency model on measured ChEMBL compounds. Intervals are 95 % confidence intervals on the validation metrics. A nearest-neighbour look-up is the baseline to beat.</p>
      <div class="tablewrap"><table class="dt mono"><thead><tr><th>Target</th><th>Compounds</th><th>Spearman [95 % CI]</th><th>RMSE [95 % CI]</th><th>RMSE, mean baseline</th><th>RMSE, nearest neighbour</th><th>Beats nearest neighbour</th></tr></thead><tbody>
      ${targets.map((t) => { const m = t.model; return `<tr><th scope="row">${esc(t.disease)}</th><td>${fmt(m.n_compounds)}</td><td>${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}]</td><td>${f2(m.rmse)} [${f2(m.rmse_ci[0])}, ${f2(m.rmse_ci[1])}]</td><td>${f2(m.rmse_train_mean_baseline)}</td><td>${f2(m.rmse_nearest_neighbour_baseline)}</td><td>${m.beats_nearest_neighbour ? 'yes' : 'no'}</td></tr>`; }).join('')}
      </tbody></table></div>`],
    ['Datasets', REAL, `<p>Measured activities come from ChEMBL biochemical assays (CC BY-SA 3.0): exact nM values with a pChEMBL value. Records are filtered for the right target, valid structures and duplicates.</p>
      <div class="tablewrap"><table class="dt mono"><thead><tr><th>Target</th><th>ChEMBL target</th><th>Measure</th><th>Records</th><th>Compounds kept</th><th>Wrong assay target</th><th>Potential duplicates</th><th>Invalid SMILES</th></tr></thead><tbody>
      ${targets.map((t) => { const e = t.evidence; return `<tr><th scope="row">${esc(t.disease)}</th><td>${esc(e.chembl_target)}</td><td>${esc(e.measurement)}</td><td>${fmt(e.records)}</td><td>${fmt(e.compounds)}</td><td>${fmt(e.excluded_assay_not_for_target)}</td><td>${fmt(e.excluded_potential_duplicate)}</td><td>${fmt(e.excluded_invalid_smiles)}</td></tr>`; }).join('')}
      </tbody></table></div>`],
    ['QUBO optimiser', REAL, `<p>The final choice is a selection problem: pick the candidates that are predicted well and are not near-copies of each other. It is written as a quadratic unconstrained binary optimisation (QUBO) and solved for the shortlist size k.</p>
      <div class="tablewrap"><table class="dt mono"><thead><tr><th>Target</th><th>Pool of potentially novel candidates</th><th>Chosen (k)</th><th>Solver status</th></tr></thead><tbody>
      ${targets.map((t) => { const s = t.stages[7]; return `<tr><th scope="row">${esc(t.disease)}</th><td>${s.pool}</td><td>${s.k}</td><td>${s.proved_optimal ? 'proved optimal' : 'best found'}</td></tr>`; }).join('')}
      </tbody></table></div>
      <p class="pv">${PREVIEW} The objective weights and penalty terms are not shown in this prototype.</p>`],
    ['Uncertainty', REAL, `<p>Every predicted potency carries a 90 % prediction interval and an ensemble spread, shown next to the number everywhere in this interface. Where two intervals overlap, the model cannot separate the candidates on predicted potency.</p>
      <p class="pv">${PREVIEW} A calibration plot (how often measured values fall inside the stated interval) is not part of this prototype.</p>`],
    ['Benchmarks', PREVIEW, `<p>Design preview. This entry would hold comparisons against public benchmarks and prospective tests. No benchmark results are shown because none are exported to this prototype, and none are implied.</p>`],
    ['Methods and limits', PREVIEW, `<ul class="lim2">
        <li>Predicted potency is a model estimate, not efficacy, selectivity or safety.</li>
        <li>3D structures of candidates are computed conformers. They are not binding poses and are never shown inside the protein.</li>
        <li>"Potentially novel" means not found in ChEMBL or PubChem. It does not mean new, patentable or unknown.</li>
        <li>The target structure shown for SARS-CoV-2 main protease is experimental, with its own crystallised ligand.</li>
        <li>Models are trained on public data and inherit its biases and assay noise; replicates in ChEMBL often disagree by more than one log unit.</li>
      </ul>`],
  ];
}

export function methods(root, params, { plain = false } = {}) {
  const E = methodEntries();
  root.innerHTML = `
  <div class="meth">
    <header>
      <p class="eyebrow mono">Index / Research and methods</p>
      <h1 class="giant sm kin" aria-label="Methods">${plain ? 'Research and methods' : splitLetters('METHODS')}</h1>
      <p class="honest mono">Entries marked Real data are computed from the exported runs. Entries marked Design preview are layout previews without backing results.</p>
    </header>
    <ol class="mlist">
      ${E.map(([t, tag, body], i) => `<li><details class="ment" ${plain ? 'open' : ''}><summary data-cursor="OPEN"><span class="num mono">${String(i + 1).padStart(2, '0')}</span><span class="mt">${t}</span>${tag}<span class="plus" aria-hidden="true"></span></summary><div class="mb">${body}</div></details></li>`).join('')}
    </ol>
  </div>`;
  return {};
}
