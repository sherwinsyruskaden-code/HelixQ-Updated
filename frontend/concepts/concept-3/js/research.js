import { D, h, $, nf, log, revealAll } from './util.js';
import { setCrumbs } from './main.js';

export const workspace = false;
const pv = () => h('span', { class: 'badge pv' }, 'Design preview');
const real = () => h('span', { class: 'badge ok' }, 'From run data');

const ENTRIES = [
  { k: 'benchmarks', t: 'Benchmarks', b: pv, doc: () => [
    h('p', {}, 'Planned view: AffinityLens compared with published baselines on the same scaffold-grouped splits. No benchmark results are shown here because none have been exported for this prototype.'),
    h('div', { class: 'note warn' }, 'Placeholder. The layout shows where benchmark tables would sit; it contains no measurements.'),
    h('h3', {}, 'What the view would contain'), h('ul', { class: 'dim' }, h('li', {}, 'Spearman and RMSE with bootstrap intervals per dataset'), h('li', {}, 'The same metrics for a nearest-neighbour baseline and a mean baseline'), h('li', {}, 'The split rule, so scaffold leakage is visible'))] },
  { k: 'qubo', t: 'QUBO optimiser', b: real, doc: () => {
    const cfgs = D.targets.map((t) => ({ t, s: t.stages[7] }));
    return [h('p', {}, 'The shortlist is chosen by a selector that trades predicted potency against structural similarity between picks, written as a quadratic binary optimisation (QUBO) problem. These are the settings and solver status recorded in each run.'),
      h('table', { class: 'mt' }, h('thead', {}, h('tr', {}, ['Run', 'Pool', 'k', 'kappa', 'lambda', 'tau', 'Solver', 'Proved optimal'].map((x) => h('th', {}, x)))),
        h('tbody', {}, cfgs.map(({ t, s }) => h('tr', {}, h('td', {}, t.disease), h('td', {}, s.pool), h('td', {}, s.k), h('td', {}, s.config.kappa), h('td', {}, s.config.lam), h('td', {}, s.config.tau), h('td', {}, s.solver), h('td', {}, s.proved_optimal ? 'yes' : 'no'))))),
      h('div', { class: 'note' }, 'Interpretation of kappa, lambda and tau is design-preview text and should be checked against the project documentation.')]; } },
  { k: 'evaluation', t: 'Model evaluation', b: real, doc: () => [
    h('p', {}, 'Scaffold-grouped validation per target. Where the nearest-neighbour baseline matches the model, the table says so.'),
    h('table', { class: 'mt' }, h('thead', {}, h('tr', {}, ['Target', 'n', 'Spearman [95% CI]', 'RMSE [CI]', 'NN baseline', 'Mean baseline', 'Beats NN'].map((x) => h('th', {}, x)))),
      h('tbody', {}, D.targets.map((t) => { const m = t.model; return h('tr', {}, h('td', {}, t.disease), h('td', {}, nf(m.n_compounds)), h('td', {}, `${nf(m.spearman, 2)} [${nf(m.spearman_ci[0], 2)}, ${nf(m.spearman_ci[1], 2)}]`), h('td', {}, `${nf(m.rmse, 2)} [${nf(m.rmse_ci[0], 2)}, ${nf(m.rmse_ci[1], 2)}]`), h('td', {}, nf(m.rmse_nearest_neighbour_baseline, 2)), h('td', {}, nf(m.rmse_train_mean_baseline, 2)), h('td', {}, m.beats_nearest_neighbour ? 'yes' : 'no')); }))),
    h('p', {}, 'Spearman measures whether the model ranks compounds in the right order. RMSE is in log potency units. These are scores on known compounds, not on generated candidates.')] },
  { k: 'datasets', t: 'Datasets', b: real, doc: () => [
    h('p', {}, 'Measured chemistry comes from ChEMBL biochemical assays (CC BY-SA 3.0). The table shows how many records survived curation for each target.'),
    h('table', { class: 'mt' }, h('thead', {}, h('tr', {}, ['Target', 'Records', 'Wrong assay target', 'Duplicates', 'Invalid SMILES', 'Compounds kept', 'Median ' + 'pActivity'].map((x) => h('th', {}, x)))),
      h('tbody', {}, D.targets.map((t) => { const e = t.evidence; return h('tr', {}, h('td', {}, t.disease), h('td', {}, nf(e.records)), h('td', {}, nf(e.excluded_assay_not_for_target)), h('td', {}, nf(e.excluded_potential_duplicate)), h('td', {}, nf(e.excluded_invalid_smiles)), h('td', {}, nf(e.compounds)), h('td', {}, nf(e.median_pact, 2))); })))] },
  { k: 'uncertainty', t: 'Uncertainty', b: real, doc: () => { const t = D.targets[0], c = t.candidates[0]; return [
    h('p', {}, 'Every predicted potency carries a 90 % prediction interval. Wider intervals mean the model is less sure, usually because the molecule is far from compounds it was trained on.'),
    h('div', { class: 'note' }, h('b', {}, 'Example from a real run. '), `${c.id} on ${t.name.replace(/ \(.*/, '')}: predicted ${nf(c.pred, 1)} ${t.unit}, interval ${nf(c.low, 1)} to ${nf(c.high, 1)}, nearest training compound similarity ${nf(c.nearest_training_similarity, 2)}.`),
    h('p', {}, 'A candidate whose interval overlaps another\u2019s cannot be confidently ranked above it. The selector uses the interval when penalising weaker candidates.')]; } },
  { k: 'methods', t: 'Methods and limits', b: pv, doc: () => [
    h('p', {}, 'Summary of the pipeline and what it cannot show. Wording is a design preview; the authoritative description is the project documentation.'),
    h('h3', {}, 'Method'), h('ol', { class: 'dim' }, ['Identify the target protein and its ChEMBL record', 'Load measured IC50 or Ki values and curate them', 'Train and validate a per-target model with scaffold-grouped splits', 'Generate analogues and fragment recombinations', 'Reject structures that fail validity, synthetic-accessibility or alert rules', 'Predict potency with an interval', 'Search ChEMBL and PubChem for prior art', 'Select a varied shortlist with the QUBO selector'].map((x) => h('li', {}, x))),
    h('h3', {}, 'Limits'), h('ul', { class: 'dim' }, ['Predictions are estimates; none has been measured in a lab.', 'Conformers are computed in isolation and are not binding poses.', '"Potentially novel" means not found in the databases searched.', 'Predicted affinity does not establish efficacy, selectivity or safety.'].map((x) => h('li', {}, x)))] },
];

export function mount(root, arg, ctx) {
  let cur = ENTRIES.find((e) => e.k === arg) || ENTRIES[0];
  const list = h('nav', { class: 'rlist', 'aria-label': 'Research topics' }), doc = h('article', { class: 'rdoc' });
  const wrap = h('div', { class: 'wrap' }, h('div', { class: 'lbl', style: 'padding-top:36px' }, 'Research and methods'), h('div', { class: 'res-grid' }, list, doc)); root.append(wrap);
  function paint() {
    list.textContent = ''; ENTRIES.forEach((e) => list.append(h('a', { class: 'rl', href: '#/research/' + e.k, 'aria-current': e === cur }, h('span', {}, e.t), e.b())));
    doc.classList.remove('page'); void doc.offsetWidth; doc.classList.add('page'); doc.textContent = ''; doc.append(h('div', { style: 'display:flex;gap:8px' }, cur.b()), h('h1', {}, cur.t), ...cur.doc());
    setCrumbs([{ label: 'AffinityLens', href: '#/' }, { label: 'Research and methods', href: '#/research' }, { label: cur.t }]);
  }
  paint();
  return { destroy() {}, update(a) { const n = ENTRIES.find((e) => e.k === a) || ENTRIES[0]; if (n !== cur) { cur = n; paint(); log('sel', `research: ${n.t}`); } } };
}
