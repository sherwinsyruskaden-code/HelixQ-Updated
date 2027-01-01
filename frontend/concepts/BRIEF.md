# Shared brief for the five AffinityLens concepts

AffinityLens turns a **target protein** into a **short list of up to ten varied drug-like candidates**: it
identifies the protein, loads measured chemistry from ChEMBL, trains/validates a per-target model, generates
analogue and fragment-recombination candidates, filters them (structure rules), predicts potency with an
uncertainty interval, checks novelty against ChEMBL/PubChem, and selects a diverse set (QUBO selector).

## Deliverable per concept
A complete, working front-end prototype in `frontend/concepts/concept-N/` (static HTML/CSS/ES modules, **no build
step**), opened at `http://127.0.0.1:8700/concept-N/`. It must contain a hash-routed mini app with these views:

1. `#/` **Landing page** (with the concept's signature hero and scroll experience).
2. **Navigation system** (distinct to the concept) that reaches every view, including a "Research and methods"
   view that lists the technical features (benchmarks, QUBO optimiser, model evaluation, datasets, uncertainty,
   methods and limits) as clearly labelled, link-style entries (design preview content is fine there).
3. `#/discover` **Discovery workflow**: choose one of the four real demonstration targets (data.targets) OR paste a
   sequence (validate letters/length client-side), show the verified target facts, a Start button, and a staged
   progress experience. The run cannot execute a backend in a static prototype, so it must be a clearly labelled
   **"Replay of a real run"** that steps through the REAL stages and counts in `target.stages` (generated, unique,
   rejected, scored, novelty checked, shortlisted). Do not invent numbers.
4. `#/results/<target>` **Results page**: the real top-10 (`target.candidates`), with 2D structure (`svg`), predicted
   potency with its 90 % interval, novelty and feasibility status, a transparent "why" text, selection of 2-4 to
   compare, an export button that really downloads CSV/JSON built from the data in the browser.
5. `#/candidate/<id>` **Candidate detail**: large interactive viewer with a 2D/3D toggle (3D from
   `candidate.conformer`: heavy-atom coordinates, bonds, conformers), molecular facts, uncertainty, why it ranked,
   limitations. Plus the target protein view (`target.structure`: CA trace, pocket, crystallised ligand) shown as
   "experimental structure of the target with a known ligand" - never as a candidate pose.

## Data (real, already exported)
`<script src="../shared/data.js"></script>` defines `window.AL_DATA` (also `../shared/data.json`).
Schema: `{note, targets:[{key,disease,name,organism,accession,chembl,rationale,profile{length,mass_kda,pi,groups},
stages[{stage,detail,seconds,...counts}], evidence{...}, model{n_compounds,spearman,spearman_ci,rmse,rmse_ci,
rmse_train_mean_baseline,rmse_nearest_neighbour_baseline,beats_nearest_neighbour,status}, unit, run,
candidates[{id,rank,smiles,pred,low,high,spread,novelty,feasibility,sa,qed,mw,logp,tpsa,method,why,
nearest_training_similarity,nearest_shortlisted_similarity,svg,conformer{atoms,bonds,confs,rel_energy,method}}],
structure{pdb_id,title,method,resolution,chain,ligand_id,ligand_name,ligand{atoms,xyz,bonds},pocket{atoms,xyz,bonds},
ca[[x,y,z]],...}}]}` (`structure` only on the COVID-19 target). Atom numbers are atomic numbers. Read the JSON.
Three.js (MIT, r188) is vendored: use an import map
`{"imports":{"three":"../shared/vendor/three/three.module.js"}}` (and `three/addons/...` is NOT available; write
your own orbit/drag controls). No CDN scripts. Fonts may come from Google Fonts with sensible fallbacks.
GSAP is NOT allowed (licence); use CSS, Web Animations API, View Transitions API, IntersectionObserver, rAF.

## Scientific integrity (non-negotiable)
* Never invent predictions, metrics or protein-ligand interactions. Use only the data.
* Show uncertainty (the interval) next to every predicted potency.
* A 3D conformer is a computed shape, **not a binding pose**; say so near every conformer. Do not show candidates
  inside the protein pocket or draw interaction lines. The protein view is an experimental structure of the target
  with its own crystallised ligand.
* "potentially novel" means not found in the databases searched; never write "novel" or "new drug".
* Predicted potency is a model estimate, not efficacy. State model quality honestly (e.g. Spearman with CI; note
  where nearest-neighbour baseline is as good). Label unvalidated things as design preview.
* Anything not backed by data (e.g. the technical views) is labelled "Design preview".

## Quality bar
* Smooth, deliberate motion; staggered entrances; scroll choreography; page transitions between views;
  satisfying press/hover/focus states on every control; no dead buttons; keyboard focus visible.
* `prefers-reduced-motion`: provide a static/reduced version. Responsive down to 390 px width.
* Performance: one WebGL context at a time per page, instanced meshes, cap `devicePixelRatio` at 2, stop the render
  loop when the canvas is off-screen or the tab is hidden, dispose geometries on route change.
* Must read as a genuinely different website from the other four (different layout logic, typography, palette,
  navigation, motion language, 3D strategy). Copy: plain, concrete, no marketing filler, no emoji.

## Tools and rules
* Work only inside `frontend/concepts/concept-N/` (and write screenshots to `docs/design/concepts/concept-N/`).
  Do not edit `shared/`, other concepts, `app/`, `src/`, or git (no commits).
* A static server is already running at `http://127.0.0.1:8700/` serving `frontend/concepts/`.
* Do NOT use the Claude Browser tools (shared pane). Self-check with headless Edge via
  `cd /c/Users/HP && python "//wsl.localhost/ubuntu-24.04/home/dev/projects/AffinityLens/frontend/concepts/_tools/shot.py" URL OUT.png [W H] [--scroll Y] [--wait S] [--click SELECTOR] [--full]`
  (run from a C: directory; it prints console errors). Look at your screenshots (Read tool) at 1440x900 and 390x844,
  across landing scroll positions, discover, results, candidate; fix problems; iterate at least twice.
* Report (under 250 words): files, routes, what is distinctive, what is placeholder, known issues.
