import { D, $, $$, fmt, esc, target, findCandidate, noveltyText, NOVELTY_LONG, countUp, observeReveals, exportCSV, exportJSON, lines,
  intervalBar, scaleOf, parseSequence, reduced, isMobile, download } from './util.js';
import * as GL from './gl.js';
import { createDescent, runFacts } from './descent.js';

const tip = () => $('#tip');
const short = (t) => ({ covid19_mpro: 'SARS-CoV-2 Mpro', cancer_egfr: 'EGFR', hiv_protease: 'HIV-1 protease', alzheimers_ache: 'AChE' }[t.key] || t.name);
const when = (iso) => iso;
const fmtSec = (s) => (s < 1 ? `${Math.round(s * 1000)} ms` : s < 90 ? `${s.toFixed(1)} s` : `${Math.floor(s / 60)} min ${Math.round(s % 60)} s`);
const ci = (a, d = 2) => `${a[0].toFixed(d)} to ${a[1].toFixed(d)}`;

function showTip(info, e) {
  const t = tip();
  if (!info) { t.classList.remove('on'); return; }
  const sym = GL.symbol(info.z);
  t.textContent = `${sym}  atom ${info.index + 1}  (computed position)`;
  t.style.transform = `translate(${e.clientX + 14}px, ${e.clientY + 14}px)`;
  t.classList.add('on');
}

/* ================================================================== LANDING */
export function landing(root) {
  const t0 = D.targets[0], s = t0.structure, c0 = t0.candidates[0], f = runFacts(t0);
  const sc = scaleOf(t0);
  const notBeat = D.targets.filter((t) => !t.model.beats_nearest_neighbour).length;
  root.innerHTML = `
  <section class="story" id="story" aria-label="From organism to molecule">
    <div class="pin">
      <article class="chap c0 on" data-i="0">
        <p class="mono kicker rise"><span>AffinityLens · target to shortlist</span></p>
        <h1 class="display hero-h">${lines(['Ten candidate', 'molecules from', 'one protein.'], 0.15)}</h1>
        <p class="lede rise" style="--d:.9s"><span>AffinityLens reads the measured chemistry for a target, trains and checks a model, generates and filters new structures, and returns a short, varied list. Every prediction carries an uncertainty interval.</span></p>
        <div class="cta rise" style="--d:1.05s"><span><a class="btn primary" href="#/discover">Start a discovery</a><a class="btn ghost" href="#/results/covid19_mpro">See the Mpro shortlist</a></span></div>
        <div class="hero-stats rise" style="--d:1.2s"><span>
          <div><b class="mono" data-count="${t0.evidence.compounds}">0</b><small class="mono">measured compounds</small></div>
          <div><b class="mono" data-count="${f.unique}">0</b><small class="mono">unique structures generated</small></div>
          <div><b class="mono" data-count="${f.k}">0</b><small class="mono">shortlisted</small></div></span>
        </div>
        <p class="mono tiny note rise" style="--d:1.3s"><span>Counts are from the recorded run for ${esc(short(t0))}.</span></p>
      </article>

      <article class="chap c1" data-i="1">
        <p class="mono kicker">01 · Organism</p>
        <h2 class="display">${lines(['Start with', 'the pathogen.'])}</h2>
        <p class="lede">The SARS-CoV-2 main protease (Mpro) cuts the viral polyprotein into working pieces, which makes it a drug target. The virion drawn here is a schematic and is not to scale.</p>
        <p class="mono chip">UniProt ${esc(t0.accession)} · ChEMBL ${esc(t0.chembl)}</p>
      </article>
      <article class="chap c2" data-i="2">
        <p class="mono kicker">02 · Protein</p>
        <h2 class="display">${lines(['Then the', 'protein.'])}</h2>
        <p class="lede">${t0.profile.length} residues, ${t0.profile.mass_kda} kDa. The glowing ribbon is the measured C-alpha trace (every second residue) of PDB ${esc(s.pdb_id)}, an ${s.method.toLowerCase().replace('x-ray diffraction', 'X-ray')} structure at ${s.resolution} Å.</p>
        <p class="mono chip">${s.max_extent} Å across</p>
      </article>
      <article class="chap c3" data-i="3">
        <p class="mono kicker">03 · Pocket</p>
        <h2 class="display">${lines(['Then the', 'pocket.'])}</h2>
        <p class="lede">${s.n_pocket_residues} residues surround ${esc(s.ligand_id)} in the crystal. The amber molecule is that inhibitor in its experimental position. The model learns from ${fmt(t0.evidence.compounds)} compounds with exact ${esc(t0.evidence.measurement)} values from ChEMBL.</p>
        <p class="mono chip">${s.n_pocket_residues} pocket residues</p>
      </article>
      <article class="chap c4" data-i="4">
        <p class="mono kicker">04 · Molecule</p>
        <h2 class="display">${lines(['Then the', 'molecule.'])}</h2>
        <p class="lede">${esc(c0.id)} is the top-ranked candidate for this target. Its shape is a computed ${esc(c0.conformer.method)} conformer, drawn apart from the protein because it is not a binding pose. Predicted ${esc(t0.unit)} ${c0.pred.toFixed(1)} (90 % interval ${c0.low.toFixed(1)} to ${c0.high.toFixed(1)}): a model estimate, not evidence of efficacy.</p>
        <div class="cta"><a class="btn primary" href="#/candidate/${esc(c0.id)}">Open this candidate</a><a class="btn ghost" href="#/results/${t0.key}">All ten</a></div>
      </article>

      <aside class="rail" aria-hidden="true">
        <div class="rail-line"><i id="railFill"></i></div>
        <ol>
          <li class="mono on" data-r="0"><b>Organism</b><span>schematic</span></li>
          <li class="mono" data-r="1"><b>Protein</b><span>${s.max_extent} Å</span></li>
          <li class="mono" data-r="2"><b>Pocket</b><span>${s.n_pocket_residues} residues</span></li>
          <li class="mono" data-r="3"><b>Molecule</b><span>${c0.conformer.atoms.length} heavy atoms</span></li>
        </ol>
      </aside>
      <p class="mono scrollcue" id="cue"><i></i>Scroll to fly in</p>
      <p class="mono figcap" id="figcap">Experimental C-alpha trace and crystallised ligand from PDB ${esc(s.pdb_id)}. Candidate shown apart from the protein, not docked.</p>
    </div>
  </section>

  <div class="after">
    <section class="band flowband">
      <div class="wrap">
        <p class="mono kicker rv">What happened to the compounds</p>
        <h2 class="display big rv">${lines(['Thousands generated.', 'Ten kept.'])}</h2>
        <p class="lede rv">The recorded ${esc(short(t0))} run, stage by stage. Every number is a count from that run.</p>
        <ol class="flow">
          ${[[f.generated, 'generated'], [f.unique, 'unique valid structures'], [f.passed, 'pass the structure rules'], [f.scored, 'scored by the model'],
            [f.checked, 'checked against databases'], [f.counts.potentially_novel, 'potentially novel'], [f.k, 'shortlisted']]
            .map((x, i) => `<li class="rv" style="--i:${i}"><b class="mono" data-count="${x[0]}">0</b><span>${x[1]}</span><i></i></li>`).join('')}
        </ol>
        <p class="rv"><a class="btn ghost" href="#/discover/${t0.key}">Replay this run</a></p>
      </div>
    </section>

    <section class="band">
      <div class="wrap">
        <p class="mono kicker rv">Four recorded runs</p>
        <h2 class="display big rv">${lines(['Pick a disease.', 'Read the evidence.'])}</h2>
        <ul class="tcards">
          ${D.targets.map((t, i) => `<li class="rv" style="--i:${i}"><a href="#/results/${t.key}" class="tcard">
            <span class="mono tdis">${esc(t.disease)}</span>
            <b class="display tname">${esc(short(t))}</b>
            <span class="tsub">${esc(t.rationale.split('.')[0])}.</span>
            <span class="mono tmeta"><em>${fmt(t.model.n_compounds)}</em> measured compounds · Spearman <em>${t.model.spearman.toFixed(2)}</em> [${ci(t.model.spearman_ci)}]</span>
            <span class="tgo mono">Open shortlist</span></a></li>`).join('')}
        </ul>
      </div>
    </section>

    <section class="band limits">
      <div class="wrap">
        <p class="mono kicker rv">Read this before you trust a number</p>
        <h2 class="display big rv">${lines(['What this does', 'not tell you.'])}</h2>
        <ul class="lim">
          <li class="rv" style="--i:0"><b>Predicted potency is an estimate.</b> It comes with a 90 % interval and is not evidence that a compound works in a patient.</li>
          <li class="rv" style="--i:1"><b>A 3D conformer is a computed shape.</b> It is not a binding pose and is never drawn inside the protein.</li>
          <li class="rv" style="--i:2"><b>Potentially novel is not proven novel.</b> It means the structure was not found in ChEMBL or PubChem.</li>
          <li class="rv" style="--i:3"><b>The model is not always better than copying a neighbour.</b> For ${notBeat} of ${D.targets.length} targets a nearest-neighbour baseline is about as accurate.</li>
        </ul>
        <p class="rv"><a class="btn ghost" href="#/methods">Research and methods</a></p>
      </div>
    </section>

    <section class="band outro">
      <div class="wrap">
        <h2 class="display huge rv">${lines(['Choose a target.'])}</h2>
        <p class="rv"><a class="btn primary big" href="#/discover">Start a discovery</a></p>
        <p class="mono tiny rv">Concept 1 of 5 · The cinematic molecular experience · design prototype using exported runs. Technical pages are labelled design preview.</p>
      </div>
    </section>
  </div>`;

  const story = $('#story'), chaps = $$('.chap', root), rails = $$('.rail li', root), fill = $('#railFill'), cue = $('#cue'), cap = $('#figcap');
  const progress = () => {
    const r = story.getBoundingClientRect();
    return Math.min(1, Math.max(0, -r.top / Math.max(1, r.height - innerHeight)));
  };
  GL.setMode('story', { progress });
  let cur = -1, ticking = false;
  const caps = [
    `Experimental C-alpha trace and crystallised ligand from PDB ${s.pdb_id}. Candidate shown apart from the protein, not docked.`,
    'Schematic virion for orientation only. Not to scale, not experimental data.',
    `PDB ${s.pdb_id}: ${s.title}.`,
    `Pocket residue atoms and ligand ${s.ligand_id} as deposited in the experimental structure.`,
    `${c0.id}: computed ${c0.conformer.method} conformer, not a binding pose. Shown apart from the protein.`,
  ];
  const update = () => {
    ticking = false;
    const p = progress();
    const i = Math.round(p * 4);
    if (i !== cur) {
      cur = i;
      chaps.forEach((c, k) => c.classList.toggle('on', k === i));
      rails.forEach((li, k) => li.classList.toggle('on', k === i - 1));
      cap.textContent = caps[i];
    }
    fill.style.transform = `scaleY(${p})`;
    story.style.setProperty('--wt', 700 - 400 * Math.min(1, p * 8));
    story.style.setProperty('--wd', 100 - 22 * Math.min(1, p * 8));
    cue.style.opacity = p < 0.02 ? 1 : 0;
  };
  const onScroll = () => { if (!ticking) { ticking = true; requestAnimationFrame(update); } if (reduced()) GL.kick(); };
  addEventListener('scroll', onScroll, { passive: true });
  update();
  const io = new IntersectionObserver(([e]) => GL.setActive(e.isIntersecting), { threshold: 0 });
  io.observe(story);
  const stop = observeReveals(root);
  // hero stats count up as the hero enters
  setTimeout(() => $$('.hero-stats [data-count]', root).forEach((n) => countUp(n, +n.dataset.count, { dur: 1800 })), 1100);
  $$('.hero-stats [data-count]', root).forEach((n) => (n.dataset.done = 1));
  return () => { removeEventListener('scroll', onScroll); io.disconnect(); stop(); };
}

/* ================================================================== DISCOVER */
export function discover(root, params) {
  let key = D.targets.some((t) => t.key === params[0]) ? params[0] : 'covid19_mpro';
  let mode = 'target';
  let d = null;
  root.innerHTML = `
  <section class="disc">
    <header class="vhead">
      <p class="mono kicker">02 · Discovery</p>
      <h1 class="display">${lines(['Choose a target.', 'Watch it narrow.'])}</h1>
    </header>
    <div class="disc-grid">
      <div class="dpanel">
        <div class="tabs" role="tablist">
          <button role="tab" id="tabT" aria-selected="true" aria-controls="paneT" class="on">Demonstration targets</button>
          <button role="tab" id="tabS" aria-selected="false" aria-controls="paneS">Paste a sequence</button>
        </div>
        <div id="paneT" role="tabpanel" aria-labelledby="tabT">
          <div class="tpick" role="radiogroup" aria-label="Target">
            ${D.targets.map((t) => `<label class="tp"><input type="radio" name="tg" value="${t.key}"><span><i class="mono">${esc(t.disease)}</i><b>${esc(short(t))}</b></span></label>`).join('')}
          </div>
        </div>
        <div id="paneS" role="tabpanel" aria-labelledby="tabS" hidden>
          <label class="mono kicker" for="seq">Protein sequence, one-letter codes</label>
          <textarea id="seq" rows="6" spellcheck="false" placeholder=">optional FASTA header&#10;SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"></textarea>
          <p class="seqmsg" id="seqmsg" role="status"></p>
        </div>
        <div id="facts" class="dfacts" aria-live="polite"></div>
        <button class="btn primary start" id="start">Start replay</button>
        <p class="mono tiny" id="startnote"></p>
      </div>

      <div class="dstage" id="dstage">
        <div class="dstage-top mono"><span class="pillbox">Replay of a real run</span><span id="runid"></span></div>
        <div class="dcanvas"><canvas id="dc" aria-label="Particle replay: compounds passing through the stages of the recorded run"></canvas>
          <div class="ledger" id="ledger" hidden></div>
          <p class="idle mono" id="idle">Press Start. Compounds fall through six gates; the counts beside each gate are the real counts from the recorded run.</p>
        </div>
        <div class="dctl">
          <button class="btn ghost sm" id="pp" disabled>Pause</button>
          <button class="btn ghost sm" id="rs" disabled>Restart</button>
          <button class="btn ghost sm" id="sk" disabled>Skip to end</button>
          <a class="btn primary sm" id="seeres" href="#/results/${key}" hidden>See the ten candidates</a>
        </div>
        <ol class="stages" id="stages"></ol>
        <p class="tiny mono" id="stnote"></p>
      </div>
    </div>
  </section>`;
  GL.setMode('ambient');

  const radios = $$('input[name=tg]', root);
  const stagesEl = $('#stages'), ledger = $('#ledger');
  const T = () => target(key);

  function renderFacts() {
    const t = T();
    if (mode === 'target') {
      const g = t.profile.groups;
      $('#facts').innerHTML = `<p class="mono kicker">Verified target facts</p><h3 class="display fh">${esc(t.name)}</h3>
        <p class="tiny">${esc(t.rationale)}</p>
        <dl class="kv">
          <div><dt>Organism</dt><dd>${esc(t.organism)}</dd></div>
          <div><dt>UniProt</dt><dd class="mono">${esc(t.accession)}</dd></div>
          <div><dt>ChEMBL target</dt><dd class="mono">${esc(t.chembl)}</dd></div>
          <div><dt>Length</dt><dd class="mono">${fmt(t.profile.length)} aa</dd></div>
          <div><dt>Mass</dt><dd class="mono">${t.profile.mass_kda} kDa</dd></div>
          <div><dt>Isoelectric point</dt><dd class="mono">${t.profile.pi}</dd></div>
          <div><dt>Measured compounds</dt><dd class="mono">${fmt(t.evidence.compounds)} (${esc(t.evidence.measurement)})</dd></div>
          <div><dt>Model</dt><dd class="mono">${esc(t.model.status)}, Spearman ${t.model.spearman.toFixed(2)}</dd></div>
        </dl>
        <div class="comp" aria-label="Residue composition">${Object.entries(g).map(([k, v]) => `<span style="--v:${v}"><i></i><em class="mono">${k} ${v} %</em></span>`).join('')}</div>`;
      $('#start').disabled = false;
      $('#start').textContent = 'Start replay';
      $('#startnote').textContent = `Replays the recorded run ${t.run}.`;
    }
  }

  function renderStages() {
    const t = T();
    stagesEl.innerHTML = t.stages.map((s, i) => `<li data-i="${i}" class="wait"><span class="mono n">${String(i + 1).padStart(2, '0')}</span>
      <div><b>${esc(s.stage)}</b><p>${esc(s.detail)}</p></div><span class="mono sec">${fmtSec(s.seconds)}</span></li>`).join('');
    const total = t.stages.reduce((a, s) => a + s.seconds, 0);
    $('#stnote').textContent = `Times are what the real run took (${fmtSec(total)} in total). The replay is compressed to about 25 seconds.`;
    $('#runid').textContent = `run ${t.run}`;
  }

  function setLedger(i) {
    const t = T();
    if (i > 2 || i < 0) { ledger.hidden = true; return; }
    ledger.hidden = false;
    const m = t.model, e = t.evidence;
    if (i === 0) ledger.innerHTML = `<p class="mono kicker">Check the target</p><p>${esc(t.stages[0].detail)}</p>`;
    if (i === 1) ledger.innerHTML = `<p class="mono kicker">Measured evidence</p>
      <div class="lg"><b class="mono">${fmt(e.records)}</b><span>assay records read</span></div>
      <div class="lg"><b class="mono">${fmt(e.compounds)}</b><span>compounds with exact ${esc(e.measurement)} kept</span></div>
      <div class="lg"><b class="mono">${fmt(e.excluded_potential_duplicate)}</b><span>potential duplicates excluded</span></div>
      <p class="tiny">${fmt(e.compounds_replicates_disagree_over_1_log)} of ${fmt(e.compounds_with_replicates)} compounds with replicate measurements disagree by more than one log unit.</p>`;
    if (i === 2) ledger.innerHTML = `<p class="mono kicker">Model check (scaffold-grouped)</p>
      <div class="lg"><b class="mono">${m.spearman.toFixed(2)}</b><span>Spearman, 95 % CI ${ci(m.spearman_ci)}</span></div>
      <div class="lg"><b class="mono">${m.rmse.toFixed(2)}</b><span>RMSE, CI ${ci(m.rmse_ci)}</span></div>
      <p class="tiny">Baselines: mean of training data ${m.rmse_train_mean_baseline.toFixed(2)}, nearest neighbour ${m.rmse_nearest_neighbour_baseline.toFixed(2)}. ${m.beats_nearest_neighbour ? 'The model beats the nearest-neighbour baseline.' : 'The nearest-neighbour baseline is about as accurate as the model.'}</p>`;
  }

  function onStage(i) {
    $$('li', stagesEl).forEach((li, k) => { li.className = k < i ? 'done' : k === i ? 'run' : 'wait'; });
    setLedger(i);
  }
  function onDone() {
    $$('li', stagesEl).forEach((li) => (li.className = 'done'));
    $('#seeres').hidden = false;
    $('#seeres').href = `#/results/${key}`;
    $('#pp').textContent = 'Pause'; $('#pp').disabled = true;
    ledger.hidden = false;
    const f = d.facts;
    ledger.innerHTML = `<p class="mono kicker">Run complete</p><div class="lg"><b class="mono">${f.k}</b><span>candidates shortlisted from ${f.pool} potentially novel (${esc(f.solver)}${f.optimal ? ', proved optimal' : ''})</span></div>
      <p class="tiny">Potentially novel means not found in the databases searched. Predictions are model estimates.</p>`;
  }

  function newDescent() {
    d?.dispose();
    d = createDescent($('#dc'), T(), { onStage, onDone });
    renderStages();
    $('#seeres').hidden = true;
    $('#idle').hidden = false;
    ledger.hidden = true;
    ['#pp', '#rs', '#sk'].forEach((s) => ($(s).disabled = true));
    d.reset();
    d.redraw();
  }

  function selectKey(k) {
    key = k;
    radios.forEach((r) => (r.checked = r.value === k));
    renderFacts();
    newDescent();
    history.replaceState(null, '', `#/discover/${k}`);
  }
  radios.forEach((r) => r.addEventListener('change', () => selectKey(r.value)));

  function setMode(m) {
    mode = m;
    $('#tabT').classList.toggle('on', m === 'target'); $('#tabS').classList.toggle('on', m === 'sequence');
    $('#tabT').setAttribute('aria-selected', m === 'target'); $('#tabS').setAttribute('aria-selected', m === 'sequence');
    $('#paneT').hidden = m !== 'target'; $('#paneS').hidden = m !== 'sequence';
    if (m === 'target') renderFacts(); else checkSeq();
  }
  $('#tabT').onclick = () => setMode('target');
  $('#tabS').onclick = () => setMode('sequence');

  function checkSeq() {
    const r = parseSequence($('#seq').value);
    const msg = $('#seqmsg');
    msg.className = 'seqmsg ' + (r.ok ? 'ok' : $('#seq').value.trim() ? 'bad' : '');
    if (!r.ok) {
      msg.textContent = r.msg;
      $('#facts').innerHTML = '';
    } else {
      msg.textContent = `Valid sequence: ${fmt(r.length)} residues, ${r.mass_kda.toFixed(1)} kDa (computed here).`;
      const top = Object.entries(r.comp).sort((a, b) => b[1] - a[1]).slice(0, 5).map(([k, v]) => `${k} ${(100 * v / r.length).toFixed(1)} %`).join(', ');
      $('#facts').innerHTML = `<p class="mono kicker">Computed from your sequence</p><dl class="kv"><div><dt>Length</dt><dd class="mono">${fmt(r.length)} aa</dd></div><div><dt>Mass</dt><dd class="mono">${r.mass_kda.toFixed(1)} kDa</dd></div><div><dt>Most common</dt><dd class="mono">${top}</dd></div></dl>
      <p class="tiny">Identifying the protein and loading its ChEMBL evidence needs the AffinityLens backend, which a static prototype does not include.</p>`;
    }
    $('#start').disabled = true;
    $('#start').textContent = 'Replay needs a demonstration target';
    $('#startnote').textContent = r.ok ? 'Choose a demonstration target to replay a real run.' : '';
  }
  $('#seq').addEventListener('input', checkSeq);

  $('#start').onclick = () => {
    if (mode !== 'target') return;
    $('#idle').hidden = true;
    ['#pp', '#rs', '#sk'].forEach((s) => ($(s).disabled = false));
    d.restart();
    $('#pp').textContent = 'Pause';
    $('.dcanvas').scrollIntoView({ behavior: reduced() ? 'auto' : 'smooth', block: isMobile() ? 'start' : 'center' });
  };
  $('#pp').onclick = () => { const p = d.toggle(); $('#pp').textContent = p ? 'Pause' : 'Resume'; };
  $('#rs').onclick = () => { $('#seeres').hidden = true; d.restart(); $('#pp').disabled = false; $('#pp').textContent = 'Pause'; };
  $('#sk').onclick = () => { d.skip(); onStage(7); };

  selectKey(key);
  const stop = observeReveals(root);
  return () => { d?.dispose(); stop(); };
}

/* ================================================================== RESULTS */
export function results(root, params) {
  const t = target(params[0]);
  const cands = t.candidates;
  const [lo, hi] = scaleOf(t);
  let sel = 0;
  const picked = new Set();
  const m = t.model;
  root.innerHTML = `
  <section class="res">
    <aside class="rlist">
      <p class="mono kicker">03 · Results</p>
      <h1 class="display rh">${lines(['Ten candidates', `for ${esc(short(t))}`])}</h1>
      <div class="tswitch" role="group" aria-label="Target">${D.targets.map((x) => `<a href="#/results/${x.key}" class="${x.key === t.key ? 'on' : ''}" ${x.key === t.key ? 'aria-current="page"' : ''}>${esc(short(x))}</a>`).join('')}</div>
      <p class="mono mstrip">Model: Spearman <b>${m.spearman.toFixed(2)}</b> [${ci(m.spearman_ci)}] · RMSE <b>${m.rmse.toFixed(2)}</b> [${ci(m.rmse_ci)}] ${esc(t.unit)}</p>
      <p class="tiny warn">Potency values are model estimates with a 90 % interval. They are not evidence of efficacy.</p>
      <ol class="rank" id="rank">
        ${cands.map((c, i) => `<li><button class="rrow" data-i="${i}" aria-pressed="${i === 0}">
          <span class="mono rk">${String(c.rank).padStart(2, '0')}</span>
          <span class="rm"><b class="mono">${esc(c.id)}</b><span class="mono rp"><em>${c.pred.toFixed(1)}</em> <small>(${c.low.toFixed(1)} to ${c.high.toFixed(1)})</small></span>${intervalBar(c, lo, hi)}</span>
          </button><label class="cmp"><input type="checkbox" data-c="${i}" aria-label="Compare ${esc(c.id)}"><span></span></label></li>`).join('')}
      </ol>
      <div class="tools">
        <button class="btn ghost sm" id="cmpBtn" disabled>Compare (select 2 to 4)</button>
        <button class="btn ghost sm" id="csv">Export CSV</button>
        <button class="btn ghost sm" id="json">Export JSON</button>
      </div>
      <p class="mono tiny" id="exnote"></p>
    </aside>

    <div class="rstage">
      <div class="molstage" id="molstage" tabindex="0" role="img" aria-label="Rotating computed 3D shape of the selected candidate. Drag to rotate; arrow keys also rotate.">
        <div class="mol-cap mono"><b id="mcId"></b><span>Computed 3D shape (${esc(cands[0].conformer.method)}). Not a binding pose.</span></div>
        <a class="btn primary sm open" id="openC" href="#">Open candidate</a>
        <p class="mono hint tiny">Drag to rotate · hover an atom</p>
      </div>
      <div class="car" aria-roledescription="carousel" aria-label="Candidates">
        <div class="car-head"><span class="mono" id="carpos"></span>
          <span class="car-btns"><button class="cb" id="prev" aria-label="Previous candidate"><svg viewBox="0 0 24 24" width="20" height="20"><path d="M15 5l-7 7 7 7" fill="none" stroke="currentColor" stroke-width="1.8"/></svg></button>
          <button class="cb" id="next" aria-label="Next candidate"><svg viewBox="0 0 24 24" width="20" height="20"><path d="M9 5l7 7-7 7" fill="none" stroke="currentColor" stroke-width="1.8"/></svg></button></span></div>
        <div class="car-view"><ul class="track" id="track">
          ${cands.map((c, i) => `<li class="card" data-i="${i}" aria-roledescription="slide" aria-label="${i + 1} of ${cands.length}">
            <button class="cardbtn" data-i="${i}" aria-label="Select ${esc(c.id)}">
              <span class="mono ch"><b>${String(c.rank).padStart(2, '0')}</b>${esc(c.id)}</span>
              <span class="plate" aria-hidden="true">${c.svg.replace(/<\?xml[^>]*\?>/, '')}</span>
              <span class="mono cp"><em>${esc(t.unit)} ${c.pred.toFixed(1)}</em> <small>90 % interval ${c.low.toFixed(1)} to ${c.high.toFixed(1)}</small></span>
              ${intervalBar(c, lo, hi)}
              <span class="mono tags"><i class="tag ok">${esc(noveltyText(c.novelty))}</i><i class="tag">Feasibility: ${esc(c.feasibility)}</i></span>
            </button></li>`).join('')}
        </ul></div>
        <p class="mono tiny">Use the buttons or the left and right arrow keys. Scrolling is never captured.</p>
      </div>
    </div>
  </section>

  <section class="band quality">
    <div class="wrap">
      <p class="mono kicker rv">How far to trust this list</p>
      <h2 class="display big rv">${lines(['Model quality,', 'stated plainly.'])}</h2>
      <div class="qgrid">
        <div class="qcard rv"><span class="mono ql">Rank agreement (Spearman)</span><b class="mono" data-count="${m.spearman}" data-dec="2">0</b><span class="mono qs">95 % CI ${ci(m.spearman_ci)}</span></div>
        <div class="qcard rv" style="--i:1"><span class="mono ql">Error (RMSE, ${esc(t.unit)})</span><b class="mono" data-count="${m.rmse}" data-dec="2">0</b><span class="mono qs">95 % CI ${ci(m.rmse_ci)}</span></div>
        <div class="qcard rv" style="--i:2"><span class="mono ql">Measured compounds used</span><b class="mono" data-count="${m.n_compounds}">0</b><span class="mono qs">${esc(t.evidence.source.split(',')[0])}</span></div>
      </div>
      <div class="bars rv">
        ${[['Model', m.rmse, ci(m.rmse_ci)], ['Nearest-neighbour baseline', m.rmse_nearest_neighbour_baseline, ''], ['Training-mean baseline', m.rmse_train_mean_baseline, '']]
          .map((b) => `<div class="brow"><span class="mono">${b[0]}</span><i style="--w:${(b[1] / m.rmse_train_mean_baseline) * 100}%"></i><b class="mono">${b[1].toFixed(2)}</b></div>`).join('')}
      </div>
      <p class="verdict rv">${m.beats_nearest_neighbour
        ? `The model's RMSE (${m.rmse.toFixed(2)}) is lower than the nearest-neighbour baseline (${m.rmse_nearest_neighbour_baseline.toFixed(2)}) and outside its own interval, so it adds value over copying the closest known compound.`
        : `The nearest-neighbour baseline (RMSE ${m.rmse_nearest_neighbour_baseline.toFixed(2)}) is about as accurate as the model (${m.rmse.toFixed(2)}, interval ${ci(m.rmse_ci)}). For this target the model's advantage over copying the closest known compound is not demonstrated.`}</p>
      <ul class="lim small">
        <li class="rv">Selection: ${t.stages[7].k} chosen from ${t.stages[7].pool} potentially novel compounds by the ${esc(t.stages[7].solver)} solver${t.stages[7].proved_optimal ? ' (proved optimal for its objective)' : ''}.</li>
        <li class="rv">${esc(NOVELTY_LONG)}</li>
        <li class="rv">3D shapes are computed conformers, not binding poses; no docking or interaction was calculated.</li>
      </ul>
    </div>
  </section>`;

  const molstage = $('#molstage'), track = $('#track'), cards = $$('.card', root);
  GL.setMode('mol', { rectEl: molstage, fit: 0.58 });
  const io = new IntersectionObserver(([e]) => GL.setActive(e.isIntersecting), { threshold: 0.02 });
  io.observe(molstage);
  GL.bindInteraction(molstage, { onHover: showTip });

  function place() {
    const view = $('.car-view', root);
    const cw = cards[0].offsetWidth + 16;
    const maxOff = Math.max(0, cards.length * cw - 16 - view.clientWidth);
    const off = Math.min(maxOff, Math.max(0, (sel - 0.0) * cw));
    track.style.transform = `translateX(${-off}px)`;
  }
  function select(i, { fromList = false } = {}) {
    sel = (i + cands.length) % cands.length;
    const c = cands[sel];
    $$('.rrow', root).forEach((b, k) => b.setAttribute('aria-pressed', k === sel));
    cards.forEach((el, k) => { el.classList.toggle('sel', k === sel); el.querySelector('button').tabIndex = k === sel ? 0 : -1; });
    $('#mcId').textContent = `${c.id} · rank ${c.rank}`;
    $('#openC').href = `#/candidate/${c.id}`;
    $('#carpos').textContent = `${String(sel + 1).padStart(2, '0')} / ${cands.length}`;
    GL.showMolecule(c);
    molstage.classList.remove('swap'); void molstage.offsetWidth; molstage.classList.add('swap');
    place();
  }
  $$('.rrow', root).forEach((b) => (b.onclick = () => select(+b.dataset.i)));
  $$('.cardbtn', root).forEach((b) => (b.onclick = () => select(+b.dataset.i)));
  $('#prev').onclick = () => select(sel - 1);
  $('#next').onclick = () => select(sel + 1);
  const onKey = (e) => {
    if (e.target.closest('input,textarea,select,dialog') || e.altKey || e.ctrlKey || e.metaKey) return;
    if (e.target === molstage) return;
    if (e.key === 'ArrowRight') { select(sel + 1); e.preventDefault(); }
    if (e.key === 'ArrowLeft') { select(sel - 1); e.preventDefault(); }
  };
  document.addEventListener('keydown', onKey);
  addEventListener('resize', place);

  // compare
  const chosen = () => [...picked].sort((a, b) => a - b).map((i) => cands[i]);
  const upd = () => {
    const n = picked.size;
    $('#cmpBtn').disabled = n < 2;
    $('#cmpBtn').textContent = n < 2 ? 'Compare (select 2 to 4)' : `Compare ${n}`;
    $$('.cmp input', root).forEach((cb) => (cb.disabled = n >= 4 && !cb.checked));
    $('#csv').textContent = n ? `Export CSV (${n})` : 'Export CSV';
    $('#json').textContent = n ? `Export JSON (${n})` : 'Export JSON';
    $('#exnote').textContent = n ? `Exports only the ${n} selected. Clear all boxes to export all ten.` : 'Exports all ten, built in your browser from the run data.';
  };
  $$('.cmp input', root).forEach((cb) => cb.addEventListener('change', () => { cb.checked ? picked.add(+cb.dataset.c) : picked.delete(+cb.dataset.c); upd(); }));
  $('#csv').onclick = () => exportCSV(t, picked.size ? chosen() : cands);
  $('#json').onclick = () => exportJSON(t, picked.size ? chosen() : cands);

  const dlg = document.createElement('dialog');
  dlg.className = 'cmpdlg';
  root.appendChild(dlg);
  $('#cmpBtn').onclick = () => {
    const cs = chosen();
    const rows = [['Predicted ' + t.unit, (c) => `${c.pred.toFixed(1)} <small>(90 % ${c.low.toFixed(1)} to ${c.high.toFixed(1)})</small>`], ['Novelty', (c) => esc(noveltyText(c.novelty))],
      ['Feasibility', (c) => esc(c.feasibility)], ['Molecular weight', (c) => c.mw], ['logP', (c) => c.logp], ['TPSA', (c) => c.tpsa], ['Synthetic accessibility (of 10)', (c) => c.sa],
      ['QED', (c) => c.qed], ['Nearest training similarity', (c) => c.nearest_training_similarity], ['Generated by', (c) => esc(c.method)]];
    dlg.innerHTML = `<form method="dialog"><header><h2 class="display">Compare ${cs.length} candidates</h2><button class="btn ghost sm" value="x">Close</button></header>
      <div class="cmpscroll"><table><thead><tr><th></th>${cs.map((c) => `<th scope="col"><span class="mono">${esc(c.id)}</span><div class="plate sm">${c.svg.replace(/<\?xml[^>]*\?>/, '')}</div></th>`).join('')}</tr></thead>
      <tbody>${rows.map((r) => `<tr><th scope="row">${r[0]}</th>${cs.map((c) => `<td class="mono">${r[1](c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>
      <p class="tiny">Predictions are model estimates, not efficacy. Similarity values are Tanimoto-style scores from the run.</p></form>`;
    dlg.showModal();
  };

  select(0);
  upd();
  const stop = observeReveals(root);
  return () => { io.disconnect(); stop(); document.removeEventListener('keydown', onKey); removeEventListener('resize', place); tip().classList.remove('on'); };
}

/* ================================================================== CANDIDATE */
export function candidate(root, params) {
  const found = findCandidate(params[0]) || { t: D.targets[0], c: D.targets[0].candidates[0] };
  const { t, c } = found;
  const idx = t.candidates.indexOf(c);
  const prev = t.candidates[(idx + t.candidates.length - 1) % t.candidates.length], next = t.candidates[(idx + 1) % t.candidates.length];
  const [lo, hi] = scaleOf(t);
  const cf = c.conformer;
  const hasStruct = !!t.structure;
  let view = '3d', style = 'ballstick', conf = 0;
  root.innerHTML = `
  <section class="cand">
    <div class="cstage" id="cstage" tabindex="0" role="img" aria-label="Computed 3D shape of ${esc(c.id)}. Drag to rotate, arrow keys rotate, plus and minus zoom.">
      <div class="flat" id="flat" hidden><div class="plate xl">${c.svg.replace(/<\?xml[^>]*\?>/, '')}</div></div>
    </div>
    <header class="chead">
      <a class="back mono" href="#/results/${t.key}">&larr; ${esc(short(t))} shortlist</a>
      <h1 class="display ch1">${lines([esc(c.id)])}</h1>
      <p class="mono tiny">Rank ${c.rank} of ${t.candidates.length} · ${esc(t.name)}</p>
      <p class="caution" id="caution"><b class="mono">Computed shape, not a pose.</b> ${esc(cf.method)} conformer of the isolated molecule. It says nothing about how or whether this compound binds the target.</p>
    </header>
    <div class="cbottom"><p class="mono ccap tiny" id="ccap"></p><div class="ctools" role="toolbar" aria-label="Viewer controls">
      <div class="seg" role="group" aria-label="Dimension"><button id="v3" class="on" aria-pressed="true">3D</button><button id="v2" aria-pressed="false">2D</button></div>
      <div class="seg" role="group" aria-label="Style" id="styles"><button data-s="ballstick" class="on" aria-pressed="true">Ball and stick</button><button data-s="sticks" aria-pressed="false">Sticks</button><button data-s="spacefill" aria-pressed="false">Space-filling</button></div>
      ${cf.confs.length > 1 ? `<div class="seg" role="group" aria-label="Conformer" id="confs">${cf.confs.map((_, i) => `<button data-c="${i}" class="${i === 0 ? 'on' : ''}" aria-pressed="${i === 0}" title="Relative ${esc(cf.method)} energy ${cf.rel_energy[i]}">Conformer ${i + 1}</button>`).join('')}</div>` : ''}
      <div class="seg" id="zoomseg" role="group" aria-label="Zoom and reset"><button id="zo" aria-label="Zoom out">-</button><button id="zi" aria-label="Zoom in">+</button><button id="zr">Reset</button></div>
      <button class="seg-solo" id="factsBtn" aria-expanded="true" aria-controls="facts">Facts</button>
    </div></div>
    <aside class="facts open" id="facts" aria-label="Molecular facts">
      <div class="facts-in">
        <p class="mono kicker">Predicted potency · model estimate</p>
        <div class="bigp"><b class="display" data-count="${c.pred}" data-dec="1">0</b><span class="mono">${esc(t.unit)}</span></div>
        ${intervalBar(c, lo, hi)}
        <p class="mono tiny">90 % interval ${c.low.toFixed(2)} to ${c.high.toFixed(2)} · model spread ${c.spread}. Estimate on the scale ${lo} to ${hi}; not a measurement and not efficacy.</p>
        <h3 class="mono kicker">Status</h3>
        <ul class="status"><li><i class="tag ok">${esc(noveltyText(c.novelty))}</i><span>${esc(NOVELTY_LONG)}</span></li><li><i class="tag">Feasibility: ${esc(c.feasibility)}</i><span>Passed the structure rules (alerts, synthetic accessibility, element support).</span></li></ul>
        <h3 class="mono kicker">Why it ranked here</h3>
        <p>${esc(c.why)}</p>
        <p class="tiny">Generated by: ${esc(c.method)}.</p>
        <h3 class="mono kicker">Molecular facts</h3>
        <dl class="kv"><div><dt>Molecular weight</dt><dd class="mono">${c.mw}</dd></div><div><dt>logP</dt><dd class="mono">${c.logp}</dd></div><div><dt>TPSA</dt><dd class="mono">${c.tpsa}</dd></div>
          <div><dt>QED</dt><dd class="mono">${c.qed}</dd></div><div><dt>Synthetic accessibility</dt><dd class="mono">${c.sa} of 10</dd></div>
          <div><dt>Heavy atoms</dt><dd class="mono">${cf.atoms.length}</dd></div>
          <div><dt>Nearest training compound</dt><dd class="mono">${c.nearest_training_similarity}</dd></div>
          <div><dt>Nearest shortlisted</dt><dd class="mono">${c.nearest_shortlisted_similarity}</dd></div></dl>
        <p class="mono smiles" title="SMILES">${esc(c.smiles)}</p>
        <div class="row"><button class="btn ghost sm" id="copy">Copy SMILES</button><button class="btn ghost sm" id="one">Export JSON</button></div>
        <h3 class="mono kicker">Limitations</h3>
        <ul class="lim small"><li>The potency number is a model output with the interval shown. ${t.model.beats_nearest_neighbour ? '' : 'A nearest-neighbour baseline is about as accurate for this target.'}</li>
          <li>The 3D shape is one of ${cf.confs.length} computed conformers; none is a binding pose.</li><li>"Potentially novel" reflects the databases searched, not an exhaustive search.</li><li>Nothing here has been synthesised or tested.</li></ul>
        <h3 class="mono kicker">Target protein</h3>
        ${hasStruct ? `<p class="tiny">The experimental structure of the target with its own crystallised ligand is shown separately; this candidate is never placed in it.</p><a class="btn ghost sm" href="#/protein">View the target protein (PDB ${esc(t.structure.pdb_id)})</a>` : '<p class="tiny">No experimental structure was exported for this target in this prototype.</p>'}
        <nav class="pn"><a href="#/candidate/${prev.id}" class="mono">&larr; ${esc(prev.id)}</a><a href="#/candidate/${next.id}" class="mono">${esc(next.id)} &rarr;</a></nav>
      </div>
    </aside>
  </section>`;

  const stage = $('#cstage'), facts = $('#facts'), flat = $('#flat');
  GL.setMode('mol', { rectEl: stage });
  GL.showMolecule(c);
  GL.bindInteraction(stage, { onHover: showTip });
  const io = new IntersectionObserver(([e]) => GL.setActive(e.isIntersecting), { threshold: 0 });
  io.observe(stage);
  const caption = () => ($('#ccap').textContent = view === '2d' ? '2D depiction from the molecular graph.' : `Conformer ${conf + 1} of ${cf.confs.length}, relative ${cf.method} energy ${cf.rel_energy[conf]}. Computed, not experimental.`);
  caption();

  const setView = (v) => {
    view = v;
    $('#v3').classList.toggle('on', v === '3d'); $('#v2').classList.toggle('on', v === '2d');
    $('#v3').setAttribute('aria-pressed', v === '3d'); $('#v2').setAttribute('aria-pressed', v === '2d');
    flat.hidden = v !== '2d';
    $('#zoomseg').style.visibility = v === '2d' ? 'hidden' : '';
    $('#styles').style.visibility = $('#confs')?.style && (v === '2d') ? 'hidden' : '';
    if ($('#confs')) $('#confs').style.visibility = v === '2d' ? 'hidden' : '';
    if (v === '2d') { GL.setMode('ambient'); } else { GL.setMode('mol', { rectEl: stage }); GL.showMolecule(c, { confIndex: conf, style }); }
    caption();
  };
  $('#v3').onclick = () => setView('3d'); $('#v2').onclick = () => setView('2d');
  $$('#styles button', root).forEach((b) => (b.onclick = () => {
    style = b.dataset.s;
    $$('#styles button', root).forEach((x) => { x.classList.toggle('on', x === b); x.setAttribute('aria-pressed', x === b); });
    GL.showMolecule(c, { confIndex: conf, style });
  }));
  $$('#confs button', root).forEach((b) => (b.onclick = () => {
    conf = +b.dataset.c;
    $$('#confs button', root).forEach((x) => { x.classList.toggle('on', x === b); x.setAttribute('aria-pressed', x === b); });
    GL.showMolecule(c, { confIndex: conf, style });
    caption();
  }));
  $('#zi').onclick = () => GL.zoom(0.85); $('#zo').onclick = () => GL.zoom(1.18); $('#zr').onclick = () => GL.resetView();
  const setFacts = (open) => { facts.classList.toggle('open', open); $('#factsBtn').setAttribute('aria-expanded', open); document.body.classList.toggle('facts-open', open); };
  $('#factsBtn').onclick = () => setFacts(!facts.classList.contains('open'));
  setFacts(!isMobile());
  $('#copy').onclick = (e) => { navigator.clipboard?.writeText(c.smiles); e.target.textContent = 'Copied'; setTimeout(() => (e.target.textContent = 'Copy SMILES'), 1400); };
  $('#one').onclick = () => exportJSON(t, [c]);
  $('.facts-in', root).scrollTop = 0;
  const stop = observeReveals(root);
  setTimeout(() => $$('[data-count]', root).forEach((n) => { if (!n.dataset.done) { n.dataset.done = 1; countUp(n, +n.dataset.count, { dec: 1, dur: 1200 }); } }), 400);
  return () => { io.disconnect(); stop(); document.body.classList.remove('facts-open'); tip().classList.remove('on'); };
}

/* ================================================================== PROTEIN */
export function protein(root) {
  const t = D.targets[0], s = t.structure;
  root.innerHTML = `
  <section class="cand prot">
    <div class="cstage" id="pstage" tabindex="0" role="img" aria-label="Experimental C-alpha trace of the SARS-CoV-2 main protease with its crystallised ligand. Drag to rotate."></div>
    <header class="chead">
      <a class="back mono" href="#/results/${t.key}">&larr; ${esc(short(t))} shortlist</a>
      <h1 class="display ch1">${lines([`PDB ${esc(s.pdb_id)}`])}</h1>
      <p class="mono tiny">${esc(t.name)}</p>
      <p class="caution"><b class="mono">Experimental structure of the target with its own ligand.</b> The amber molecule is ${esc(s.ligand_id)}, crystallised with the protein. It is not an AffinityLens candidate and no candidate is docked here.</p>
    </header>
    <div class="cbottom"><p class="mono ccap tiny">C-alpha trace of every second residue (${s.ca.length} points of ${s.n_residues}), drawn as glowing particles along a spline through them.</p><div class="ctools" role="toolbar" aria-label="Viewer controls">
      <div class="seg" role="group" aria-label="Layers"><button id="tp" class="on" aria-pressed="true">Pocket atoms</button><button id="tl" class="on" aria-pressed="true">Crystallised ligand</button></div>
      <div class="seg" role="group"><button id="zo" aria-label="Zoom out">-</button><button id="zi" aria-label="Zoom in">+</button><button id="zr">Reset</button></div>
      <button class="seg-solo" id="factsBtn" aria-expanded="true" aria-controls="facts">Facts</button>
    </div></div>
    <aside class="facts open" id="facts" aria-label="Structure facts"><div class="facts-in">
      <p class="mono kicker">Experimental structure</p>
      <p>${esc(s.title)}</p>
      <dl class="kv">
        <div><dt>PDB entry</dt><dd class="mono">${esc(s.pdb_id)}</dd></div><div><dt>Method</dt><dd class="mono">${esc(s.method.toLowerCase())}</dd></div>
        <div><dt>Resolution</dt><dd class="mono">${s.resolution} Å</dd></div><div><dt>Chain</dt><dd class="mono">${esc(s.chain)}</dd></div>
        <div><dt>Residues</dt><dd class="mono">${s.n_residues}</dd></div><div><dt>Pocket residues</dt><dd class="mono">${s.n_pocket_residues}</dd></div>
        <div><dt>Largest extent</dt><dd class="mono">${s.max_extent} Å</dd></div><div><dt>Sequence identity to target</dt><dd class="mono">${(s.identity * 100).toFixed(0)} %</dd></div>
        <div><dt>Ligand</dt><dd class="mono">${esc(s.ligand_id)}</dd></div></dl>
      <p class="tiny">${esc(s.ligand_name)}</p>
      <h3 class="mono kicker">What this is not</h3>
      <ul class="lim small"><li>It does not show how any AffinityLens candidate binds.</li><li>The ligand is the molecule found in the crystal, not a prediction.</li></ul>
      <a class="btn ghost sm" href="#/results/${t.key}">See the shortlist for this target</a>
    </div></aside></section>`;
  const stage = $('#pstage'), facts = $('#facts');
  GL.setMode('protein', { rectEl: stage });
  GL.bindInteraction(stage, {});
  const io = new IntersectionObserver(([e]) => GL.setActive(e.isIntersecting), { threshold: 0 });
  io.observe(stage);
  const parts = { showPocket: true, showLigand: true };
  const tog = (id, k) => ($(id).onclick = (e) => { parts[k] = !parts[k]; e.currentTarget.classList.toggle('on', parts[k]); e.currentTarget.setAttribute('aria-pressed', parts[k]); GL.setProteinParts(parts); });
  tog('#tp', 'showPocket'); tog('#tl', 'showLigand');
  $('#zi').onclick = () => GL.zoom(0.85); $('#zo').onclick = () => GL.zoom(1.18); $('#zr').onclick = () => GL.resetView();
  const setFacts = (open) => { facts.classList.toggle('open', open); $('#factsBtn').setAttribute('aria-expanded', open); document.body.classList.toggle('facts-open', open); };
  $('#factsBtn').onclick = () => setFacts(!facts.classList.contains('open'));
  setFacts(!isMobile());
  return () => { io.disconnect(); document.body.classList.remove('facts-open'); };
}

/* ================================================================== METHODS */
const METHODS = [
  { slug: 'evaluation', n: '01', title: 'Model evaluation', preview: false, blurb: 'Rank agreement and error against baselines, per target.' },
  { slug: 'qubo', n: '02', title: 'QUBO optimiser', preview: false, blurb: 'How ten varied candidates are chosen from the pool.' },
  { slug: 'datasets', n: '03', title: 'Datasets', preview: false, blurb: 'What measured evidence each model learned from.' },
  { slug: 'uncertainty', n: '04', title: 'Uncertainty', preview: true, blurb: 'What the 90 % interval means and does not mean.' },
  { slug: 'benchmarks', n: '05', title: 'Benchmarks', preview: true, blurb: 'Planned public benchmark results. Not run in this prototype.' },
  { slug: 'limits', n: '06', title: 'Methods and limits', preview: true, blurb: 'The pipeline in order, and what it cannot claim.' },
];

export function methods(root, params) {
  const slug = METHODS.some((m) => m.slug === params[0]) ? params[0] : METHODS[0].slug;
  const cur = METHODS.find((m) => m.slug === slug);
  const body = {
    evaluation: () => `<p class="lede">Models are scored on held-out scaffolds (compounds whose core structure was not seen in training), so the numbers are not flattered by near-duplicates. Source: exported runs.</p>
      <div class="tscroll"><table class="dt"><thead><tr><th>Target</th><th>Compounds</th><th>Spearman [95 % CI]</th><th>RMSE [95 % CI]</th><th>Nearest-neighbour RMSE</th><th>Training-mean RMSE</th><th>Beats nearest neighbour</th></tr></thead><tbody>
      ${D.targets.map((t) => `<tr><th scope="row">${esc(short(t))}</th><td class="mono">${fmt(t.model.n_compounds)}</td><td class="mono">${t.model.spearman.toFixed(2)} [${ci(t.model.spearman_ci)}]</td><td class="mono">${t.model.rmse.toFixed(2)} [${ci(t.model.rmse_ci)}]</td><td class="mono">${t.model.rmse_nearest_neighbour_baseline.toFixed(2)}</td><td class="mono">${t.model.rmse_train_mean_baseline.toFixed(2)}</td><td class="mono">${t.model.beats_nearest_neighbour ? 'Yes' : 'No'}</td></tr>`).join('')}</tbody></table></div>
      <p class="verdict">The model beats the nearest-neighbour baseline for ${D.targets.filter((t) => t.model.beats_nearest_neighbour).length} of ${D.targets.length} targets. Where it does not, its error is within the interval of simply copying the closest known compound.</p>`,
    qubo: () => {
      const c = D.targets[0].stages[7].config;
      return `<p class="lede">Choosing the ten best-scoring compounds would give ten near-copies of one scaffold. The selector instead chooses a set that scores well and is structurally varied, written as a quadratic unconstrained binary optimisation (QUBO) problem.</p>
      <dl class="kv wide">${Object.entries(c).map(([k, v]) => `<div><dt class="mono">${esc(k)}</dt><dd class="mono">${esc(v)}</dd></div>`).join('')}</dl>
      <p class="tiny mono">Configuration exported with the runs. Solver: ${esc(D.targets[0].stages[7].solver)}; proved optimal in all four runs: ${D.targets.every((t) => t.stages[7].proved_optimal) ? 'yes' : 'no'}.</p>
      <div class="tscroll"><table class="dt"><thead><tr><th>Target</th><th>Pool</th><th>Chosen</th></tr></thead><tbody>${D.targets.map((t) => `<tr><th scope="row">${esc(short(t))}</th><td class="mono">${t.stages[7].pool}</td><td class="mono">${t.stages[7].k}</td></tr>`).join('')}</tbody></table></div>
      <p class="tiny">Design preview: the explanatory text is a plain-language summary, not the objective function.</p>`;
    },
    datasets: () => `<p class="lede">Each model learns only from measured biochemical activities in ChEMBL (CC BY-SA 3.0) with exact values. Records for other targets, invalid structures and potential duplicates are excluded.</p>
      <div class="tscroll"><table class="dt"><thead><tr><th>Target</th><th>Records</th><th>Kept compounds</th><th>Excluded: duplicate</th><th>Excluded: invalid</th><th>Replicates disagree &gt; 1 log</th></tr></thead><tbody>
      ${D.targets.map((t) => { const e = t.evidence; return `<tr><th scope="row">${esc(short(t))}</th><td class="mono">${fmt(e.records)}</td><td class="mono">${fmt(e.compounds)}</td><td class="mono">${fmt(e.excluded_potential_duplicate)}</td><td class="mono">${fmt(e.excluded_invalid_smiles)}</td><td class="mono">${fmt(e.compounds_replicates_disagree_over_1_log)} of ${fmt(e.compounds_with_replicates)}</td></tr>`; }).join('')}</tbody></table></div>
      <p class="tiny">Novelty is checked against ChEMBL and PubChem. Not found there does not mean never made.</p>`,
    uncertainty: () => `<p class="lede">Every predicted potency has a 90 % interval. A wide interval means the model is extrapolating; a narrow one does not guarantee accuracy.</p>
      <div class="uvis">${D.targets[0].candidates.slice(0, 6).map((c) => `<div><span class="mono">${esc(c.id)}</span>${intervalBar(c, ...scaleOf(D.targets[0]))}<b class="mono">${c.pred.toFixed(1)} (${c.low.toFixed(1)} to ${c.high.toFixed(1)})</b></div>`).join('')}</div>
      <p class="tiny">Real intervals for the first six ${esc(short(D.targets[0]))} candidates. Interpretation text is a design preview.</p>`,
    benchmarks: () => `<p class="lede">Design preview. No public benchmark has been run for this prototype, so no benchmark figures are shown.</p>
      <ul class="lim small"><li>Planned: held-out scaffold splits per target, reported with confidence intervals.</li><li>Planned: comparison against fingerprint nearest-neighbour and mean baselines (those baselines are already reported under Model evaluation).</li></ul>`,
    limits: () => `<p class="lede">Design preview. The pipeline in the order it runs:</p>
      <ol class="steps">${D.targets[0].stages.map((s) => `<li><b>${esc(s.stage)}</b></li>`).join('')}</ol>
      <ul class="lim small"><li>Predictions are estimates, not evidence of efficacy.</li><li>Conformers are computed shapes, not binding poses.</li><li>Novelty means not found in the databases searched.</li><li>Targets without enough measured compounds are not supported.</li></ul>`,
  };
  root.innerHTML = `
  <section class="meth">
    <header class="vhead"><p class="mono kicker">05 · Research and methods</p><h1 class="display">${lines(['The machinery,', 'laid open.'])}</h1></header>
    <div class="meth-grid">
      <nav class="mlist" aria-label="Research and methods">
        <ul>${METHODS.map((m) => `<li><a href="#/methods/${m.slug}" ${m.slug === slug ? 'aria-current="page" class="on"' : ''}><span class="mono n">${m.n}</span><b class="display">${m.title}</b><span class="d">${m.blurb}</span><i class="tag ${m.preview ? '' : 'ok'}">${m.preview ? 'Design preview' : 'Exported data'}</i></a></li>`).join('')}</ul>
      </nav>
      <article class="mbody"><p class="mono kicker">${cur.n} · ${cur.preview ? 'Design preview' : 'Exported data'}</p><h2 class="display">${cur.title}</h2>${body[slug]()}</article>
    </div>
  </section>`;
  GL.setMode('ambient');
  return () => {};
}
