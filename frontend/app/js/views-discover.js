import { D, T, f1, f2, nf, esc } from "./charts.js";
import { state, setTarget, $, $$, reduce, arrow } from "./core.js";
import { runLive, api } from "./live.js";

const AA = "ACDEFGHIKLMNPQRSTVWYXBZUO";
const MASS = { A: 71.079, R: 156.188, N: 114.104, D: 115.089, C: 103.145, E: 129.116, Q: 128.131, G: 57.052, H: 137.141, I: 113.160, L: 113.160, K: 128.174, M: 131.193, F: 147.177, P: 97.117, S: 87.078, T: 101.105, W: 186.213, Y: 163.176, V: 99.133 };

export function checkSequence(raw) {
  const lines = raw.split(/\r?\n/).filter((l) => !l.startsWith(">"));
  const seq = lines.join("").replace(/[\s\d*-]/g, "").toUpperCase();
  if (!seq) return { ok: false, msg: "" };
  const bad = [...new Set([...seq].filter((c) => !AA.includes(c)))];
  if (bad.length) return { ok: false, msg: `Letters that are not amino acids: ${bad.join(", ")}. Use the one-letter codes (A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y).` };
  if (seq.length < 20) return { ok: false, msg: `Too short (${seq.length} residues). A sequence needs at least 20.` };
  if (seq.length > 5000) return { ok: false, msg: `Too long (${nf(seq.length)} residues). The limit is 5,000.` };
  const mass = [...seq].reduce((a, c) => a + (MASS[c] || 110), 18.015) / 1000;
  return { ok: true, seq, len: seq.length, mass };
}

function stepsFor(t) {
  const S = (n) => t.stages.find((s) => s.stage.startsWith(n));
  const ev = S("Load"), ge = S("Generate"), va = S("Validate"), no = S("Check novelty"), ra = S("Rank");
  const rej = Object.entries(va.rejected_by || {}), synth = rej.filter(([k]) => k.startsWith("hard to synthesise")).reduce((a, [, v]) => a + v, 0);
  const other = rej.filter(([k]) => !k.startsWith("hard to synthesise")).map(([k, v]) => `${v} &times; ${esc(k)}`);
  const m = t.model;
  return t.stages.map((s) => {
    const o = { title: s.stage, secs: s.seconds, lines: [esc(s.detail)], hand: "" };
    if (s === ev) {
      o.lines = [esc(s.detail) + ".", `${nf(s.records)} measurement records read. ${nf(s.excluded_assay_not_for_target)} set aside because the assay was not for this target, ${nf(s.excluded_potential_duplicate)} as potential duplicates, ${s.excluded_invalid_smiles} with invalid structures. ${nf(s.compounds_with_replicates)} compounds were measured more than once; for ${nf(s.compounds_replicates_disagree_over_1_log)} of them the replicates disagree by more than one log unit.`];
      o.hand = `median measured active: ${s.median_pact} ${t.unit}`;
    } else if (s.stage.startsWith("Train")) {
      o.lines = [`Scaffold-grouped check on ${nf(m.n_compounds)} compounds: Spearman ${f2(m.spearman)} [${f2(m.spearman_ci[0])}, ${f2(m.spearman_ci[1])}], RMSE ${f2(m.rmse)} [${f2(m.rmse_ci[0])}, ${f2(m.rmse_ci[1])}].`, `Baselines: predicting the mean gives RMSE ${f2(m.rmse_train_mean_baseline)}; copying the nearest measured compound gives ${f2(m.rmse_nearest_neighbour_baseline)}. ${m.beats_nearest_neighbour ? "The model beats the nearest-neighbour baseline." : "The model does <b>not</b> beat the nearest-neighbour baseline."}`];
      o.hand = `status: ${m.status}`;
    } else if (s === ge) {
      o.lines = [`${nf(s.generated)} candidate structures made by analogue edits and fragment recombination.`, `${nf(s.invalid)} invalid, ${nf(s.duplicate)} duplicates, leaving ${nf(s.unique_valid)} unique valid structures.`];
    } else if (s === va) {
      const pass = va.detail.match(/(\d+) pass, (\d+) rejected/);
      o.lines = [`${nf(+pass[1])} pass the structure rules; ${nf(+pass[2])} rejected.`, `${nf(synth)} were rejected as hard to synthesise (SA score above 6)${other.length ? "; also " + other.join(", ") : ""}.`];
    } else if (s === no) {
      const c = s.counts;
      o.lines = [esc(s.detail.replace(/_/g, " ")) + ".", `Searched ChEMBL and PubChem. &ldquo;Potentially novel&rdquo; means not found in those databases; it is not proof of novelty.`];
    } else if (s === ra) {
      o.lines = [`${ra.k} selected from ${ra.pool} potentially novel candidates, trading predicted potency against similarity so the list stays varied.`, `Solver: ${esc(ra.solver)}${ra.proved_optimal ? ", proved optimal" : ""}. Weights: kappa ${ra.config.kappa}, lambda ${ra.config.lam}, tau ${ra.config.tau}.`];
    }
    return o;
  });
}

export function discover(key) {
  if (!T(key)) key = state.target;
  const html = `
<section data-toc="Set-up" id="setup">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Discover</span><span>Laboratory notebook</span></div>
  <div class="g"><div style="grid-column:1/10"><h1 class="dh split" style="font-size:clamp(3rem,7.4vw,7.4rem)"><span class="ln">Open the</span> <span class="ln"><em>notebook.</em></span></h1></div>
  <div style="grid-column:1/8;margin-top:22px" class="rv" data-io><p class="stand">Choose a target protein. The protocol then writes itself, one numbered step at a time.</p></div></div>
</section>

<div class="nb" id="nbwrap">
  <section class="rv" data-io data-toc="Choose a target" id="choose">
    <div class="pastebox">
      <label class="paste__h" for="seq">Paste a protein sequence</label>
      <textarea class="seq seq--big" id="seq" rows="6" spellcheck="false" placeholder="&gt;optional FASTA header&#10;MKTAYIAKQRQISFVKSHFSRQ..." aria-describedby="seqmsg"></textarea>
      <p class="msg" id="seqmsg" role="status"></p>
      <div class="identrow"><button class="btn btn--sm" id="ident" type="button" disabled>Identify the protein</button></div>
      <div id="identOut" class="identout" aria-live="polite"></div>
    </div>
    <p class="k" style="margin:30px 0 10px">Or choose a target</p>
    <fieldset style="border:0;padding:0;margin:0"><legend class="sr" style="position:absolute;left:-999px">Demonstration targets</legend>
    <ul class="choice" id="choice">${D.targets.map((t, i) => `<li><label><input type="radio" name="tg" value="${t.key}" ${t.key === key ? "checked" : ""}><span class="l">${"ABCDEFGH"[i]}.</span><div><b>${esc(t.name.replace(/\s*\(.*$/, ""))}</b><small>${esc(t.disease)} &middot; UniProt ${t.accession} &middot; ${esc(t.organism.replace(/\s*\(.*$/, "").replace(/ group.*/, ""))}</small></div><span class="c num">${nf(t.model.n_compounds)} cpds</span></label></li>`).join("")}</ul></fieldset>
    <div id="facts" hidden></div>
    <div class="replay-ctl"><button class="btn" id="go" type="button">Start the search ${arrow}</button><button class="btn btn--ghost btn--sm" id="replay" type="button">Replay the last saved run</button><button class="btn btn--ghost btn--sm" id="skip" type="button" hidden>Write all steps now</button><button class="btn btn--ghost btn--sm" id="cancel" type="button" hidden>Cancel the search</button></div>
    <p class="note" id="gonote" style="margin-top:10px"></p>
  </section>

  <section class="nbpage rv" style="--d:2" data-io data-toc="The protocol" id="protocol" aria-live="polite" aria-label="Protocol notebook">
    <div class="nbhead"><span id="nbTitle">Protocol</span><span id="nbRun" style="color:var(--mute);font-weight:500"></span></div>
    <div class="progress-rule" aria-hidden="true"><i id="pr"></i></div>
    <div id="steps"></div>
    <div id="tally" class="tally"></div>
    <div id="done" hidden></div>
  </section>
</div>`;
  const css = `<style>
  .tally{display:grid;grid-template-columns:repeat(3,1fr);gap:0;margin:22px 0 0 clamp(26px,4vw,44px);border-top:2px solid var(--ink);background:#f8f5ec}
  .tally div{padding:10px 8px 10px 0;border-bottom:1px solid var(--hair)}
  .tally b{display:block;font:300 1.9rem/1 var(--f-display);font-variation-settings:"opsz" 100,"SOFT" 40;letter-spacing:-.03em;font-variant-numeric:tabular-nums}
  .tally span{font:500 10px/1.3 var(--f-ui);letter-spacing:.1em;text-transform:uppercase;color:var(--mute)}
  .tally .on b{color:var(--red)}
  @media(max-width:520px){.tally{margin-left:0}}</style>`;

  function mount(root) {
    const timers = new Set(); let runId = 0;
    const after = (ms, fn) => { const id = setTimeout(() => { timers.delete(id); fn(); }, ms); timers.add(id); };
    const stop = () => { timers.forEach(clearTimeout); timers.clear(); runId++; };
    const rp = $("#replay", root), ident = $("#ident", root), identOut = $("#identOut", root);
    let identTarget = null;
    const seqEl = $("#seq", root), msg = $("#seqmsg", root), go = $("#go", root), skip = $("#skip", root), gonote = $("#gonote", root);
    let cur = key, custom = null;

    const factsFor = (t) => `<dl class="facts"><dt>Protein</dt><dd>${esc(t.name)}</dd><dt>Disease area</dt><dd>${esc(t.disease)}</dd><dt>Organism</dt><dd>${esc(t.organism)}</dd><dt>Identifiers</dt><dd>UniProt ${t.accession} &middot; ChEMBL ${t.chembl}</dd><dt>Sequence</dt><dd>${t.profile.length} residues &middot; ${f1(t.profile.mass_kda)} kDa &middot; pI ${t.profile.pi}</dd><dt>Evidence</dt><dd>${nf(t.model.n_compounds)} measured compounds (${esc(t.evidence.measurement)}); median ${t.evidence.median_pact} ${t.unit}</dd></dl>
      <div class="bars" role="img" aria-label="Residue composition: ${Object.entries(t.profile.groups).map(([k, v]) => k + " " + v + "%").join(", ")}">${Object.values(t.profile.groups).map((v) => `<i style="width:${v}%"></i>`).join("")}</div>
      <div class="legend" style="margin:0 0 12px">${Object.entries(t.profile.groups).map(([k, v], i) => `<span><i class="sw" style="width:10px;background:${["#16130f", "#2e5b84", "#d63a1f", "#bad3e6"][i]}"></i>${k} ${v}%</span>`).join("")}</div>
      <p class="note">${esc(t.rationale)}</p>`;
    const renderSteps = (t) => {
      $("#nbTitle", root).textContent = `Protocol · ${t.name.replace(/\s*\(.*$/, "")}`;
      $("#nbRun", root).textContent = `recorded run ${t.run}`;
      $("#steps", root).innerHTML = stepsFor(t).map((s, i) => `<div class="step pending" data-i="${i}"><h3><i>${i + 1}</i>${esc(s.title)}</h3><div class="body" hidden><p class="ink">${s.lines.join("</p><p class=\"ink\">")}</p>${s.hand ? `<p class="hand ink">${esc(s.hand)}</p>` : ""}<p class="meta">Recorded duration ${s.secs < 1 ? s.secs.toFixed(2) : f1(s.secs)} s</p></div></div>`).join("");
      $("#pr", root).parentElement.style.setProperty("--pr", 0); $("#pr", root).style.setProperty("--pr", 0); $("#pr", root).parentElement.style.setProperty("--pr", 0);
      $("#done", root).hidden = true;
      tally(t, -1);
    };
    const tally = (t, upto) => {
      const S = (n) => t.stages.find((s) => s.stage.startsWith(n)), ge = S("Generate"), va = S("Validate"), no = S("Check novelty"), ra = S("Rank");
      const pass = +va.detail.match(/(\d+) pass/)[1], rej = +va.detail.match(/(\d+) rejected/)[1], chk = Object.values(no.counts).reduce((a, b) => a + b, 0);
      const idx = (n) => t.stages.indexOf(S(n));
      const cells = [["Generated", ge.generated, idx("Generate")], ["Unique valid", ge.unique_valid, idx("Generate")], ["Rejected", rej, idx("Validate")], ["Scored", pass, idx("Predict")], ["Novelty checked", chk, idx("Check novelty")], ["Shortlisted", ra.k, idx("Rank")]];
      $("#tally", root).innerHTML = cells.map(([l, v, at]) => `<div data-at="${at}" class="${upto >= at ? "on" : ""}"><b data-v="${v}">${upto >= at ? nf(v) : "&ndash;"}</b><span>${l}</span></div>`).join("");
      $("#tally", root).dataset.at = upto;
    };
    const count = (el, v) => { if (reduce) { el.textContent = nf(v); return; } const t0 = performance.now(); const f = (n) => { const p = Math.min(1, (n - t0) / 900); el.textContent = nf(Math.round(v * (1 - Math.pow(1 - p, 3)))); if (p < 1) requestAnimationFrame(f); }; requestAnimationFrame(f); };

    function setTargetKey(k) {
      stop(); cur = k; custom = null; setTarget(k);
      const t = T(k);
      $("#facts", root).innerHTML = factsFor(t);
      renderSteps(t);
      identTarget = null; identOut.innerHTML = ""; ident.disabled = true;
      go.disabled = false; rp.disabled = false; skip.hidden = true;
      gonote.textContent = "Runs the full search on this computer: train, generate, check, rank. It takes several minutes.";
      history.replaceState(null, "", `#/discover?t=${k}`);
    }

    function run() {
      stop(); const my = runId; const t = T(cur); renderSteps(t);
      const steps = stepsFor(t), stepEls = $$(".step", root);
      rp.disabled = true; go.disabled = true; skip.hidden = false;
      const writeAll = () => { stop(); stepEls.forEach((el) => { el.classList.remove("pending", "writing"); el.classList.add("done"); $(".body", el).hidden = false; }); $("#pr", root).style.setProperty("--pr", 1); tally(t, steps.length); finish(t); };
      skip.onclick = writeAll;
      if (reduce) { writeAll(); return; }
      let i = 0;
      const next = () => {
        if (my !== runId) return;
        if (i >= steps.length) { finish(t); return; }
        const el = stepEls[i], s = steps[i];
        el.classList.remove("pending"); el.classList.add("writing"); $(".body", el).hidden = false;
        const dur = Math.min(2.4, 0.9 + Math.log10(1 + s.secs) * 0.55);
        el.style.setProperty("--wt", dur + "s");
        $$(".ink", el).forEach((p, k) => { p.style.clipPath = "inset(0 100% 0 0)"; void p.offsetWidth; p.style.transition = `clip-path ${dur * 0.9}s steps(${Math.max(12, Math.round(p.textContent.length / 3))}) ${k * 0.35}s`; p.style.clipPath = "inset(0 0 0 0)"; });
        el.scrollIntoView({ block: "center", behavior: "smooth" });
        $("#pr", root).style.setProperty("--pr", (i + 0.5) / steps.length);
        tally(t, i);
        $$("#tally div", root).forEach((d) => { if (+d.dataset.at === i) count(d.firstChild, +d.firstChild.dataset.v); });
        after(dur * 1000 + 500, () => { el.classList.remove("writing"); el.classList.add("done"); $("#pr", root).style.setProperty("--pr", (i + 1) / steps.length); i++; next(); });
      };
      next();
    }
    function finish(t) {
      go.disabled = false; rp.disabled = false; skip.hidden = true;
      const d = $("#done", root); d.hidden = false;
      d.innerHTML = `<p class="stamp">Run complete &middot; ${t.candidates.length} candidates</p><p style="margin:16px 0 0 clamp(26px,4vw,44px)"><a class="btn" href="#/results/${t.key}">Open the results ${arrow}</a></p>`;
      d.scrollIntoView({ block: "nearest", behavior: reduce ? "auto" : "smooth" });
    }

    $$("input[name=tg]", root).forEach((r) => r.addEventListener("change", () => { seqEl.value = ""; msg.textContent = ""; msg.className = "msg"; setTargetKey(r.value); }));
    seqEl.addEventListener("input", () => {
      const c = checkSequence(seqEl.value);
      if (!seqEl.value.trim()) { msg.textContent = ""; msg.className = "msg"; $$("input[name=tg]", root).find((r) => r.value === cur).checked = true; setTargetKey(cur); return; }
      $$("input[name=tg]", root).forEach((r) => (r.checked = false));
      stop();
      if (!c.ok) { msg.textContent = c.msg; msg.className = "msg bad"; go.disabled = true; return; }
      custom = c;
      msg.className = "msg ok"; msg.textContent = `Valid sequence: ${nf(c.len)} residues, about ${(c.mass).toFixed(1)} kDa (average residue masses).`;
      $("#facts", root).innerHTML = `<dl class="facts"><dt>Input</dt><dd>Pasted sequence, ${nf(c.len)} residues</dd><dt>Approx. mass</dt><dd>${c.mass.toFixed(1)} kDa</dd><dt>Identification</dt><dd>Not done yet</dd></dl><p class="note" style="margin-top:12px">Press Identify the protein to match it to a known target and see what data supports it.</p>`;
      ident.disabled = false; identTarget = null; identOut.innerHTML = ""; go.disabled = true;
      gonote.textContent = "Identify the protein first. It is matched against known proteins with solved structures.";
    });
    rp.addEventListener("click", () => { if (!custom) run(); });
    ident.addEventListener("click", async () => {
      ident.disabled = true; identOut.innerHTML = `<p class="note">Identifying. This takes about a minute.</p>`;
      try {
        const r = await api("/api/identify", { sequence: seqEl.value });
        if (!r.target) { identOut.innerHTML = `<p class="msg bad">${esc(r.problem)}</p>`; ident.disabled = false; return; }
        const t = r.target, p = t.profile;
        identTarget = t;
        identOut.innerHTML = `<div class="idcard"><b>${esc(t.name)}</b><dl class="facts"><dt>Organism</dt><dd>${esc(t.organism)}</dd><dt>UniProt</dt><dd>${esc(t.accession)}${t.chembl ? " &middot; ChEMBL " + esc(t.chembl) : ""}</dd><dt>Sequence</dt><dd>${t.length} residues &middot; ${(p.mass_kda ?? 0).toFixed(1)} kDa</dd><dt>Data</dt><dd>${t.demo ? "Verified demonstration target." : t.has_data ? "Measured compounds already downloaded." : "Measured compounds will be downloaded from ChEMBL first. This can take 20 minutes or more."}</dd></dl><p class="msg ${t.support.tier === 'validated' ? 'ok' : 'bad'}"><b>${esc(t.support.label)}.</b> ${esc(t.support.summary)} The sequence only identifies the protein; the model predicts from chemical structure.</p><ul class="checks">${t.support.checks.map((c) => `<li>${c.warn ? "Caution" : c.ok === true ? "Pass" : c.ok === false ? "Fail" : "Pending"}: <b>${esc(c.check)}</b>. ${esc(c.detail)}</li>`).join("")}</ul><p class="note">${esc(r.how)}</p>${r.problem ? `<p class="msg bad">${esc(r.problem)}</p>` : ""}</div>`;
        go.disabled = !!r.problem || !t.support.can_run;
        gonote.textContent = r.problem ? "" : "Ready. The search runs for real, so it takes several minutes.";
      } catch (e) { identOut.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; }
      ident.disabled = false;
    });
    const cancelBtn = $("#cancel", root);
    const onJob = (j) => { cancelBtn.hidden = !(j.state === "running" || j.state === "queued") || j.cancel_requested; cancelBtn.dataset.id = j.id; };
    cancelBtn.addEventListener("click", async () => { cancelBtn.disabled = true; try { await api(`/api/jobs/${cancelBtn.dataset.id}/cancel`, {}); } catch (e) { /* already finished */ } cancelBtn.disabled = false; });
    const start = async (attach) => {
      stop();
      const body = custom && identTarget ? { ident_id: identTarget.id } : { target_key: cur };
      const name = attach ? attach.name : custom && identTarget ? identTarget.name : T(cur).name;
      go.disabled = rp.disabled = true; skip.hidden = true; $("#done", root).hidden = true; $("#tally", root).innerHTML = "";
      $("#nbTitle", root).textContent = `Protocol · ${name.replace(/\s*\(.*$/, "")}`; $("#nbRun", root).textContent = "live run";
      $("#steps", root).scrollIntoView({ block: "start", behavior: reduce ? "auto" : "smooth" });
      try {
        const job = await runLive($("#steps", root), body, { onState: onJob, attach });
        if (job.state === "done" && $("#done", root)) {
          const d = $("#done", root); d.hidden = false;
          d.innerHTML = `<p class="stamp">Run complete</p><p style="margin:16px 0 0 clamp(26px,4vw,44px)"><a class="btn" href="#/results/${job.target}">Open the results ${arrow}</a></p>`;
        }
      } catch (e) { $("#steps", root).innerHTML = `<p class="msg bad" style="margin-left:clamp(26px,4vw,44px)">${esc(e.message)}</p>`; }
      go.disabled = false; rp.disabled = false; cancelBtn.hidden = true;
    };
    go.addEventListener("click", () => start());
    api("/api/jobs").then((js) => { const j = js.find((x) => x.state === "running" || x.state === "queued"); if (j && root.isConnected) start(j); }).catch(() => {});
    setTargetKey(key);
    return () => stop();
  }
  return { title: "Discover", html: css + html, mount, folio: "Discover · Notebook" };
}
