// Evidence panels: evidence basis, variant and BLAST status, novelty coverage, independent validation,
// measurements and model versions. Every control here calls an existing /api route.
import { esc, f2, nf } from "./charts.js";
import { $, $$ } from "./core.js";

export const req = async (path, method = "GET", body) => {
  const r = await fetch(path, { method, headers: { "Content-Type": "application/json" }, body: body === undefined ? undefined : JSON.stringify(body) });
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(typeof j.detail === "string" ? j.detail : `Request failed (${r.status})`);
  return j;
};
const when = (s) => (s ? String(s).replace("T", " ").slice(0, 16) : "n/a");
const ci = (c) => (c ? `[${f2(c[0])}, ${f2(c[1])}]` : "");

// ---- evidence basis ---------------------------------------------------------------------------
export const BASIS = {
  validated: ["Exact-target validated", "ok"],
  variant_validated: ["Variant-specific validated", "ok"],
  exploratory: ["Exact target, exploratory", "warn"],
  homology_assisted: ["Homology-assisted exploratory", "warn"],
  unsupported: ["Unsupported", "bad"],
};
export function basisKey(s) {
  if (!s) return "unsupported";
  if (s.basis === "homology_assisted") return "homology_assisted";
  if (s.basis === "unsupported" || s.tier === "unsupported" || s.state === "unavailable") return "unsupported";
  return s.tier === "validated" ? "validated" : "exploratory";
}
export function basisBadge(s) {
  const [label, cls] = BASIS[basisKey(s)];
  return `<span class="badge badge--${cls}" data-basis="${basisKey(s)}">${esc(s?.basis_label || label)}</span>`;
}

// ---- identification: variant details and BLAST jobs ------------------------------------------
const CAT = { exact: "Exact match", very_close: "Very close variant", homologous: "Related homolog", moderate: "Moderate similarity", none: "No similarity" };
export function variantPanel(m) {
  if (!m || !m.category || m.category === "exact" || m.status === "demo" || m.status === "exact") return "";
  const v = m.variant || {}, ch = v.changes || {};
  const subs = (ch.substitutions || []).map((s) => s.label);
  const sc = v.site_check || {};
  const rows = [["Category", esc(m.category_label || CAT[m.category] || m.category)]];
  if (m.identity != null) rows.push(["Identity / coverage", `${(m.identity * 100).toFixed(1)} % / ${(m.coverage * 100).toFixed(1)} %`]);
  if (m.alignment_length) rows.push(["Alignment", `${m.alignment_length} residues${m.evalue != null ? ", E " + Number(m.evalue).toExponential(1) : ""}`]);
  if (ch.available) rows.push(["Changes", `${subs.length} substitution${subs.length === 1 ? "" : "s"}, ${(ch.insertions || []).length} insertion${(ch.insertions || []).length === 1 ? "" : "s"}, ${(ch.deletions || []).length} deletion${(ch.deletions || []).length === 1 ? "" : "s"}${subs.length ? ": " + subs.slice(0, 12).map(esc).join(", ") + (subs.length > 12 ? " …" : "") : ""}`]);
  if (sc.assessed) rows.push(["Binding or active site", sc.hits?.length ? `Changed: ${sc.hits.map((h) => esc(h.type) + " " + h.start + (h.end !== h.start ? "–" + h.end : "")).join(", ")}` : `No change in ${sc.n_sites} annotated sites`]);
  else if (sc.reason) rows.push(["Binding or active site", `Not assessed: ${esc(sc.reason)}`]);
  return `<div class="reli reli--out" id="variantInfo"><p><b>Variant check.</b> Sequence identity is not identical binding. Data measured on the reference protein are not borrowed.</p>
    <dl class="facts">${rows.map(([k, x]) => `<dt>${k}</dt><dd>${x}</dd>`).join("")}</dl>
    ${(v.cautions || []).length ? `<ul class="checks">${v.cautions.map((c) => `<li>Caution: ${esc(c)}</li>`).join("")}</ul>` : ""}</div>`;
}
export function blastPanel(b) {
  if (!b || !b.id) return "";
  return `<div class="reli reli--out blast" data-jid="${esc(b.id)}"><p><b>Similarity search.</b> <span class="blast__state">${esc(b.label || b.state)}</span>${b.attempts ? ` &middot; attempt ${b.attempts}` : ""}${b.rid ? ` &middot; NCBI job ${esc(b.rid)}` : ""}. A search that did not finish does not mean no similar protein exists.</p>
    ${b.error ? `<p class="rtxt">${esc(b.error)}</p>` : ""}
    <p>${b.retryable ? `<button class="btn btn--sm blast__retry" type="button">Retry search</button> ` : ""}<button class="btn btn--sm btn--ghost blast__refresh" type="button">Refresh status</button></p>
    ${(b.history || []).length ? `<details><summary>Job log</summary><ul class="checks">${b.history.map((h) => `<li>${esc(typeof h === "string" ? h : (h.at ? when(h.at) + " " : "") + (h.msg || h.message || JSON.stringify(h)))}</li>`).join("")}</ul></details>` : ""}
    <p class="msg blast__msg" role="status"></p></div>`;
}
export function mountBlast(host, again) {
  for (const box of $$(".blast", host)) {
    const jid = box.dataset.jid, msg = $(".blast__msg", box);
    const redo = async () => { msg.className = "msg"; msg.textContent = "Checking…"; try { const j = await req("/api/blast"); const mine = j.find?.((x) => x.id === jid) || (j.jobs || []).find((x) => x.id === jid); msg.textContent = mine ? `${mine.label}.` : "No record of this job."; } catch (e) { msg.className = "msg bad"; msg.textContent = e.message; } };
    $(".blast__refresh", box)?.addEventListener("click", redo);
    $(".blast__retry", box)?.addEventListener("click", async (ev) => {
      ev.target.disabled = true; msg.className = "msg"; msg.textContent = "Resuming the search…";
      try { await req(`/api/blast/${jid}/retry`, "POST", {}); msg.textContent = "Search resumed. Identify again in a few minutes."; again?.(); } catch (e) { msg.className = "msg bad"; msg.textContent = e.message; ev.target.disabled = false; }
    });
  }
}

// ---- novelty ----------------------------------------------------------------------------------
export const NSTATE = { found: ["Found in database", "bad"], not_found: ["Not found in checked databases", "ok"], failed: ["Failed", "bad"], pending: ["Pending", "warn"], not_checked: ["Not checked", "warn"], insufficient_evidence: ["Insufficient evidence", "warn"] };
/** Per-candidate status from the stored novelty fields (never "novel" without a completed search). */
export function noveltyKey(c) {
  if (["exact_known", "known_drug", "equivalent_known"].includes(c.novelty)) return "found";
  if (c.novelty === "potentially_novel") return "not_found";
  if (c.novelty === "not_checked" || !c.novelty) return "not_checked";
  const ev = c.novelty_evidence || [];
  return ev.length && ev.every((e) => e.result === "error" || e.error) ? "failed" : "insufficient_evidence";
}
export const noveltyTag = (c) => { const [l, cls] = NSTATE[noveltyKey(c)]; return `<span class="badge badge--${cls}" data-novelty="${noveltyKey(c)}">${l}</span>`; };

export const noveltyPanel = () => `<section class="sec" data-toc="Novelty coverage" id="novcov" style="padding-top:clamp(30px,5vw,60px)">
  <div class="runhead"><span>Novelty coverage</span><span>ChEMBL, PubChem</span></div><div id="novOut"><p class="rtxt">Loading…</p></div></section>`;

export function mountNovelty(root, t) {
  const out = $("#novOut", root);
  if (!out || !t.run) return () => {};
  let timer = null, dead = false;
  const eta = (s) => (s == null ? "" : s < 90 ? `${s} s` : `${Math.round(s / 60)} min`);
  const paint = (s) => {
    const c = s.counts, w = s.worker || {}, run = w.status === "running";
    const rows = [["found", c.found], ["not_found", c.not_found], ["failed", c.failed], ["insufficient_evidence", c.insufficient_evidence], ["pending", c.pending], ["not_checked", c.not_checked]];
    out.innerHTML = `<div class="cov"><div class="bar" role="progressbar" aria-valuemin="0" aria-valuemax="100" aria-valuenow="${Math.round(s.coverage * 100)}"><i style="width:${(s.coverage * 100).toFixed(1)}%"></i></div>
      <p class="rtxt"><b>${(s.coverage * 100).toFixed(1)} %</b> of ${nf(s.total)} candidates searched (${nf(s.attempted)}).${run ? ` Now asking ${esc(w.source || "…")}: ${w.answered} of ${w.asked} done${s.eta_seconds != null ? `, about ${eta(s.eta_seconds)} left` : ""}.` : ""}</p>
      <table class="dtable" style="max-width:520px"><tbody>${rows.map(([k, n]) => `<tr><th scope="row" style="width:70%">${NSTATE[k][0]}</th><td class="num">${nf(n)}</td></tr>`).join("")}</tbody></table>
      <p class="rtxt">Not found means no match in the databases checked, not that nobody has made it. Failed lookups are never counted as not found.</p>
      <p>${c.failed + c.insufficient_evidence ? `<button class="btn btn--sm nv" data-mode="retry" type="button" ${run ? "disabled" : ""}>Retry ${c.failed + c.insufficient_evidence} failed or inconclusive</button> ` : ""}${c.not_checked ? `<button class="btn btn--sm btn--ghost nv" data-mode="more" type="button" ${run ? "disabled" : ""}>Check 60 more</button>` : ""}</p>
      <p class="msg ${w.status === "failed" || w.status === "interrupted" ? "bad" : ""}" id="novMsg" role="status">${esc(w.status === "failed" || w.status === "interrupted" ? w.message : w.status === "finished" ? "Last check finished." : "")}</p></div>`;
    for (const b of $$(".nv", out)) b.addEventListener("click", async () => {
      b.disabled = true;
      try { paint(await req(`/api/runs/${t.run}/novelty`, "POST", { mode: b.dataset.mode, limit: 60 })); poll(); } catch (e) { $("#novMsg", out).className = "msg bad"; $("#novMsg", out).textContent = e.message; b.disabled = false; }
    });
    return run;
  };
  const poll = async () => {
    clearTimeout(timer);
    if (dead) return;
    try { const s = await req(`/api/runs/${t.run}/novelty`); if (paint(s)) timer = setTimeout(poll, 4000); else if (s.worker?.status === "finished" && !t._reloaded) { t._reloaded = true; } } catch (e) { out.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; }
  };
  poll();
  return () => { dead = true; clearTimeout(timer); };
}

// ---- independent validation ------------------------------------------------------------------
const XSTATUS = { independently_validated: "ok", limited_external_evidence: "warn", inconclusive: "warn", not_externally_validated: "bad", failed_external: "bad" };
export const externalPanel = () => `<section class="sec" data-toc="Independent validation" id="extval" style="padding-top:clamp(30px,5vw,60px)">
  <div class="runhead"><span>Independent validation</span><span>BindingDB, other publications</span></div><div id="extOut"><p class="rtxt">Loading…</p></div></section>`;

const pc = (v) => (v == null ? "n/a" : Math.round(v * 100) + " %");
function calBlock(c) {
  if (!c) return "";
  const sa = c.source_analysis;
  const src = sa ? `<p class="rtxt" data-sources><b>Where the evidence comes from.</b> ${sa.publication_groups} publications; the largest holds ${pc(sa.largest_group_share)} of the compounds and the two largest ${pc(sa.two_largest_share)}.${sa.without_largest_group ? ` Without the largest one (${sa.without_largest_group.n} compounds): Spearman ${f2(sa.without_largest_group.spearman)}, RMSE ${f2(sa.without_largest_group.rmse)}, interval coverage ${pc(sa.without_largest_group.interval_coverage)}.` : ""}</p>` : "";
  let cal;
  if (c.status === "experimental") {
    const r = c.results, a = r.production_intervals, b = r.calibrated_constant_width;
    cal = `<p class="rtxt" data-calibration><b>Experimental interval calibration (not applied).</b> Fitted on half of the publications and scored on the other half, over ${r.splits_used} random splits. Shown intervals cover ${pc(a.coverage.mean)} (middle 90 % of splits ${pc(a.coverage.p5)} to ${pc(a.coverage.p95)}) at a mean width of ${f2(a.mean_width.mean)}. A width fitted on other publications would cover ${pc(b.coverage.mean)} (${pc(b.coverage.p5)} to ${pc(b.coverage.p95)}) at a mean width of ${f2(b.mean_width.mean)}. No model or interval in the application has been changed.</p>`;
  } else {
    cal = `<p class="rtxt" data-calibration><b>Interval calibration not attempted.</b> ${esc(c.reason || "")}</p>`;
  }
  return `<div>${src}${cal}</div>`;
}

export const externalNote = () => `<p class="msg" id="extNote" role="status" hidden></p>`;

// One line under the evidence summary: what the independent check found, so a model that passed its
// own cross-validation but not a check on other publications is not shown as simply "validated".
export async function mountExternalNote(root, t) {
  const el = $("#extNote", root);
  if (!el) return;
  try {
    const r = await req(`/api/targets/${t.key}/external-validation`);
    const rep = r.report;
    if (!rep || r.stale || !rep.metrics) return;
    const m = rep.metrics, bad = rep.status === "failed_external" || rep.status === "inconclusive";
    el.className = `msg ${bad ? "bad" : "ok"}`;
    el.innerHTML = `<b>Independent check: ${esc(rep.label)}.</b> On ${nf(rep.n)} compounds measured in other publications, Spearman ${f2(m.spearman)} (RMSE ${f2(m.rmse)} against ${f2(m.baseline_train_mean?.rmse)} for guessing the training mean), and the 90 % intervals covered ${pc(m.interval_coverage)}.${rep.status === "failed_external" ? " Treat predictions for this target as exploratory. Assay and mutant differences inside BindingDB records may contribute." : ""} <a href="#extval" data-extlink>Details</a>`;
    el.hidden = false;
  } catch { /* the panel further down reports its own errors */ }
}

export function mountExternal(root, t) {
  const out = $("#extOut", root);
  if (!out) return () => {};
  let timer = null, dead = false;
  const paint = (r) => {
    const rep = r.report, run = r.state === "running";
    const stale = r.stale ? `<p class="msg bad">This result is for an earlier model. Run it again for the active model.</p>` : "";
    const head = stale + (rep ? `<p><span class="badge badge--${XSTATUS[rep.status] || "warn"}" data-xstatus="${esc(rep.status)}">${esc(rep.label)}</span> ${esc(rep.verdict || "")}</p>` : `<p><span class="badge badge--bad" data-xstatus="none">Not externally validated</span> No independent check has been run for this target.</p>`);
    let body = "";
    if (rep) {
      const m = rep.metrics, f = rep.flow || {}, oc = rep.overlap_checks || {};
      body = `<dl class="facts"><dt>Source</dt><dd>${esc(rep.source || "BindingDB")}</dd><dt>Endpoint</dt><dd>${esc(rep.endpoint || "")}</dd><dt>Independent compounds</dt><dd>${nf(rep.n ?? 0)} (${rep.scaffold_groups ?? 0} scaffolds)</dd><dt>Checked</dt><dd>${when(rep.validated_at)}</dd></dl>
      ${m ? `<table class="dtable"><thead><tr><th scope="col">Metric</th><th scope="col">Value</th><th scope="col">95 % CI</th></tr></thead><tbody>
        <tr><td>MAE</td><td class="num">${f2(m.mae)}</td><td class="num">${ci(m.mae_ci)}</td></tr><tr><td>RMSE</td><td class="num">${f2(m.rmse)}</td><td class="num">${ci(m.rmse_ci)}</td></tr>
        <tr><td>R²</td><td class="num">${f2(m.r2)}</td><td></td></tr><tr><td>Spearman</td><td class="num">${f2(m.spearman)}</td><td class="num">${ci(m.spearman_ci)}</td></tr><tr><td>Pearson</td><td class="num">${f2(m.pearson)}</td><td></td></tr>
        <tr><td>Baseline RMSE (training mean / nearest neighbour)</td><td class="num">${f2(m.baseline_train_mean?.rmse)} / ${f2(m.baseline_nearest_neighbour?.rmse)}</td><td></td></tr>
        <tr><td>90 % interval coverage</td><td class="num">${m.interval_coverage != null ? Math.round(m.interval_coverage * 100) + " % (nominal 90 %" + (m.interval_coverage < 0.88 ? ", under-covered" : "") + ")" : "n/a"}</td><td></td></tr></tbody></table>
        ${(m.by_similarity || []).length ? `<details><summary>Error by similarity to the training set</summary><table class="dtable"><tbody>${m.by_similarity.map((b) => `<tr><th scope="row">${esc(b.bin || b.similarity)}</th><td>n ${b.n}</td><td>MAE ${f2(b.mae)}</td></tr>`).join("")}</tbody></table></details>` : ""}` : ""}
      <details><summary>Overlap checks and exclusions</summary><ul class="checks">${Object.entries(f).map(([k, v]) => `<li>${esc(k.replace(/_/g, " "))}: <b>${nf(v)}</b></li>`).join("")}</ul>
        ${oc.length ? `<ul class="checks">${oc.map((o) => `<li><b>${esc(o.check)}</b>: ${esc(o.result)}</li>`).join("")}</ul>` : ""}</details>
      ${calBlock(r.calibration)}
      ${(rep.limitations || []).length ? `<details><summary>Limitations</summary><ul class="checks">${rep.limitations.map((l) => `<li>${esc(l)}</li>`).join("")}</ul></details>` : ""}`;
    }
    out.innerHTML = `${head}${body}<p><button class="btn btn--sm" id="extGo" type="button" ${run ? "disabled" : ""}>${rep ? "Run again" : "Run independent validation"}</button> <span class="rtxt" id="extMsg">${run ? esc(r.message) : r.state === "error" ? esc(r.message) : ""}</span></p>`;
    $("#extGo", out).addEventListener("click", async () => { try { paint(await req(`/api/targets/${t.key}/external-validation`, "POST", {})); poll(); } catch (e) { $("#extMsg", out).textContent = e.message; } });
    return run;
  };
  const poll = async () => {
    clearTimeout(timer);
    if (dead) return;
    try { if (paint(await req(`/api/targets/${t.key}/external-validation`))) timer = setTimeout(poll, 3000); } catch (e) { out.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; }
  };
  poll();
  return () => { dead = true; clearTimeout(timer); };
}

// ---- measurements, retraining and model versions ---------------------------------------------
export const modelsPanel = () => `<section class="sec" data-toc="Measurements and models" id="models" style="padding-top:clamp(30px,5vw,60px)">
  <div class="runhead"><span>Measurements and models</span><span>Import, retrain, roll back</span></div><div id="mdlOut"><p class="rtxt">Loading…</p></div></section>`;

export function mountModels(root, t) {
  const out = $("#mdlOut", root);
  if (!out) return () => {};
  let timer = null, dead = false, note = ["", ""], pend = null, rb = null;
  const say = (m, bad) => { note = [m, bad ? "bad" : "ok"]; const e = $("#mdlMsg", out); if (e) { e.className = `msg ${note[1]}`; e.textContent = m; } };
  const metrics = (m) => (m ? `Spearman ${f2(m.spearman)} ${ci(m.spearman_ci)}, RMSE ${f2(m.rmse)}, ${esc(m.status || "")}` : "n/a");
  const paint = (g) => {
    const rt = g.retrain, p = rt.plan, w = rt.worker || {}, md = g.models, run = w.state === "running";
    const cand = (rt.candidates || []).filter((c) => c.state === "ready");
    out.innerHTML = `
      <h3 class="h3">Measurements</h3>
      <p class="rtxt">${g.total} stored for ${esc(g.endpoint)} (${Object.entries(g.by_status).map(([k, v]) => `${v} ${k.replace(/_/g, " ")}`).join(", ") || "none yet"}); ${g.used_for_training} used in the active model. Columns: compound_id, smiles, target, endpoint, value, unit, assay_id, source, publication, date, comments.</p>
      <p><input type="file" id="csvFile" accept=".csv,text/csv" aria-label="Measurements CSV"> <button class="btn btn--sm btn--ghost" id="csvCheck" type="button" disabled>Check file</button> <button class="btn btn--sm" id="csvGo" type="button" disabled>Import</button></p>
      <div id="csvOut"></div>
      ${(g.records || []).length ? `<details><summary>Stored measurements (latest ${g.records.length})</summary><table class="dtable"><thead><tr><th scope="col">Compound</th><th scope="col">${esc(g.endpoint)} as p-value</th><th scope="col">Original</th><th scope="col">Source</th><th scope="col">Status</th><th scope="col">In training</th></tr></thead><tbody>${g.records.slice(0, 40).map((r) => `<tr><td>${esc(r.compound_id)}</td><td class="num">${f2(r.pact)}</td><td>${r.original_value} ${esc(r.original_unit)}</td><td>${esc(r.source)}${r.origin === "manual_review" ? " (manual)" : ""}</td><td>${esc(r.validation_status.replace(/_/g, " "))}</td><td>${r.used_for_training ? "yes" : "no"}</td></tr>`).join("")}</tbody></table></details>` : ""}
      <h3 class="h3" style="margin-top:26px">Retraining</h3>
      <p class="rtxt">${p.new_compounds} new compound${p.new_compounds === 1 ? "" : "s"} ready (at least ${p.criteria.min_new_compounds} needed). ${p.excluded.conflict ? p.excluded.conflict + " conflicting excluded. " : ""}${p.excluded.known_compound ? p.excluded.known_compound + " already in the training data, not merged. " : ""}Measurements from review rounds are only used after you send them from the review panel.</p>
      <p><button class="btn btn--sm" id="rtGo" type="button" ${p.ready && !run ? "" : "disabled"}>Train a candidate model</button> <span class="rtxt" id="rtMsg">${run ? esc(w.message) : w.state === "failed" ? esc(w.error) : ""}</span></p>
      ${cand.map((c) => `<div class="reli ${c.promotable ? "" : "reli--out"}" data-cid="${esc(c.id)}"><p><b>Candidate ${esc(c.id)}</b> &middot; ${c.n_new_compounds} new compounds from ${esc(c.sources.join(", "))}</p>
        <table class="dtable"><thead><tr><th scope="col"></th><th scope="col">Active</th><th scope="col">Candidate</th></tr></thead><tbody><tr><td>Compounds</td><td>${c.active.n}</td><td>${c.candidate.n}</td></tr><tr><td>Spearman</td><td class="num">${f2(c.active.spearman)}</td><td class="num">${f2(c.candidate.spearman)}</td></tr><tr><td>RMSE</td><td class="num">${f2(c.active.rmse)}</td><td class="num">${f2(c.candidate.rmse)}</td></tr>${c.external && c.external.candidate_rmse != null ? `<tr><td>Independent-set RMSE (n ${c.external.n})</td><td class="num">${f2(c.external.active_rmse)}</td><td class="num">${f2(c.external.candidate_rmse)}</td></tr>` : ""}</tbody></table>
        <ul class="checks">${c.criteria.map((k) => `<li>${k.passed ? "Pass" : "Fail"}: <b>${esc(k.check)}</b> (${esc(k.detail)})</li>`).join("")}</ul>
        <p class="rtxt">${esc(c.note)}</p>
        <p>${c.promotable ? (pend === c.id ? `<button class="btn btn--sm promote" data-do="1" type="button">Confirm: make this the active model</button> <button class="btn btn--sm btn--ghost promote" data-do="0" type="button">Cancel</button>` : `<button class="btn btn--sm promote" data-do="ask" type="button">Promote to active model</button>`) : `<span class="rtxt">Does not meet the promotion criteria.</span>`} <button class="btn btn--sm btn--ghost discard" type="button">Discard</button></p></div>`).join("")}
      <h3 class="h3" style="margin-top:26px">Model versions</h3>
      ${md.active ? `<table class="dtable" id="verTable"><thead><tr><th scope="col">Version</th><th scope="col">Trained</th><th scope="col">Compounds</th><th scope="col">Dataset</th><th scope="col">Validation</th><th scope="col"></th></tr></thead><tbody>
        <tr data-active="1"><td><b>${esc(md.active.id)}</b> (active)</td><td>${when(md.active.trained_at)}</td><td>${md.active.n_compounds ?? "?"}</td><td class="num">${esc((md.active.dataset_sha256 || "").slice(0, 10))}</td><td>${metrics(md.active.metrics)}</td><td></td></tr>
        ${md.versions.filter((v) => v.id !== md.active.id).map((v) => `<tr data-vid="${esc(v.id)}"><td>${esc(v.id)}</td><td>${when(v.trained_at)}</td><td>${v.n_compounds ?? "?"}</td><td class="num">${esc((v.dataset_sha256 || "").slice(0, 10))}</td><td>${v.readable && v.has_model ? metrics(v.metrics) : "Unreadable"}</td><td>${v.readable && v.has_model ? (rb === v.id ? `<button class="btn btn--sm rollback" data-do="1" type="button">Confirm roll back</button> <button class="btn btn--sm btn--ghost rollback" data-do="0" type="button">Cancel</button>` : `<button class="btn btn--sm btn--ghost rollback" data-do="ask" type="button">Roll back</button>`) : ""}</td></tr>`).join("")}</tbody></table>` : `<p class="rtxt">No saved model for this target yet.</p>`}
      ${(md.history || []).length ? `<details><summary>Promotion and rollback history</summary><ul class="checks">${md.history.map((h) => `<li>${when(h.at)} &middot; <b>${esc(h.action)}</b>${h.candidate ? " " + esc(h.candidate) : ""}${h.to ? " → " + esc(h.to) : ""}${h.n_new != null ? ` (${h.n_new} new compounds)` : ""}</li>`).join("")}</ul></details>` : ""}
      <p class="msg ${note[1]}" id="mdlMsg" role="status">${esc(note[0])}</p>`;
    bind(g, cand);
    return run;
  };
  const refresh = async () => { try { return paint(await req(`/api/targets/${t.key}/feedback`)); } catch (e) { out.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; return false; } };
  const poll = async () => { clearTimeout(timer); if (dead) return; if (await refresh()) timer = setTimeout(poll, 4000); };
  function bind(g, cand) {
    let text = null;
    const file = $("#csvFile", out), chk = $("#csvCheck", out), go = $("#csvGo", out), co = $("#csvOut", out);
    file.addEventListener("change", async () => {
      const f = file.files[0]; text = null; co.innerHTML = "";
      if (!f) { chk.disabled = go.disabled = true; return; }
      if (f.size > 1_900_000) { co.innerHTML = `<p class="msg bad">The file is larger than 2 MB.</p>`; return; }
      text = await f.text(); chk.disabled = false; go.disabled = true;
    });
    const show = (r) => `<p class="msg ok">${r.dry_run ? "Checked, nothing stored" : "Imported"}: ${r.accepted} accepted, ${r.known_compound} already in the training data, ${r.conflicts} conflicting, ${r.duplicates.length} duplicate, ${r.n_rejected} rejected of ${r.rows} rows.</p>
      ${r.rejected.length ? `<details open><summary>Rejected rows</summary><ul class="checks">${r.rejected.slice(0, 30).map((x) => `<li>Row ${x.row}: ${esc(x.reason)}</li>`).join("")}</ul></details>` : ""}`;
    chk.addEventListener("click", async () => { try { const r = await req(`/api/targets/${t.key}/feedback/import`, "POST", { text, dry_run: true }); co.innerHTML = show(r); go.disabled = !r.accepted && !r.known_compound && !r.conflicts; } catch (e) { co.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; } });
    go.addEventListener("click", async () => { go.disabled = true; try { const r = await req(`/api/targets/${t.key}/feedback/import`, "POST", { text }); await refresh(); $("#csvOut", out).innerHTML = show(r); } catch (e) { co.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; } });
    $("#rtGo", out).addEventListener("click", async () => { try { await req(`/api/targets/${t.key}/retrain`, "POST", {}); poll(); } catch (e) { say(e.message, true); } });
    for (const b of $$(".promote", out)) b.addEventListener("click", async () => {
      const cid = b.closest("[data-cid]").dataset.cid;
      if (b.dataset.do === "ask") { pend = cid; return paint(g); }
      if (b.dataset.do === "0") { pend = null; return paint(g); }
      try { await req(`/api/targets/${t.key}/models/candidates/${cid}/promote`, "POST", { confirm: true }); pend = null; await refresh(); say("The candidate is now the active model. The previous model is kept and can be restored."); } catch (e) { say(e.message, true); }
    });
    for (const b of $$(".discard", out)) b.addEventListener("click", async () => { const cid = b.closest("[data-cid]").dataset.cid; try { await req(`/api/targets/${t.key}/models/candidates/${cid}/discard`, "POST", {}); await refresh(); say("Candidate discarded."); } catch (e) { say(e.message, true); } });
    for (const b of $$(".rollback", out)) b.addEventListener("click", async () => {
      const vid = b.closest("[data-vid]").dataset.vid;
      if (b.dataset.do === "ask") { rb = vid; return paint(g); }
      if (b.dataset.do === "0") { rb = null; return paint(g); }
      const ev = encodeURIComponent(vid); try { await req(`/api/targets/${t.key}/models/versions/${ev}/rollback`, "POST", { confirm: true }); rb = null; await refresh(); say(`Rolled back to ${vid}. The model and its dataset were restored together.`); } catch (e) { say(e.message, true); }
    });
  }
  poll();
  return () => { dead = true; clearTimeout(timer); };
}
