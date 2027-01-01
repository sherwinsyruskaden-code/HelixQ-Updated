// Custom-protein identification: what the server found, how sure it is, and what happens next.
import { esc, nf } from "./charts.js";
import { api } from "./live.js";
import { basisBadge, variantPanel, blastPanel, mountBlast, externalNote, mountExternalNote } from "./panels.js";

const MASS = { A: 71.079, R: 156.188, N: 114.104, D: 115.089, C: 103.145, E: 129.116, Q: 128.131, G: 57.052, H: 137.141, I: 113.160, L: 113.160, K: 128.174, M: 131.193, F: 147.177, P: 97.117, S: 87.078, T: 101.105, W: 186.213, Y: 163.176, V: 99.133 };

const STATUS = {
  demo: "Verified demonstration target",
  exact: "Identical to a database sequence",
  similar: "Similar to a database sequence, not identical",
  none: "No similar protein found",
  search_failed: "Similarity search failed",
};

const pct = (x) => (x == null ? "n/a" : `${(x * 100).toFixed(x >= 0.995 ? 0 : 1)} %`);

/** Parse the same rules the server applies, so mistakes show while typing. */
export function checkSequence(raw) {
  const lines = raw.split(/\r?\n/);
  const heads = lines.filter((l) => l.trim().startsWith(">"));
  if (heads.length > 1) return { ok: false, msg: `The input contains ${heads.length} FASTA records. Submit one protein at a time.` };
  let seq = lines.filter((l) => !l.trim().startsWith(">")).join("").replace(/\s+/g, "");
  if (!seq) return { ok: false, msg: "" };
  const notes = [];
  if (seq !== seq.toUpperCase()) { notes.push("lower-case letters will be converted"); seq = seq.toUpperCase(); }
  if (seq.endsWith("*")) { seq = seq.slice(0, -1); notes.push("the terminal * will be removed"); }
  if (seq.length >= 20 && /^[ACGTUN]+$/.test(seq)) return { ok: false, msg: "This looks like DNA or RNA (only A, C, G, T, U, N). Paste the protein's amino-acid sequence instead." };
  const bad = [...new Set([...seq].filter((c) => !"ACDEFGHIKLMNPQRSTVWY".includes(c)))];
  if (bad.length) {
    const names = { B: "ambiguous Asx", Z: "ambiguous Glx", J: "ambiguous Leu/Ile", X: "unknown residue", U: "selenocysteine", O: "pyrrolysine" };
    const first = bad.map((c) => `${c}${names[c] ? " (" + names[c] + ")" : ""} at position ${seq.indexOf(c) + 1}`).join("; ");
    return { ok: false, msg: `Unsupported characters: ${first}. Only the 20 standard amino acids are accepted; unknown or ambiguous residues are not guessed.` };
  }
  if (seq.length < 20) return { ok: false, msg: `Too short (${seq.length} residues). A sequence needs at least 20.` };
  if (seq.length > 5000) return { ok: false, msg: `Too long (${nf(seq.length)} residues). The limit is 5,000.` };
  const mass = [...seq].reduce((a, c) => a + MASS[c], 18.015) / 1000;
  return { ok: true, seq, len: seq.length, mass, notes };
}

function matchPanel(r) {
  const m = r.match || {};
  if (!m.status) return "";
  const rows = [["Result", STATUS[m.status] || m.status]];
  if (m.accession) rows.push(["Closest entry", `${esc(m.name || "")} (UniProt ${esc(m.accession)}${m.reviewed ? ", reviewed" : m.reviewed === false ? ", unreviewed" : ""})`]);
  if (m.organism) rows.push(["Organism", esc(m.organism)]);
  if (m.status !== "exact" && m.identity != null) {
    rows.push(["Identity", pct(m.identity) + " over the aligned region"], ["Query coverage", pct(m.coverage)]);
    if (m.evalue != null) rows.push(["E-value", Number(m.evalue).toExponential(1)]);
    if (m.alignment_length) rows.push(["Alignment length", `${m.alignment_length} residues`]);
  }
  if (m.also_identical?.length) rows.push(["Also identical", m.also_identical.map(esc).join(", ")]);
  const tier = m.status === "exact" || m.status === "demo" ? "ok" : "bad";
  return `${blastPanel(m.blast)}<div class="reli ${tier === "ok" ? "" : "reli--out"}"><p><b>How the protein was identified.</b> ${esc(r.how || "")}</p>
    <dl class="facts">${rows.map(([k, v]) => `<dt>${k}</dt><dd>${v}</dd>`).join("")}</dl>
    ${m.status === "similar" && !m.variant ? `<p class="hint">Similar is not the same: proteins that look alike can behave differently, so a database entry that is only similar is never used as if it were your protein.</p>` : ""}
    ${(m.hits || []).length > 1 ? `<details><summary>Other close proteins</summary><ul class="checks">${m.hits.slice(1).map((h) => `<li>${esc(h.title)} (${esc(h.accession)}, ${esc(h.organism)}): ${pct(h.identity)} identity, ${pct(h.coverage)} coverage, E ${Number(h.evalue).toExponential(1)}</li>`).join("")}</ul></details>` : ""}</div>`;
}

function candidatePanel(r) {
  if (!r.candidates?.length) return "";
  const pick = r.needs_selection;
  return `<div class="reli ${pick ? "reli--out" : ""}"><p><b>ChEMBL target records.</b> ${pick ? "More than one single-protein record has measured data. Choose the one that matches your protein; nothing is chosen for you." : "Ranked by whether the record is one protein, the organism, and how many confidently assigned binding measurements it has."}</p>
    <ul class="checks">${r.candidates.map((c, i) => `<li>${pick && c.single_protein && c.same_organism ? `<button class="btn btn--sm btn--ghost pickt" type="button" data-id="${esc(c.chembl_id)}">Use ${esc(c.chembl_id)}</button> ` : ""}<b>${esc(c.chembl_id)}</b> ${esc(c.name || "")} (${esc(c.type)}, ${esc(c.organism || "")}) &middot; ${c.reasons.map(esc).join("; ")}${i === 0 && !pick && r.target?.chembl === c.chembl_id ? " &middot; <b>selected</b>" : ""}</li>`).join("")}</ul></div>`;
}

const STATE = {
  validated: "Validated", exploratory: "Exploratory", insufficient_data: "Insufficient data",
  dataset_preparation: "Dataset not prepared yet", unavailable: "Unavailable",
};

function supportPanel(t) {
  const s = t.support, pv = t.preview;
  const good = s.tier === "validated";
  const prev = pv
    ? pv.error ? `<p class="msg bad">${esc(pv.error)}</p>`
      : `<p class="note"><b>Measured data in ChEMBL.</b> ${nf(pv.n_records)} exact ${esc(pv.endpoint)} records (IC50 ${nf(pv.counts.IC50)}, Ki ${nf(pv.counts.Ki)}, Kd ${nf(pv.counts.Kd)}). ${esc(pv.note)} The endpoint with the most records is used, and endpoints are never mixed.</p>` : "";
  return `${prev}<p class="msg ${good ? "ok" : "bad"}">${basisBadge(s)} <b>${esc(STATE[s.state] || s.label)}.</b> ${esc(s.summary)}</p>
    <ul class="checks">${s.checks.map((c) => `<li>${c.warn ? "Caution" : c.ok === true ? "Pass" : c.ok === false ? "Fail" : "Pending"}: <b>${esc(c.check)}</b>. ${esc(c.detail)}</li>`).join("")}</ul>
    ${s.dataset ? `<p class="hint">Dataset ${esc((s.dataset.dataset_sha256 || "").slice(0, 10))} &middot; retrieved ${esc((s.dataset.retrieved_at || "").slice(0, 10))} &middot; ChEMBL ${esc(String(s.dataset.chembl_release || ""))} &middot; ${nf(s.dataset.records_raw || 0)} raw records, ${nf(s.dataset.compounds || 0)} compounds kept.</p>` : ""}`;
}

/** Render the identification result into `host`; `again(chemblId)` re-identifies with a choice. */
export function renderIdentity(host, r, { again }) {
  const t = r.target;
  const warns = [...(r.sequence?.notes || []), ...(r.warnings || [])];
  const head = t
    ? `<div class="idcard"><b>${esc(t.name)}</b><dl class="facts"><dt>Organism</dt><dd>${esc(t.organism)}</dd><dt>UniProt</dt><dd>${esc(t.accession)}${t.chembl ? " &middot; ChEMBL " + esc(t.chembl) : ""}</dd><dt>Sequence</dt><dd>${t.length} residues &middot; ${(t.profile.mass_kda ?? 0).toFixed(1)} kDa</dd></dl></div>`
    : "";
  host.innerHTML = `${r.problem ? `<p class="msg bad">${esc(r.problem)}</p>` : ""}${head}${matchPanel(r)}${variantPanel(r.match)}${warns.length ? `<ul class="checks">${[...new Set(warns)].map((w) => `<li>Note: ${esc(w)}</li>`).join("")}</ul>` : ""}${candidatePanel(r)}${t ? supportPanel(t) + (t.key ? externalNote() : "") : r.support ? `<p class="msg bad"><b>${esc(r.support.label)}.</b> ${esc(r.support.summary)}</p>` : ""}`;
  for (const b of host.querySelectorAll(".pickt")) b.addEventListener("click", () => again(b.dataset.id));
  mountBlast(host, () => again(null));
  if (t && t.key) mountExternalNote(host, t.key);
}

/** Call identify, follow a background similarity search if one starts, and return the final card. */
export async function identify(sequence, chemblTarget, onStatus) {
  const body = { sequence, ...(chemblTarget ? { chembl_target: chemblTarget } : {}) };
  let r = await api("/api/identify", body);
  if (!r.pending) return r;
  onStatus?.("No identical sequence. Searching for similar proteins (NCBI BLAST, a few minutes)");
  for (;;) {
    await new Promise((res) => setTimeout(res, 4000));
    const st = await api(`/api/identify/${r.pending}`);
    if (st.state === "done") return st.result;
    if (st.state === "error") throw new Error(st.message);
    onStatus?.(st.message);
  }
}
