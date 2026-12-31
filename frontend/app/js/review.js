// Human review rounds: record what happened when shortlisted compounds were tested, then get the next ten.
import { esc, f2, molSVG } from "./charts.js";
import { $, $$ } from "./core.js";
import { req } from "./panels.js";

const call = async (path, method = "GET", body) => {
  const r = await fetch(path, { method, headers: { "Content-Type": "application/json" }, body: body === undefined ? undefined : JSON.stringify(body) });
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(j.detail || `Request failed (${r.status})`);
  return j;
};

export const reviewPanel = () => `
<section class="sec" data-toc="Review" id="review" style="padding-top:clamp(40px,6vw,80px)">
  <div class="runhead"><span>Review</span><span>Lab results</span></div>
  <h2 class="h2 split">Test them, record what happened, <em>get the next ten.</em></h2>
  <div id="revOut"><p class="note">Loading&hellip;</p></div>
</section>`;

const why = (r) => {
  const it = r.items;
  if (it.some((i) => i.status === "pending")) return `${it.filter((i) => i.status === "pending").length} still undecided`;
  const t = it.filter((i) => i.status === "tested");
  if (!t.length) return "Mark at least one as tested";
  if (t.some((i) => !i.outcome)) return "Each tested compound needs an outcome";
  return "";
};

const rowHTML = (i, n, unit, open) => `<tr data-id="${esc(i.id)}">
  <td><div class="plateframe mol mol--bg" style="padding:4%;width:120px">${i.svg ? molSVG(i.svg) : ""}</div></td>
  <td><a href="#/candidate/${esc(i.id)}" style="text-decoration:none"><b>${esc(i.id)}</b></a><br><span class="rvnote">Predicted ${unit} ${f2(i.pred)} [${f2(i.low)}, ${f2(i.high)}]</span>${i.context ? `<br><span class="rvnote">Nearest tested: ${esc(i.context.id)} (similarity ${i.context.similarity}), ${esc(i.context.outcome)}${i.context.measured != null ? `, ${f2(i.context.measured)}` : ""}</span>` : ""}</td>
  <td><select class="sel rv-status" ${open ? "" : "disabled"} aria-label="Status of ${esc(i.id)}"><option value="pending">Not decided</option><option value="tested">Tested</option><option value="skipped">Skipped</option></select>
      <select class="sel rv-outcome" style="margin-top:6px" ${open && i.status === "tested" ? "" : "disabled"} aria-label="Outcome of ${esc(i.id)}"><option value="">Outcome</option><option value="active">Active</option><option value="inactive">Inactive</option></select></td>
  <td><input class="sel rv-measured" type="number" step="0.01" min="0" max="13" placeholder="Value" ${open && i.status === "tested" ? "" : "disabled"} aria-label="Measured ${unit} of ${esc(i.id)}"></td>
  <td><textarea class="sel rv-comment" rows="2" maxlength="1000" placeholder="Comment" ${open ? "" : "disabled"} aria-label="Comment on ${esc(i.id)}"></textarea>${i.reviewer ? `<span class="rvnote">${esc(i.reviewer)}</span>` : ""}</td></tr>`;

export function mountReview(root, t) {
  const out = $("#revOut", root);
  if (!out) return;
  let doc = null;
  const head = `<tr><th scope="col"></th><th scope="col">Compound</th><th scope="col">Result</th><th scope="col">Measured</th><th scope="col">Comment</th></tr>`;

  const fill = (tr, i) => {
    $(".rv-status", tr).value = i.status;
    $(".rv-outcome", tr).value = i.outcome || "";
    $(".rv-measured", tr).value = i.measured ?? "";
    $(".rv-comment", tr).value = i.comment || "";
  };

  function summary() {
    const s = doc.summary;
    if (!s.tested) return "No results recorded yet.";
    return `${s.tested} compound${s.tested === 1 ? "" : "s"} tested so far: ${s.active} active, ${s.inactive} inactive.` + (s.measured ? ` On ${s.measured} measured, the predictions were off by ${f2(s.mae)} ${doc.unit} on average; ${s.inside_interval} fell inside the stated interval.` : "");
  }

  function paint() {
    const last = doc.rounds[doc.rounds.length - 1];
    const prev = doc.rounds.slice(0, -1).reverse();
    out.innerHTML = `
      <p class="note" id="revSum">${esc(summary())}</p>
      <div style="margin:14px 0 6px"><label class="k" for="revName" style="display:block;margin-bottom:6px">Reviewer</label><input id="revName" class="sel" style="max-width:320px" maxlength="80" placeholder="Your name" value="${esc(localStorage.getItem("hq_reviewer") || "")}"></div>
      <h3 class="h3" style="margin:22px 0 4px">Round ${last.n}${last.note ? "" : " (the first shortlist)"}</h3>
      ${last.note ? `<p class="note">${esc(last.note)}</p>` : ""}
      <table class="dtable rvtable" id="revTable"><colgroup><col style="width:132px"><col><col style="width:150px"><col style="width:140px"><col style="width:26%"></colgroup><thead>${head}</thead><tbody>${last.items.map((i) => rowHTML(i, last.n, doc.unit, true)).join("")}</tbody></table>
      <p style="margin-top:16px"><button class="btn" id="revClose" type="button">Mark round done, get the next ten</button> <span class="note" id="revWhy"></span></p>
      <p><button class="btn btn--sm btn--ghost revSubmit" data-n="${last.n}" type="button">Send measured values to the measurement store</button> <span class="note">Only numeric values are sent; an active or inactive tick alone is not a measurement.</span></p>
      <p class="msg" id="revMsg" role="status"></p>
      ${prev.map((r) => `<details class="reli" style="margin-top:14px"><summary><b>Round ${r.n}</b> &middot; closed ${esc((r.closed_at || "").slice(0, 10))} &middot; ${r.items.filter((i) => i.status === "tested").length} tested</summary>${r.note ? `<p class="note">${esc(r.note)}</p>` : ""}<table class="dtable rvtable"><colgroup><col style="width:132px"><col><col style="width:150px"><col style="width:140px"><col style="width:26%"></colgroup><thead>${head}</thead><tbody>${r.items.map((i) => rowHTML(i, r.n, doc.unit, false)).join("")}</tbody></table></details>`).join("")}`;
    $$("#revTable tbody tr", out).forEach((tr, k) => fill(tr, last.items[k]));
    $$("details tbody", out).forEach((tb, d) => $$("tr", tb).forEach((tr, k) => fill(tr, prev[d].items[k])));
    bind(last);
    ready(last);
    $$("details", out).forEach((d, k) => { const r = prev[k]; if (r.items.some((i) => i.measured != null)) d.insertAdjacentHTML("beforeend", `<p><button class="btn btn--sm btn--ghost revSubmit" data-n="${r.n}" type="button">Send measured values to the measurement store</button></p>`); });
    for (const b of $$(".revSubmit", out)) b.addEventListener("click", async () => { b.disabled = true; try { const r = await req(`/api/runs/${t.run}/review/${b.dataset.n}/submit`, "POST", {}); msg(`Round ${b.dataset.n}: ${r.accepted} stored, ${r.duplicates.length} already stored, ${r.skipped_without_value} without a numeric value. Retrain from the results page when enough are stored.`); } catch (e) { msg(e.message, true); } b.disabled = false; });
  }

  const ready = (last) => {
    const w = why(last), btn = $("#revClose", out);
    btn.disabled = !!w;
    $("#revWhy", out).textContent = w;
    $("#revSum", out).textContent = summary();
  };
  const msg = (m, bad) => { const e = $("#revMsg", out); e.className = `msg ${bad ? "bad" : "ok"}`; e.textContent = m; };

  function bind(last) {
    const name = $("#revName", out);
    name.addEventListener("change", () => localStorage.setItem("hq_reviewer", name.value.trim()));
    $$("#revTable tbody tr", out).forEach((tr) => {
      const id = tr.dataset.id;
      let timer = null;
      const save = async () => {
        const status = $(".rv-status", tr).value;
        const mv = $(".rv-measured", tr).value;
        const body = { status, outcome: status === "tested" ? $(".rv-outcome", tr).value || null : null, measured: status === "tested" && mv !== "" ? +mv : null, comment: $(".rv-comment", tr).value, reviewer: name.value.trim() };
        try {
          doc = await call(`/api/runs/${t.run}/review/${last.n}/${encodeURIComponent(id)}`, "PUT", body);
          const now = doc.rounds[doc.rounds.length - 1];
          $(".rv-outcome", tr).disabled = status !== "tested";
          $(".rv-measured", tr).disabled = status !== "tested";
          if (status !== "tested") { $(".rv-outcome", tr).value = ""; $(".rv-measured", tr).value = ""; }
          ready(now);
          msg("Saved.");
        } catch (e) { msg(e.message, true); }
      };
      $$("select,input", tr).forEach((x) => x.addEventListener("change", save));
      $(".rv-comment", tr).addEventListener("input", () => { clearTimeout(timer); timer = setTimeout(save, 700); });
    });
    $("#revClose", out).addEventListener("click", async () => {
      const btn = $("#revClose", out);
      btn.disabled = true;
      msg("Choosing the next ten from the searched pool.");
      try {
        doc = await call(`/api/runs/${t.run}/review/${last.n}/close`, "POST");
        paint();
        msg(`Round ${doc.rounds.length} is ready: these are the compounds to test next.`);
        $("#revTable", out).scrollIntoView({ behavior: "smooth", block: "start" });
      } catch (e) { msg(e.message, true); btn.disabled = false; }
    });
  }

  call(`/api/runs/${t.run}/review`).then((d) => { doc = d; paint(); }).catch((e) => { out.innerHTML = `<p class="msg bad">${esc(e.message)}</p>`; });
}
