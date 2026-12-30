import { D, f1, f2, esc, molSVG, strip } from "./charts.js";
import { $, fitMols, arrow } from "./core.js";
import { api } from "./live.js";
import { mountViewer } from "./viewer.js";
import { reliability, supportBanner } from "./reliability.js";

export function predict() {
  const html = `
<section data-toc="Predict a molecule" id="predict">
  <div class="runhead"><span><b>&sect;&thinsp;1</b>&nbsp; Predict</span></div>
  <div class="g"><div style="grid-column:1/10"><h1 class="dh split" style="font-size:clamp(3rem,7.4vw,7.4rem)"><span class="ln">Test any</span> <span class="ln"><em>molecule.</em></span></h1></div></div>
  <p class="stand" style="margin-top:18px">Enter a structure as SMILES. The model for the chosen target returns a predicted potency with its 90&nbsp;% interval, and the structure is checked against the feasibility rules.</p>
  <div class="g" style="margin-top:26px">
    <div style="grid-column:1/7">
      <label class="k" for="ptarget" style="display:block;margin-bottom:6px">Target</label>
      <select id="ptarget" class="sel">${D.targets.map((t) => `<option value="${t.key}">${esc(t.name.replace(/\s*\(.*$/, ""))} (${esc(t.disease)})</option>`).join("")}</select>
      <label class="k" for="psmi" style="display:block;margin:18px 0 6px">SMILES</label>
      <textarea class="seq" id="psmi" rows="3" spellcheck="false" placeholder="CC(=O)Nc1ccc(O)cc1"></textarea>
      <div class="exportbar" style="margin-top:12px"><button class="btn" id="pgo" type="button">Predict ${arrow}</button><button class="btn btn--ghost btn--sm" id="pex" type="button">Use a shortlisted structure</button></div>
      <p class="msg" id="pmsg" role="status"></p>
    </div>
    <div style="grid-column:8/-1" class="predict-out" id="pout"></div>
  </div>
</section>`;
  function mount(root) {
    let viewer = null;
    $("#pex", root).addEventListener("click", () => {
      const t = D.targets.find((x) => x.key === $("#ptarget", root).value);
      $("#psmi", root).value = t.candidates[Math.floor(Math.random() * t.candidates.length)].smiles;
    });
    $("#pgo", root).addEventListener("click", async () => {
      const b = $("#pgo", root), m = $("#pmsg", root), key = $("#ptarget", root).value, t = D.targets.find((x) => x.key === key);
      b.disabled = true; m.className = "msg"; m.textContent = "Predicting…";
      try {
        const r = await api("/api/predict", { target_key: key, smiles: $("#psmi", root).value });
        if (r.error) { m.className = "msg bad"; m.textContent = r.error; $("#pout", root).innerHTML = ""; b.disabled = false; return; }
        m.textContent = "";
        const warn = r.warnings.length ? r.warnings.map(esc).join("; ") : "none";
        $("#pout", root).innerHTML = `${supportBanner(r.support)}<div class="plateframe mol mol--bg">${molSVG(r.svg)}</div>
          <p class="pk num" style="font:300 clamp(2.6rem,4vw,3.6rem)/1 var(--f-display);margin:16px 0 0">${f1(r.pred)}<small style="font:500 12px var(--f-ui)"> predicted ${t.unit}</small></p>
          <p class="num" style="margin:4px 0 8px">90&nbsp;% interval ${f1(r.low)} to ${f1(r.high)}</p>
          ${strip(t, { pred: r.pred, low: r.low, high: r.high }, 320)}
          ${reliability(r, t.unit)}
          <dl class="facts" style="margin-top:14px"><dt>Structure rules</dt><dd>${esc(r.feasibility || "n/a")}</dd><dt>Warnings</dt><dd>${warn}</dd><dt>QED / SA score</dt><dd>${r.qed ?? "n/a"} / ${r.sa ?? "n/a"}</dd><dt>Nearest training compound</dt><dd>similarity ${f2(r.nearest_training_similarity)} ${r.in_domain ? "" : "(low: the estimate is weaker for structures unlike the training data)"}</dd></dl>
          <div class="vbox" id="pview" style="height:260px;margin-top:12px"></div><p class="note">Computed shape of the isolated molecule, not a binding pose.</p>`;
        fitMols($("#pout", root));
        if (viewer) viewer.destroy && viewer.destroy();
        if (r.conformer) viewer = mountViewer($("#pview", root), r.conformer, () => {});
      } catch (e) { m.className = "msg bad"; m.textContent = e.message; }
      b.disabled = false;
    });
    return () => { viewer && viewer.destroy && viewer.destroy(); };
  }
  return { title: "Predict", html, mount, folio: "Predict" };
}
