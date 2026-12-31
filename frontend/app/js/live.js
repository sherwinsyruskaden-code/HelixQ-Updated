// Live discovery job: start it on the server, poll genuine progress, show each stage as it happens.
import { D, esc } from "./charts.js";
import { $, $$ } from "./core.js";

export const api = async (path, body) => {
  const r = await fetch(path, body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
  const j = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(j.detail || `Request failed (${r.status})`);
  return j;
};

export async function reloadData() {
  const fresh = await api("/api/data");
  D.targets.splice(0, D.targets.length, ...fresh.targets);
}

const W = 100, HW = 1400;
const helixSVG = () => {
  let a = "", b = "", r = "";
  for (let x = 0; x <= HW; x += 4) {
    const y = 16 * Math.sin((2 * Math.PI * x) / W);
    a += `${x ? "L" : "M"}${x} ${24 + y} `; b += `${x ? "L" : "M"}${x} ${24 - y} `;
    if (x % 10 === 0) r += `M${x} ${24 + y}V${24 - y}`;
  }
  return `<svg width="${HW}" height="48" viewBox="0 0 ${HW} 48" aria-hidden="true"><path class="rung" d="${r}"/><path d="${a}"/><path d="${b}"/></svg>`;
};
const HINTS = [
  [/novelty/i, "Each compound is looked up in PubChem and ChEMBL, which limit how fast they answer. This step often takes 15 to 20 minutes."],
  [/measured evidence/i, "Downloading from ChEMBL, which is slow for large targets. Only the first run for a protein is slow."],
  [/train/i, "Training and checking five models on held-out scaffolds."],
];
const hint = (name) => (HINTS.find(([re]) => re.test(name)) || [])[1] || "";
const clock = (s) => `${Math.floor(s / 60)}:${String(Math.floor(s % 60)).padStart(2, "0")}`;

/** Start a job and render its progress into `host`. Resolves with the finished job. */
export async function runLive(host, body, { onState, attach } = {}) {
  host.innerHTML = `<p class="ink">${attach ? "Reconnecting…" : "Starting…"}</p>`;
  let job = attach || (await api("/api/jobs", body));
  let stopped = false;
  const draw = (j) => {
    const by = {};
    j.events.forEach((e) => { by[e.i] = e; });
    const lastI = j.events.length ? j.events[j.events.length - 1].i : -1;
    const nDone = j.state === "done" ? j.stages.length : Math.max(0, lastI);
    if (!host.querySelector(".helix")) host.innerHTML = `<div class="helix" role="progressbar" aria-label="Search progress"><div class="helix__base">${helixSVG()}</div><div class="helix__fill">${helixSVG()}</div></div><div class="livebody"></div>`;
    const hx = host.querySelector(".helix");
    hx.style.setProperty("--pr", Math.min(1, (nDone + (j.state === "running" ? 0.5 : 0)) / j.stages.length));
    hx.classList.toggle("idle", !(j.state === "queued" || j.state === "running"));
    hx.setAttribute("aria-valuenow", Math.round(nDone));
    host.querySelector(".livebody").innerHTML = `<div class="live__top"><span class="live__state ${j.state}">${{ queued: "Queued", running: j.cancel_requested ? "Cancelling at the next step" : "Running", done: "Finished", stopped: "Stopped", error: "Error", cancelled: "Cancelled", interrupted: "Interrupted" }[j.state]}</span><span class="num">${clock(j.elapsed)}</span></div>` +
      j.stages.map((name, i) => {
        const e = by[i];
        const live = j.state === "queued" || j.state === "running";
        const st = !e ? "pending" : i < lastI || j.state === "done" ? "done" : live ? "writing" : e.detail !== "running" && !e.detail.startsWith("Downloading") ? "done" : "pending";
        const detail = e && e.detail !== "running" ? esc(e.detail) : e ? "Working…" : "";
        return `<div class="step ${st}"><h3><i>${i + 1}</i>${esc(name)}</h3>${detail ? `<div class="body"><p class="ink">${detail}</p>${st === "writing" ? `${hint(name) ? `<p class="hint">${esc(hint(name))}</p>` : ""}` : ""}</div>` : ""}</div>`;
      }).join("") + (j.message ? `<p class="msg ${j.state === "done" ? "ok" : "bad"}" style="margin:14px 0 0 clamp(26px,4vw,44px)">${esc(j.message)}</p>` : "");
    onState && onState(j);
  };
  draw(job);
  while (!stopped && (job.state === "queued" || job.state === "running")) {
    await new Promise((r) => setTimeout(r, 2000));
    if (!host.isConnected) return job; // the person left the page; the job keeps running on the server
    job = await api(`/api/jobs/${job.id}`);
    draw(job);
  }
  if (job.state === "done") await reloadData();
  return job;
}
