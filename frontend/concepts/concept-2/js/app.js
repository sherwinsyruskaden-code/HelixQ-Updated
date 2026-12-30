// Hash router with page-turn transitions (View Transitions API, clip-path wipe).
import { $, $$, reduce, fitMols, splitLines, observeIn, scrub, rail, state, setTarget } from "./core.js";
import { D, T } from "./charts.js";
import { home } from "./views-home.js";
import { discover } from "./views-discover.js";
import { results, compare } from "./views-results.js";
import { candidate } from "./views-candidate.js";
import { methods } from "./views-methods.js";

const view = $("#view");
$("#mastDate").textContent = new Date().toLocaleDateString("en-GB", { day: "numeric", month: "long", year: "numeric" });
setTarget(state.target);

function resolve() {
  const raw = location.hash.slice(1) || "/";
  const [path, qs] = raw.split("?");
  const q = new URLSearchParams(qs || "");
  const p = path.split("/").filter(Boolean);
  if (!p.length) return { nav: "home", ...home() };
  if (p[0] === "discover") return { nav: "discover", ...discover(q.get("t") || state.target) };
  if (p[0] === "results") { const t = T(p[1]) || T(state.target); setTarget(t.key); return { nav: "results", ...results(t) }; }
  if (p[0] === "compare") { const t = T(p[1]) || T(state.target); setTarget(t.key); return { nav: "results", ...compare(t, (q.get("ids") || "").split(",").filter(Boolean)) }; }
  if (p[0] === "candidate") {
    const id = decodeURIComponent(p[1] || "");
    const t = D.targets.find((x) => x.candidates.some((c) => c.id === id));
    if (t) { setTarget(t.key); return { nav: "results", ...candidate(t, t.candidates.find((c) => c.id === id)) }; }
  }
  if (p[0] === "methods") return { nav: "methods", ...methods(p[1]) };
  return { nav: "home", ...notFound() };
}
function notFound() {
  return { title: "Not found", html: `<section class="sec"><h1 class="dh" style="font-size:clamp(3rem,8vw,7rem)">Page <em>not found.</em></h1><p class="stand">That entry does not exist in this preview. <a href="#/">Return to the index.</a></p></section>` };
}

let cleanups = [], first = true, token = 0;
function apply(r) {
  cleanups.forEach((f) => f && f()); cleanups = [];
  view.innerHTML = r.html;
  document.title = `${r.title} — AffinityLens`;
  $$("[data-nav]").forEach((a) => (a.dataset.nav === r.nav ? a.setAttribute("aria-current", "page") : a.removeAttribute("aria-current")));
  $("#siteNav").classList.remove("open"); $("#menuBtn").setAttribute("aria-expanded", "false");
  document.documentElement.style.setProperty("--read", "0");
  if (r.anchor && $("#" + r.anchor)) $("#" + r.anchor).scrollIntoView(); else window.scrollTo(0, 0);
  fitMols(view);
  splitLines(view);
  cleanups.push(observeIn(view));
  const hooks = {};
  cleanups.push(rail(view, r.folio || ""));
  if (r.mount) { const c = r.mount(view, hooks); cleanups.push(c); }
  cleanups.push(scrub(view, hooks));
}

async function go() {
  const my = ++token;
  const r = resolve();
  if (first || reduce || !document.startViewTransition) { first = false; apply(r); return; }
  const edge = $(".turn-edge") || document.body.appendChild(Object.assign(document.createElement("div"), { className: "turn-edge" }));
  edge.classList.remove("go"); void edge.offsetWidth; edge.classList.add("go");
  const vt = document.startViewTransition(() => { if (my === token) apply(r); });
  try { await vt.finished; } catch (e) { /* skipped */ }
}
addEventListener("hashchange", go);
go();

$("#menuBtn").addEventListener("click", () => { const n = $("#siteNav"); const o = n.classList.toggle("open"); $("#menuBtn").setAttribute("aria-expanded", String(o)); });
document.addEventListener("keydown", (e) => { if (e.key === "Escape") { $("#siteNav").classList.remove("open"); $("#menuBtn").setAttribute("aria-expanded", "false"); } });
