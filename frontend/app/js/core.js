// Shared page behaviours: line-by-line text reveals, in-view reveals, scroll scrubbing, contents rail.
import { drawMol } from "./charts.js";
export const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
export const $ = (s, r = document) => r.querySelector(s);
export const $$ = (s, r = document) => [...r.querySelectorAll(s)];

export const state = {
  target: sessionStorage.getItem("al2.target") || "covid19_mpro",
  sel: new Set(JSON.parse(sessionStorage.getItem("al2.sel") || "[]")),
};
export const setTarget = (k) => { state.target = k; sessionStorage.setItem("al2.target", k); const a = $("#navResults"); if (a) a.href = `#/results/${k}`; };
export const saveSel = () => sessionStorage.setItem("al2.sel", JSON.stringify([...state.sel]));

/** Split headings into masked words and number them by visual line. */
export function splitLines(root) {
  $$(".split", root).forEach((el) => {
    const walk = (node) => {
      [...node.childNodes].forEach((n) => {
        if (n.nodeType === 3) {
          const frag = document.createDocumentFragment();
          n.textContent.split(/(\s+)/).forEach((tok) => {
            if (!tok) return;
            if (/^\s+$/.test(tok)) frag.appendChild(document.createTextNode(" "));
            else { const m = document.createElement("span"); m.className = "wm"; m.innerHTML = `<span></span>`; m.firstChild.textContent = tok; frag.appendChild(m); }
          });
          n.replaceWith(frag);
        } else if (n.nodeType === 1 && n.tagName !== "BR") walk(n);
      });
    };
    walk(el);
    const words = $$(".wm", el);
    let lastTop = null, line = -1, k = 0;
    words.forEach((w) => {
      const top = Math.round(w.getBoundingClientRect().top / 8);
      if (lastTop === null || Math.abs(top - lastTop) > 2) { line++; k = 0; lastTop = top; }
      w.firstChild.style.setProperty("--l", line); w.firstChild.style.setProperty("--w", k++);
    });
    el.classList.add("ready");
  });
}

/** One IntersectionObserver for reveal classes. */
export function observeIn(root) {
  const els = $$(".rv,.split,.wipe,[data-io]", root);
  if (reduce) { els.forEach((e) => e.classList.add("in")); return () => {}; }
  const io = new IntersectionObserver((es) => es.forEach((e) => { if (e.isIntersecting) { e.target.classList.add("in"); io.unobserve(e.target); } }), { threshold: 0.12, rootMargin: "0px 0px -6% 0px" });
  els.forEach((e) => io.observe(e));
  return () => io.disconnect();
}

/** Scroll scrubbing: elements with data-scrub get --p (0..1). data-scrub="mol" also draws the molecule inside. */
export function scrub(root, hooks = {}) {
  const els = $$("[data-scrub]", root);
  if (!els.length) return () => {};
  let tick = false;
  const upd = () => {
    tick = false;
    const vh = innerHeight;
    els.forEach((el) => {
      const r = el.getBoundingClientRect();
      if (r.bottom < -50 || r.top > vh + 50) return;
      const p = reduce ? 1 : Math.min(1, Math.max(0, (vh * 0.92 - r.top) / (Math.min(r.height, vh) * 0.75 + vh * 0.08)));
      el.style.setProperty("--p", p.toFixed(3));
      const kind = el.dataset.scrub;
      if (kind === "mol") drawMol(el, p);
      if (hooks[kind]) hooks[kind](p, el);
    });
  };
  const on = () => { if (!tick) { tick = true; requestAnimationFrame(upd); } };
  addEventListener("scroll", on, { passive: true }); addEventListener("resize", on);
  upd();
  return () => { removeEventListener("scroll", on); removeEventListener("resize", on); };
}

/** Contents rail: lists [data-toc] sections, highlights the one in view, fills a progress line. */
export function rail(root, folio = "") {
  const r = $("#rail"), list = $("#railList");
  const secs = $$("[data-toc]", root);
  list.innerHTML = "";
  $("#railFolio").textContent = folio;
  if (secs.length < 2) { r.hidden = true; document.body.dataset.rail = "0"; return () => {}; }
  r.hidden = false;
  secs.forEach((s, i) => {
    if (!s.id) s.id = "sec-" + i;
    const li = document.createElement("li");
    li.innerHTML = `<a href="#${s.id}"><b>${i + 1}</b><span></span></a>`;
    li.querySelector("span").textContent = s.dataset.toc;
    li.firstChild.addEventListener("click", (e) => { e.preventDefault(); s.scrollIntoView({ behavior: reduce ? "auto" : "smooth", block: "start" }); s.setAttribute("tabindex", "-1"); s.focus({ preventScroll: true }); });
    list.appendChild(li);
  });
  const links = $$("a", list);
  let tick = false;
  const upd = () => {
    tick = false;
    let cur = 0;
    secs.forEach((s, i) => { if (s.getBoundingClientRect().top < innerHeight * 0.4) cur = i; });
    links.forEach((a, i) => { a.classList.toggle("on", i === cur); i === cur ? a.setAttribute("aria-current", "location") : a.removeAttribute("aria-current"); });
    const max = document.documentElement.scrollHeight - innerHeight;
    const f = max > 0 ? Math.min(1, scrollY / max) : 0;
    list.style.setProperty("--rp", f.toFixed(3));
    document.documentElement.style.setProperty("--read", f.toFixed(3));
  };
  const on = () => { if (!tick) { tick = true; requestAnimationFrame(upd); } };
  addEventListener("scroll", on, { passive: true }); addEventListener("resize", on);
  upd();
  return () => { removeEventListener("scroll", on); removeEventListener("resize", on); };
}

/** Download helper: builds a file in the browser from the data. */
export function download(name, text, type) {
  const url = URL.createObjectURL(new Blob([text], { type }));
  const a = document.createElement("a"); a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}
export const arrow = `<svg viewBox="0 0 16 10" fill="none" stroke="currentColor" stroke-width="1.5" aria-hidden="true"><path d="M0 5h14M10 1l4 4-4 4"/></svg>`;

/** Tighten each molecule svg's viewBox around its drawing, padded to 4:3, so structures fill their plates. */
export function fitMols(root) {
  $$(".mol svg", root).forEach((svg) => {
    try {
      const b = svg.getBBox();
      if (!b.width || !b.height) return;
      const pad = Math.max(b.width, b.height) * 0.07;
      let w = b.width + 2 * pad, h = b.height + 2 * pad;
      if (w / h < 4 / 3) w = (h * 4) / 3; else h = (w * 3) / 4;
      const cx = b.x + b.width / 2, cy = b.y + b.height / 2;
      svg.setAttribute("viewBox", `${(cx - w / 2).toFixed(1)} ${(cy - h / 2).toFixed(1)} ${w.toFixed(1)} ${h.toFixed(1)}`);
      svg.dataset.fit = "1";
    } catch (e) { /* not rendered */ }
  });
}
