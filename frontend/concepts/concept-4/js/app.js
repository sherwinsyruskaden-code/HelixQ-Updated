import { $, $$, reduced, D, target } from './util.js';
import { spring, cells, reveal } from './fx.js';
import * as landing from './landing.js';
import * as discover from './discover.js';
import * as results from './results.js';
import * as candidate from './candidate.js';
import * as research from './research.js';

const view = $('#view'), veil = $('#veil');
let current = null, first = true, busy = false, pending = null;

const routes = [
  [/^\/?$/, landing, 'Home'],
  [/^\/discover(?:\/(\w+))?$/, discover, 'Discover'],
  [/^\/results\/(\w+)$/, results, 'Results'],
  [/^\/candidate\/([\w-]+)$/, candidate, 'Candidate'],
  [/^\/research(?:\/([\w-]+))?$/, research, 'Research and methods'],
];

async function go() {
  const path = location.hash.replace(/^#/, '') || '/';
  const hit = routes.map(([re, mod, label]) => [re.exec(path), mod, label]).find(([m]) => m);
  if (busy) { pending = path; return; }
  busy = true;
  const [m, mod, label] = hit || [null, landing, 'Home'];
  const animate = !first && !reduced.matches;
  if (animate) await veilIn();
  current?.destroy?.();
  view.innerHTML = '';
  scrollTo(0, 0);
  current = mod.mount(view, ...(m ? m.slice(1) : []));
  $('#pill-here').textContent = label;
  document.title = `${label} | AffinityLens - Concept 4`;
  closeMenu(true);
  reveal(view);
  if (!first) view.focus({ preventScroll: true });
  if (animate) await veilOut();
  first = false; busy = false;
  if (pending !== null) { pending = null; go(); }
}
addEventListener('hashchange', go);

// ---- membrane veil page transition ----
const ease = 'cubic-bezier(.5,1.25,.4,1)';
function origin() { const r = $('#pill').getBoundingClientRect(); return [r.left + r.width / 2, r.top + r.height / 2]; }
function veilIn() {
  const [x, y] = origin(); veil.style.display = 'block';
  return veil.animate([{ clipPath: `circle(0px at ${x}px ${y}px)` }, { clipPath: `circle(${Math.hypot(innerWidth, innerHeight) * 1.05}px at ${x}px ${y}px)` }], { duration: 520, easing: ease, fill: 'forwards' }).finished;
}
function veilOut() {
  const [x, y] = origin();
  const a = veil.animate([{ clipPath: `circle(${Math.hypot(innerWidth, innerHeight) * 1.05}px at ${x}px ${y}px)`, opacity: 1 }, { clipPath: `circle(${Math.hypot(innerWidth, innerHeight) * 1.05}px at ${x}px ${y}px)`, opacity: 0 }], { duration: 480, easing: 'ease-out', fill: 'forwards' });
  return a.finished.then(() => { veil.style.display = 'none'; veil.getAnimations().forEach((x) => x.cancel()); });
}

// ---- floating pill navigation ----
const pill = $('#pill'), panel = $('#pill-panel'), btn = $('#pill-menu');
const T = D.targets;
panel.innerHTML = `<div class="pp-inner"><div class="pp-grid">
  <section><h2>Explore</h2><a href="#/">Home</a><a href="#/discover">Discover: start a search</a><a href="#/research">Research and methods</a></section>
  <section><h2>Shortlists</h2>${T.map((t) => `<a href="#/results/${t.key}"><span>${t.disease}</span><small>${t.name.split(' (')[0]}</small></a>`).join('')}</section>
  <section><h2>Methods</h2>${[['benchmarks', 'Benchmarks'], ['qubo', 'QUBO optimiser'], ['evaluation', 'Model evaluation'], ['datasets', 'Datasets'], ['uncertainty', 'Uncertainty'], ['limits', 'Methods and limits']].map(([k, l]) => `<a href="#/research/${k}">${l}</a>`).join('')}</section>
</div></div>`;
let open = false, h = 0;
const sp = spring(0, (v) => { panel.style.height = `${Math.max(0, v * h)}px`; panel.style.opacity = Math.min(1, v * 1.4); pill.style.setProperty('--open', v); }, { k: 190, c: 17 });
function setMenu(o) {
  open = o; btn.setAttribute('aria-expanded', o); panel.setAttribute('aria-hidden', !o); pill.classList.toggle('open', o);
  panel.inert = !o;
  h = $('.pp-inner', panel).offsetHeight; sp.go(o ? 1 : 0);
}
function closeMenu(now) { if (!open) return; if (now) { setMenu(false); } else setMenu(false); }
panel.inert = true;
btn.addEventListener('click', () => setMenu(!open));
addEventListener('keydown', (e) => { if (e.key === 'Escape' && open) { setMenu(false); btn.focus(); } });
document.addEventListener('pointerdown', (e) => { if (open && !pill.contains(e.target)) setMenu(false); });
panel.addEventListener('click', (e) => { if (e.target.closest('a')) setMenu(false); });

cells($('#cells'));
go();
