import { D, $, $$, reduced, esc } from './util.js';
import * as GL from './gl.js';
import * as V from './views.js';

history.scrollRestoration = 'manual';
const main = $('#main'), veil = $('#veil'), where = $('#where');
const short = (t) => ({ covid19_mpro: 'SARS-CoV-2 Mpro', cancer_egfr: 'EGFR', hiv_protease: 'HIV-1 protease', alzheimers_ache: 'AChE' }[t.key] || t.name);

const LINKS = [
  ['01', 'Overview', '#/', 'The story, from organism to molecule'],
  ['02', 'Discover', '#/discover', 'Choose a target and replay a real run'],
  ['03', 'Results', '#/results/covid19_mpro', 'The ten candidates, with intervals'],
  ['04', 'Target protein', '#/protein', 'Experimental structure with its own ligand'],
  ['05', 'Research and methods', '#/methods', 'Evaluation, QUBO, datasets, limits'],
];
$('#menuLinks').innerHTML = LINKS.map((l, i) => `<li style="--i:${i}"><a href="${l[2]}" data-n="${i}"><span class="mono n">${l[0]}</span><span class="t display">${l[1]}</span><span class="d">${l[3]}</span></a></li>`).join('');
$('#menuTargets').innerHTML = D.targets.map((t, i) => `<li style="--i:${i + 5}"><a href="#/results/${t.key}"><span class="mono">${esc(t.disease)}</span><b>${esc(short(t))}</b></a></li>`).join('');

/* ---------------------------------------------------------------- menu */
const menu = $('#menu'), btn = $('#menuBtn');
function setMenu(open) {
  const r = btn.getBoundingClientRect();
  menu.style.setProperty('--mx', `${r.left + r.width / 2}px`);
  menu.style.setProperty('--my', `${r.top + r.height / 2}px`);
  document.body.classList.toggle('menu-open', open);
  menu.classList.toggle('open', open);
  btn.setAttribute('aria-expanded', open);
  menu.setAttribute('aria-hidden', !open);
  menu.inert = !open;
  btn.querySelector('span').textContent = open ? 'Close' : 'Menu';
  if (open) setTimeout(() => $('a', menu)?.focus(), 350);
  else if (document.activeElement && menu.contains(document.activeElement)) btn.focus();
}
btn.addEventListener('click', () => setMenu(!menu.classList.contains('open')));
menu.addEventListener('click', (e) => { if (e.target.closest('a')) setMenu(false); });
addEventListener('keydown', (e) => {
  if (e.key === 'Escape' && menu.classList.contains('open')) setMenu(false);
  if (e.key === 'Tab' && menu.classList.contains('open')) {
    const f = [btn, ...$$('a', menu)];
    const i = f.indexOf(document.activeElement);
    if (e.shiftKey && i <= 0) { f[f.length - 1].focus(); e.preventDefault(); }
    else if (!e.shiftKey && i === f.length - 1) { f[0].focus(); e.preventDefault(); }
  }
});
let lastY = 0;
addEventListener('scroll', () => {
  const y = scrollY;
  document.body.classList.toggle('scrolled', y > 40);
  lastY = y;
}, { passive: true });

/* ---------------------------------------------------------------- router */
const parse = () => {
  const parts = location.hash.replace(/^#\/?/, '').split('/').filter(Boolean).map(decodeURIComponent);
  return { name: parts[0] || 'home', params: parts.slice(1) };
};
const TABLE = {
  home: [V.landing, 'Overview', 0],
  discover: [V.discover, 'Discover', 1],
  results: [V.results, 'Results', 2],
  candidate: [V.candidate, 'Candidate', 2],
  protein: [V.protein, 'Target protein', 3],
  methods: [V.methods, 'Research and methods', 4],
};
let cleanup = null, token = 0, first = true, curKey = null;

function wipe(dir) {
  if (reduced()) return Promise.resolve();
  const line = veil.firstElementChild;
  const opts = { duration: dir === 'in' ? 420 : 520, easing: 'cubic-bezier(.7,0,.15,1)', fill: 'forwards' };
  line.animate([{ transform: 'translateY(100vh)' }, { transform: 'translateY(0)' }], opts);
  const a = veil.animate(
    dir === 'in' ? [{ clipPath: 'inset(100% 0 0 0)' }, { clipPath: 'inset(0 0 0 0)' }] : [{ clipPath: 'inset(0 0 0 0)' }, { clipPath: 'inset(0 0 100% 0)' }], opts);
  return a.finished.catch(() => {});
}

async function route() {
  let { name, params } = parse();
  if (!TABLE[name]) name = 'home';
  const key = name + '/' + params.join('/');
  if (key === curKey) return;
  curKey = key;
  const my = ++token;
  const [view, label, nav] = TABLE[name];
  if (!first) await wipe('in');
  if (my !== token) return;
  cleanup?.();
  main.innerHTML = '';
  window.scrollTo(0, 0);
  setMenu(false);
  document.body.dataset.route = name;
  let extra = '';
  if (name === 'results') extra = ' / ' + short(D.targets.find((t) => t.key === params[0]) || D.targets[0]);
  if (name === 'candidate') extra = ' / ' + (params[0] || '');
  where.textContent = `${String(nav + 1).padStart(2, '0')} / ${label}${extra}`;
  document.title = `${label} | AffinityLens concept 1`;
  $$('#menuLinks a').forEach((a, i) => i === nav ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current'));
  GL.init();
  cleanup = view(main, params) || null;
  main.classList.remove('enter'); void main.offsetWidth; main.classList.add('enter');
  if (!first) { await wipe('out'); veil.getAnimations().forEach((a) => a.cancel()); veil.firstElementChild.getAnimations().forEach((a) => a.cancel()); }
  else main.focus({ preventScroll: true });
  first = false;
}
addEventListener('hashchange', route);
route();
