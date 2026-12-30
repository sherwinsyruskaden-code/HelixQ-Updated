import { $, $$, state, byKey, targets, reduced } from './util.js';
import { initGL, unmount as unmountGL } from './gl.js';
import { initCursor, initKinetic, wipe, poke } from './fx.js';
import { landing } from './landing.js';
import { discover } from './discover.js';
import { results } from './results.js';
import { candidate } from './candidate.js';
import { methods } from './methods.js';
import { plainLanding, plainDiscover, plainResults, plainCandidate, plainMethods } from './plain.js';

const view = $('#view');
let current = null, plain = localStorage.getItem('al5.plain') === '1' || location.search.includes('plain');
let navigating = false, curHash = null;

initGL($('#gl'));
initCursor();
initKinetic();

const STAGE_NAMES = { generate: 'GENERATE', filter: 'FILTER', predict: 'PREDICT', check: 'CHECK' };

function parse(hash) {
  const p = (hash || '#/').replace(/^#\/?/, '').split('/').filter(Boolean).map(decodeURIComponent);
  const [name = '', a, b] = p;
  if (name === 'discover') return { name, stage: a && STAGE_NAMES[a] ? a : '', key: '' };
  if (name === 'results') return { name, key: byKey(a) ? a : state.key };
  if (name === 'candidate') return { name, id: a || '' };
  if (name === 'methods') return { name };
  return { name: 'landing' };
}
const label = (r) => ({ landing: 'INDEX', discover: r.stage ? STAGE_NAMES[r.stage] : 'TARGET', results: 'CHOOSE', candidate: r.id, methods: 'METHODS' }[r.name]);
const titleOf = (r) => `${{ landing: 'Index', discover: r.stage ? STAGE_NAMES[r.stage].toLowerCase() : 'Target', results: 'Shortlist', candidate: r.id, methods: 'Research and methods' }[r.name]} / AffinityLens concept 5`;

function mountRoute(r) {
  current?.unmount?.(); current = null;
  unmountGL();
  $('#bloom2d').classList.remove('on');
  document.body.className = `route-${r.name}${plain ? ' plain' : ''}`;
  view.innerHTML = '';
  window.scrollTo(0, 0);
  const P = plain;
  const nav = (h) => go(h);
  const f = {
    landing: P ? plainLanding : landing,
    discover: P ? plainDiscover : discover,
    results: P ? plainResults : results,
    candidate: P ? plainCandidate : candidate,
    methods: P ? plainMethods : methods,
  }[r.name];
  try { current = f(view, r, nav) || null; } catch (e) { console.error(e); view.innerHTML = `<div class="plainpage"><h1>Something broke</h1><p>${String(e.message)}. Try Plain view.</p></div>`; }
  document.title = titleOf(r);
  markNav(r);
  $('#live').textContent = document.title;
  view.focus({ preventScroll: true });
  poke(2000);
}

function markNav(r) {
  const act = r.name === 'discover' ? (r.stage || 'target') : (r.name === 'results' || r.name === 'candidate') ? 'choose' : '';
  $$('#index a').forEach((a) => { const on = a.dataset.stage === act; a.classList.toggle('on', on); on ? a.setAttribute('aria-current', 'page') : a.removeAttribute('aria-current'); });
  $('#index a[data-stage=choose]').setAttribute('href', `#/results/${state.key}`);
  $('#tool-methods').classList.toggle('on', r.name === 'methods');
  $('#plain-toggle').setAttribute('aria-pressed', String(plain));
  $('#plain-toggle .lbl').textContent = plain ? 'Experimental view' : 'Plain view';
}

async function go(hash, { push = true } = {}) {
  if (navigating) return;
  if (hash === curHash && push) return;
  const r = parse(hash);
  navigating = true;
  const tone = r.name === 'candidate' ? 'hot' : 'acid';
  await wipe(label(r), async () => {
    if (push && location.hash !== hash) { suppress = true; location.hash = hash; }
    curHash = hash;
    mountRoute(r);
  }, tone);
  navigating = false;
}
let suppress = false;
addEventListener('hashchange', () => { if (suppress) { suppress = false; return; } go(location.hash || '#/', { push: false }); });

document.addEventListener('click', (e) => {
  if (e.defaultPrevented || e.button !== 0 || e.metaKey || e.ctrlKey || e.shiftKey) return;
  const a = e.target.closest('a[href^="#/"]');
  if (!a) return;
  e.preventDefault();
  go(a.getAttribute('href'));
});

document.addEventListener('al5:key', () => markNav(parse(location.hash)));

$('#plain-toggle').addEventListener('click', () => {
  plain = !plain;
  localStorage.setItem('al5.plain', plain ? '1' : '0');
  const r = parse(location.hash);
  mountRoute(r);
});

// first load: no wipe, just an entrance
curHash = location.hash || '#/';
mountRoute(parse(curHash));
document.documentElement.classList.add('ready');

window.__al5 = { go, parse };
