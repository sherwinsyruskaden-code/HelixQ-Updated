import { D, $, h, icon, log, logLines, onLog, reduced, isMobile, clamp, findCandidate, targetByKey } from './util.js';
import { openPalette } from './palette.js';

const VIEWS = {
  '': () => import('./landing.js'), discover: () => import('./discover.js'), results: () => import('./results.js'),
  candidate: () => import('./candidate.js'), research: () => import('./research.js'),
};
const ss = { get: (k, d) => sessionStorage.getItem('al3-' + k) || d, set: (k, v) => sessionStorage.setItem('al3-' + k, v) };
export const app = { crumbs: [], navigate: (p) => { location.hash = p; } };
let current = null, currentName = null, token = 0;

function buildRail() {
  const rail = $('#rail'); rail.textContent = '';
  const inn = h('div', { class: 'rail-in' });
  inn.append(h('a', { class: 'brand', href: '#/', 'aria-label': 'AffinityLens home' }, h('span', { class: 'brand-mark' }), h('b', {}, 'AffinityLens')));
  const nav = h('div', { class: 'rail-nav' }); nav.append(h('span', { class: 'rail-ind' }));
  const items = [['', 'home', 'Overview', '#/'], ['discover', 'flow', 'Discover', '#/discover'],
    ['results', 'table', 'Results', () => '#/results/' + ss.get('target', D.targets[0].key)],
    ['candidate', 'atom', 'Candidate', () => '#/candidate/' + ss.get('cand', D.targets[0].candidates[0].id)],
    ['research', 'book', 'Research and methods', '#/research']];
  for (const [k, ic, label, href] of items) {
    const a = h('a', { class: 'ri', 'data-k': k, href: typeof href === 'function' ? href() : href, title: label }, icon(ic), h('span', {}, label));
    a.addEventListener('focus', () => { if (typeof href === 'function') a.href = href(); }); a.addEventListener('pointerenter', () => { if (typeof href === 'function') a.href = href(); });
    nav.append(a);
  }
  inn.append(nav);
  const bot = h('div', { class: 'rail-bot' },
    h('button', { class: 'ri', type: 'button', onclick: () => openPalette(), title: 'Command palette (Ctrl+K)' }, icon('search'), h('span', {}, 'Command palette')),
    h('button', { class: 'ri', type: 'button', onclick: toggleTheme, title: 'Toggle light and dark' }, icon('sun'), h('span', {}, 'Paper / graphite theme')),
    h('button', { class: 'ri hide-m', type: 'button', onclick: () => $('#dock').classList.toggle('min'), title: 'Show or hide run log' }, icon('term'), h('span', {}, 'Run log')));
  inn.append(bot); rail.append(inn);
}
export function toggleTheme() {
  const d = document.documentElement; const n = d.dataset.theme === 'dark' ? 'light' : 'dark';
  d.dataset.theme = n; try { localStorage.setItem('al3-theme', n); } catch (e) {} log('sys', `theme: ${n === 'dark' ? 'graphite' : 'paper'}`);
}
function placeRail(name) {
  const nav = $('.rail-nav'), ind = $('.rail-ind'); const links = [...nav.querySelectorAll('.ri')];
  links.forEach((a) => { if (a.dataset.k === name) a.setAttribute('aria-current', 'page'); else a.removeAttribute('aria-current'); });
  const i = links.findIndex((a) => a.dataset.k === name); if (i < 0) return;
  if (isMobile()) { ind.style.width = 100 / links.length + '%'; ind.style.transform = `translateX(${i * 100}%)`; }
  else { ind.style.width = ''; ind.style.transform = `translateY(${links[i].offsetTop}px)`; }
}
function buildTop() {
  const t = $('#top'); t.textContent = '';
  t.append(h('nav', { class: 'crumbs', id: 'crumbs', 'aria-label': 'Breadcrumb' }), h('span', { class: 'spacer' }),
    h('span', { class: 'chip hide-m', id: 'runchip' }, h('span', { class: 'dot', id: 'rundot' }), h('span', { id: 'runtxt' }, 'static prototype · recorded runs')),
    h('button', { class: 'kbtn', type: 'button', onclick: () => openPalette(), 'aria-label': 'Open command palette' }, icon('search', 15), h('span', { class: 't' }, 'Search or jump'), h('kbd', { class: 't' }, 'Ctrl K')),
    h('button', { class: 'ibtn', type: 'button', onclick: toggleTheme, 'aria-label': 'Toggle theme' }, icon('sun')));
}
export function setCrumbs(list) {
  const c = $('#crumbs'); c.textContent = '';
  list.forEach((x, i) => { if (i) c.append(h('span', { class: 'sep' }, '/')); c.append(x.href ? h('a', { href: x.href }, x.label) : h('span', { class: 'cur' }, x.label)); });
}
export function setLive(on, text) { $('#rundot').classList.toggle('live', on); $('#runtxt').textContent = text || 'static prototype · recorded runs'; }

function buildDock() {
  const d = $('#dock'); d.textContent = '';
  const body = h('div', { class: 'dock-b', role: 'log', 'aria-live': 'off' });
  const cnt = h('span', { class: 'faint mono' }, '0');
  const head = h('div', { class: 'dock-h' }, icon('term', 14), h('span', { class: 'lbl' }, 'Run log'), cnt, h('span', { class: 'spacer' }),
    h('button', { class: 'ibtn', type: 'button', 'aria-label': 'Collapse or expand run log', onclick: () => d.classList.toggle('min') }, icon('menu', 14)));
  head.addEventListener('pointerdown', (e) => {
    if (e.target.closest('button')) return; head.setPointerCapture(e.pointerId); d.classList.remove('min');
    const y0 = e.clientY, h0 = body.offsetHeight;
    const mv = (ev) => d.style.setProperty('--dh', clamp(h0 + y0 - ev.clientY, 40, 420) + 'px');
    const up = () => { head.removeEventListener('pointermove', mv); head.removeEventListener('pointerup', up); };
    head.addEventListener('pointermove', mv); head.addEventListener('pointerup', up);
  });
  d.append(head, body); if (isMobile()) d.classList.add('min');
  const add = (l) => {
    body.append(h('div', { class: 'll' }, h('span', { class: 'ts' }, l.ts), h('span', { class: 'k ' + l.kind }, l.kind), h('span', {}, l.msg)));
    cnt.textContent = logLines.length; body.scrollTop = body.scrollHeight;
  };
  logLines.forEach(add); onLog(add);
}

async function route() {
  const my = ++token;
  const parts = decodeURIComponent(location.hash.slice(1).split('?')[0]).split('/'); const name = VIEWS[parts[1] ?? ''] ? (parts[1] ?? '') : '';
  const arg = parts.slice(2).join('/');
  if (name === 'results' && arg) ss.set('target', arg);
  if (name === 'candidate' && arg) { ss.set('cand', arg); const f = findCandidate(arg); if (f) ss.set('target', f.t.key); }
  const mod = await VIEWS[name]();
  if (my !== token) return;
  if (current && currentName === name && current.update) { current.update(arg); placeRail(name); return; }
  const swap = () => {
    current?.destroy?.(); const v = $('#view'); v.textContent = ''; v.classList.toggle('ws', !!mod.workspace); v.scrollTop = 0;
    const root = h('div', { class: 'page', style: { height: mod.workspace && !isMobile() ? '100%' : null } }); v.append(root);
    current = mod.mount(root, arg, { scroller: v }); currentName = name; placeRail(name);
    document.title = `AffinityLens · ${name || 'Overview'} (concept 3)`;
  };
  if (document.startViewTransition && !reduced() && current) await document.startViewTransition(swap).updateCallbackDone.catch(() => {}); else swap();
  log('sys', `route ${location.hash || '#/'}`);
}

buildRail(); buildTop(); buildDock();
log('sys', `session start · ${D.targets.length} recorded runs loaded · ${D.targets.reduce((a, t) => a + t.candidates.length, 0)} shortlisted candidates`);
D.targets.forEach((t) => log('sys', `run ${t.run} · ${t.name}`));
window.addEventListener('hashchange', route); route();
window.addEventListener('keydown', (e) => {
  if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') { e.preventDefault(); openPalette(); }
});
window.addEventListener('resize', () => placeRail(currentName ?? ''));
