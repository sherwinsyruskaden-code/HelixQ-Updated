import { D, h, $, log } from './util.js';
import { toggleTheme } from './main.js';

let open = false;
function commands() {
  const c = [
    { g: 'Go', t: 'Overview', k: 'landing home', f: () => (location.hash = '#/') },
    { g: 'Go', t: 'Discovery workflow', k: 'discover start run', f: () => (location.hash = '#/discover') },
    { g: 'Go', t: 'Research and methods', k: 'benchmarks qubo evaluation datasets uncertainty limits', f: () => (location.hash = '#/research') },
  ];
  for (const t of D.targets) {
    c.push({ g: 'Results', t: `${t.name}`, k: `${t.disease} results shortlist`, f: () => (location.hash = '#/results/' + t.key), hint: t.disease });
    c.push({ g: 'Replay', t: `Replay run: ${t.name}`, k: 'discover run replay ' + t.disease, f: () => (location.hash = '#/discover?t=' + t.key), hint: t.unit });
  }
  const m = /#\/(results|candidate)\/(.*)/.exec(location.hash);
  let tk = D.targets[0].key; if (m) { const k = decodeURIComponent(m[2]); const t = D.targets.find((x) => x.key === k) || D.targets.find((x) => x.candidates.some((c) => c.id === k)); if (t) tk = t.key; }
  const tgt = D.targets.find((t) => t.key === tk);
  for (const x of tgt.candidates) c.push({ g: 'Candidate', t: `#${x.rank} ${x.id}`, k: `${x.method} ${x.novelty}`, f: () => (location.hash = '#/candidate/' + x.id), hint: `${x.pred} ${tgt.unit}` });
  c.push({ g: 'Action', t: 'Toggle paper / graphite theme', k: 'light dark', f: toggleTheme });
  c.push({ g: 'Action', t: 'Show or hide run log', k: 'log terminal', f: () => $('#dock').classList.toggle('min') });
  return c;
}
export function openPalette() {
  if (open) return; open = true;
  const prev = document.activeElement; const all = commands(); let sel = 0, shown = all;
  const input = h('input', { type: 'text', placeholder: 'Jump to a view, target, candidate or action', 'aria-label': 'Command palette', role: 'combobox', 'aria-expanded': 'true', 'aria-controls': 'pal-list' });
  const list = h('ul', { id: 'pal-list', role: 'listbox' });
  const bd = h('div', { class: 'pal-bd' }, h('div', { class: 'pal', role: 'dialog', 'aria-modal': 'true', 'aria-label': 'Command palette' }, input, list));
  const paint = () => {
    list.textContent = '';
    shown.slice(0, 40).forEach((c, i) => list.append(h('li', { role: 'option', 'aria-selected': i === sel, onclick: () => run(c), onpointermove: () => { sel = i; mark(); } }, h('span', { class: 'g' }, c.g), h('span', {}, c.t), c.hint ? h('span', { class: 'hint' }, c.hint) : null)));
    if (!shown.length) list.append(h('li', {}, 'No match'));
  };
  const mark = () => [...list.children].forEach((li, i) => { li.setAttribute('aria-selected', i === sel); if (i === sel) li.scrollIntoView({ block: 'nearest' }); });
  const close = () => { open = false; bd.remove(); prev?.focus?.(); };
  const run = (c) => { close(); log('sel', `palette: ${c.t}`); c.f(); };
  input.addEventListener('input', () => {
    const q = input.value.toLowerCase().split(/\s+/).filter(Boolean);
    shown = all.filter((c) => q.every((w) => (c.g + ' ' + c.t + ' ' + c.k).toLowerCase().includes(w))); sel = 0; paint();
  });
  bd.addEventListener('keydown', (e) => {
    if (e.key === 'Escape') { close(); }
    else if (e.key === 'ArrowDown') { sel = Math.min(sel + 1, Math.min(shown.length, 40) - 1); mark(); e.preventDefault(); }
    else if (e.key === 'ArrowUp') { sel = Math.max(sel - 1, 0); mark(); e.preventDefault(); }
    else if (e.key === 'Enter') { if (shown[sel]) run(shown[sel]); }
    else if (e.key === 'Tab') e.preventDefault();
  });
  bd.addEventListener('pointerdown', (e) => { if (e.target === bd) close(); });
  paint(); $('#palette-root').append(bd); input.focus();
}
