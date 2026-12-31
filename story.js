/* The story: which screen the reader is on, how far through it, and what the stage and the panels show there. */
import { COLOURS, Loop, Marker, Stage, Strands } from './band.js';

const $ = id => document.getElementById(id), root = document.documentElement, TAU = 2 * Math.PI;
const WIDE = matchMedia('(min-width: 900px)'), CALM = matchMedia('(prefers-reduced-motion: reduce)');
const BAND = 0.42;                       // how wide the band is drawn for an arrow of size one, in units of length

/* ---- the voice: one switch for the words and the film ---- */
function voice(name) {
  const card = nearest(); root.dataset.voice = name;
  dispatchEvent(new Event('resize')); const film = $('film-player'); if (film) { const src = film.dataset[name]; if (!film.src.endsWith(src)) { film.pause(); film.src = src; } }
  if (card && scrollY > 200) card.scrollIntoView({ block: WIDE.matches ? 'center' : 'end' });
}
const nearest = () => [...document.querySelectorAll('.card')].map(c => [Math.abs(middle(c) - line()), c]).filter(([d]) => d < innerHeight / 2).sort((a, b) => a[0] - b[0])[0]?.[1];
const middle = el => { const r = el.getBoundingClientRect(); return r.top + r.height / 2; };
const line = () => innerHeight * (WIDE.matches ? 0.5 : 0.76);
for (const input of document.querySelectorAll('input[name=voice]')) input.addEventListener('change', () => voice(input.value));

start().catch(error => { root.classList.add('no3d'); console.error(error); });

async function start() {
  const answer = await fetch('data.json'); if (!answer.ok) throw new Error(`data.json: ${answer.status}`);
  const data = await answer.json(); root.classList.remove('no3d');          // the stage is measured only once it is shown
  const stage = new Stage($('stage')), N = data.route[0].re.length;

  /* ---- the shapes ---- */
  const circle = (R, field) => {
    const points = [], arrows = [];
    for (let i = 0; i < N; i++) { const f = TAU * i / N, c = Math.cos(f), s = Math.sin(f), [re, im] = field(i, f); points.push([R * c, R * s, 0]); arrows.push([-BAND * re * c, -BAND * re * s, BAND * im]); }
    return [points, arrows];
  };
  const at = [-3.5, 0, 5.1], rings = data.rings.map((ring, k) => {
    const loop = new Loop(N); loop.set(...circle(ring.radius, (i, f) => [ring.size * Math.cos(ring.turns * f), ring.size * Math.sin(ring.turns * f)])); loop.group.position.x = at[k]; return loop;
  });
  const route = new Loop(N), eight = new Loop(data.eight.points.length), marker = new Marker();
  eight.set(data.eight.points, data.eight.field.map(v => v.map(x => x * BAND)));
  const scaled = (v, by) => v.map(a => a.map(x => x * by)), mix = (x, y, t) => x + (y - x) * t, blend = (a, b, t) => a.map((p, i) => p.map((x, j) => mix(x, b[i][j], t)));
  /* A list of shapes in order, drawn at any place between its first (0) and its last (1). */
  const between = (list, t) => { const x = Math.max(0, Math.min(1, t)) * (list.length - 1), k = Math.min(list.length - 2, Math.floor(x)); return [list[k], list[k + 1], x - k]; };
  const bent = new Loop(data.bend[0].points.length), object = new Loop(data.object.points.length, 0.036), costly = new Loop(data.costs.points.length, 0.05), pushed = new Loop(data.nudges[0].states[0].points.length), before = new Loop(data.nudges[0].states[0].points.length, 0.02), fall = new Loop(data.descent[0].points.length);
  const knots = data.knots.map(k => { const loop = new Loop(k.points.length, 0.085); loop.set(k.points, k.points.map(() => [0, 0, 0])); loop.show('string'); return loop; });
  const cages = data.cages.map(c => new Strands(c.lines, 0.055, [COLOURS.string, COLOURS.edge, '#dfe6ee', '#e2b45a']));
  costly.set(data.costs.points, scaled(data.costs.field, 0.3)); before.show('string'); before.string.mesh.material.color.set('#6d7b8d');
  /* Every shape, by the screen that shows it. */
  const cast = { start: [route], hold: [bent], object: [object], costs: [costly], turns: rings, knots, nudge: [pushed, before], tests: [route], buckle: [fall], losing: [route], strands: cages, explore: [route, eight] };
  const everything = [...new Set(Object.values(cast).flat())];
  stage.scene.add(...everything.map(one => one.group), marker.group);

  /* The state at a place on the route, between two computed steps by a straight line. */
  const path = data.route;
  function state(s) {
    let k = path.findIndex(one => one.s >= s); if (k < 0) k = path.length - 1; if (k === 0) k = 1;
    const a = path[k - 1], b = path[k], t = Math.max(0, Math.min(1, (s - a.s) / (b.s - a.s))), mix = (x, y) => x + (y - x) * t;
    return { radius: mix(a.radius, b.radius), re: a.re.map((x, i) => mix(x, b.re[i])), im: a.im.map((x, i) => mix(x, b.im[i])), excess: mix(a.excess, b.excess), least: mix(a.least, b.least), terms: a.terms.map((x, i) => mix(x, b.terms[i])), turns: Math.abs(s - data.vanish) < 1e-6 ? null : s < data.vanish ? 1 : 0 };
  }
  const ends = [path[0].s, path.at(-1).s];

  /* ---- the ring as it is bent: writhe and twist ---- */
  const put = (id, text) => { $(id).textContent = text; }, slide = (id, t, says) => { $(id).value = Math.round(t * 1000); $(id).setAttribute('aria-valuetext', says); };
  const press = (name, k) => { for (const b of document.querySelectorAll(`[data-${name}]`)) b.setAttribute('aria-pressed', String(+b.dataset[name] === k)); };
  function showHold(t) {
    const [a, b, u] = between(data.bend, t), writhe = Math.abs(mix(a.Wr, b.Wr, u)), twist = 1 - writhe;
    bent.set(blend(a.points, b.points, u), scaled(blend(a.field, b.field, u), 0.3));
    $('b-writhe').style.flexGrow = writhe.toFixed(4); $('b-twist').style.flexGrow = twist.toFixed(4); put('v-writhe', writhe.toFixed(2)); put('v-twist', (1 - +writhe.toFixed(2)).toFixed(2));
    slide('s-hold', t, `crossing over ${writhe.toFixed(2)}, twisting ${twist.toFixed(2)}`); stage.look(24 - 14 * t, 40, [0, 0, 0], 1.45, 1.1); stage.dirty = true;
  }

  /* ---- the object: a string, then its arrows, then the band ---- */
  function showObject(p) {
    const grown = Math.min(1, p); object.show(p < 0.02 ? 'string' : p < 1.5 ? 'arrows' : 'both');
    object.set(data.object.points, scaled(data.object.field, 0.34 * grown)); stage.look(28, 32, [0, 0, 0], 1.55, 0.95); stage.dirty = true;
  }

  /* ---- the five costs: the loop painted by where each one falls ---- */
  const COSTS = ['Being long', 'Bending', 'Arrows that change', 'Arrows of the wrong length', 'Getting too close'];
  function showCost(k) {
    const cost = data.costs.densities[k], flat = Math.max(...cost.values) === 0, values = flat ? cost.values.map(() => 0.6) : cost.values;          // the same everywhere: one colour
    costly.string.paint(values); costly.show(k === 2 || k === 3 ? 'arrows' : 'string'); put('cost', COSTS[k]); press('cost', k);
    stage.look(62, 58, [0, 0, 0], 1.75, 1.3); stage.dirty = true;
  }

  /* ---- the knots and their floors ---- */
  const KNOTS = ['Plain ring', 'Trefoil', 'Figure-eight knot'];
  function showKnot(k) {
    const c = data.knots[k].crossings; knots.forEach((one, i) => one.group.visible = i === k); put('knot', KNOTS[k]); put('crossings', c ? `Needs ${c} crossings` : 'Needs no crossings'); press('knot', k);
    $('slabs').innerHTML = Array.from({ length: c }, (_, i) => `<rect x="35" y="${62 - 14 * i}" width="80" height="12"/>`).join('');
    stage.look(20, 12, [0, 0, 0], 1.25, 1.2); stage.dirty = true;
  }

  /* ---- a nudge: a free move, or a bend of the ring with one turn or with two ---- */
  const kind = { k: 0, t: 0.5 }, NUDGES = [null, data.nudges[0].states, data.nudges[1].states];
  function showNudge(k, t) {
    const fresh = kind.k !== k || !$('n-curve').getAttribute('d'); kind.k = k; kind.t = t;
    const list = NUDGES[k] ?? NUDGES[1], rest = list[(list.length - 1) / 2], most = Math.max(...list.map(one => Math.abs(one.change))), R = k === 2 ? 2.5 : 1.75;
    const ny = change => 60 - (k ? 46 * change / most : 0), nx = u => 12 + 296 * u;
    if (fresh) { $('n-curve').setAttribute('d', 'M' + list.map((one, i) => `${nx(i / (list.length - 1)).toFixed(1)} ${ny(one.change).toFixed(1)}`).join('L')); before.set(rest.points, rest.field.map(() => [0, 0, 0])); press('nudge', k); put('n-label', k ? 'Bend the ring' : 'Slide and tilt the ring'); }
    let change = 0;
    if (k) { const [a, b, u] = between(list, t); change = mix(a.change, b.change, u); pushed.set(blend(a.points, b.points, u), scaled(blend(a.field, b.field, u), BAND)); }
    else { const w = (t - 0.5) * 0.9, c = Math.cos(w), s = Math.sin(w), turn = p => [p[0] * c + p[2] * s, p[1], p[2] * c - p[0] * s], by = [(t - 0.5) * 1.1, 0, Math.abs(t - 0.5) * 0.5]; pushed.set(rest.points.map(p => turn(p).map((x, i) => x + by[i])), scaled(rest.field.map(turn), BAND)); }
    const said = (Math.abs(change) < 5e-5 ? '0' : (change > 0 ? '+' : '−') + Math.abs(change).toFixed(4));
    $('n-dot').setAttribute('cx', nx(t)); $('n-dot').setAttribute('cy', ny(change)); put('n-change', said); slide('s-nudge', t, `change in energy ${said}`);
    stage.look(24, 24, [0, 0, 0], R + 0.35, R * 0.62 + 0.25); stage.dirty = true;
  }

  /* ---- the two tests of the ring with two turns ---- */
  const tests = data.window, softest = tests[0].lam, stiffest = tests.at(-1).lam, soft = l => Math.log(l / softest) / Math.log(stiffest / softest);
  const largest = { arrow: Math.max(...tests.map(one => Math.abs(one.arrow))), bend: Math.max(...tests.map(one => Math.abs(one.bend))) };
  function showTests(t) {
    const lam = softest * (stiffest / softest) ** t, x = (lam - softest) / (stiffest - softest) * (tests.length - 1), k = Math.min(tests.length - 2, Math.floor(x)), a = tests[k], b = tests[k + 1], at = key => mix(a[key], b[key], x - k), R = at('radius'), r = at('size');
    route.set(...circle(R, (i, f) => [r * Math.cos(2 * f), r * Math.sin(2 * f)])); put('v-lam', lam.toFixed(2));
    const passes = { arrow: lam > data.edges.lk2_low, bend: lam < data.edges.lk2_high };
    for (const key of ['arrow', 'bend']) { const bar = $(`${key}-bar`), size = Math.sqrt(Math.abs(at(key)) / largest[key]) * 50; bar.style.cssText = `width:${size.toFixed(1)}%;${passes[key] ? 'left' : 'right'}:50%`; bar.className = passes[key] ? 'yes' : 'no'; put(`${key}-says`, passes[key] ? 'passes' : 'fails'); }
    slide('s-tests', t, `lambda ${lam.toFixed(2)}, arrow test ${passes.arrow ? 'passes' : 'fails'}, bending test ${passes.bend ? 'passes' : 'fails'}`); stage.look(24, 30, [0, 0, 0], 2.6, 1.7); stage.dirty = true;
  }
  const TESTED = [soft((softest + data.edges.lk2_low) / 2), soft(Math.sqrt(data.edges.lk2_low * data.edges.lk2_high)), 1];

  /* ---- the search that ends in the figure of eight ---- */
  const top = data.descent[0].energy, low = data.descent.at(-1).energy, fy = e => 108 - 94 * (e - low) / (top - low);
  $('f-curve').setAttribute('d', 'M' + data.descent.map((one, i) => `${(12 + 296 * i / (data.descent.length - 1)).toFixed(1)} ${fy(one.energy).toFixed(1)}`).join('L'));
  function showBuckle(t) {
    const [a, b, u] = between(data.descent, t), energy = mix(a.energy, b.energy, u), writhe = mix(a.Wr, b.Wr, u); fall.set(blend(a.points, b.points, u), scaled(blend(a.field, b.field, u), BAND));
    $('f-dot').setAttribute('cx', 12 + 296 * t); $('f-dot').setAttribute('cy', fy(energy)); put('f-energy', energy.toFixed(2)); put('f-writhe', writhe.toFixed(2)); put('f-twist', (2 - +writhe.toFixed(2)).toFixed(2));
    slide('s-buckle', t, `energy ${energy.toFixed(2)}, crossing over ${writhe.toFixed(2)}`); stage.look(205, 34 + 24 * t, [0, 0, 0], 2.75, 2.35 - 0.5 * t); stage.dirty = true;
  }

  /* ---- counting turns ---- */
  const count = { k: 1, u: 0 };
  function showCount(k, u, focus) {
    count.k = k; count.u = u; const ring = data.rings[k], f = TAU * u, R = ring.radius, a = ring.turns * f, L = BAND * ring.size;
    const c = Math.cos(f), s = Math.sin(f), inward = L * Math.cos(a);
    marker.set([at[k] + R * c, R * s, 0], [-inward * c * 1.35, -inward * s * 1.35, L * Math.sin(a) * 1.35], 1);
    marker.group.visible = focus; rings.forEach((one, i) => one.group.visible = !focus || i === k);
    $('needle').setAttribute('transform', `rotate(${-a * 180 / Math.PI} 60 60)`);
    $('count').textContent = focus ? Math.floor(ring.turns * u + 1e-6) : '–'; $('round').value = Math.round(u * 1000); $('round').setAttribute('aria-valuetext', `${Math.round(u * 100)} per cent of the way round, ${focus ? $('count').textContent : 'no'} turns counted`);
    for (const b of document.querySelectorAll('[data-ring]')) b.setAttribute('aria-pressed', String(focus && +b.dataset.ring === k));
    if (focus) stage.look(18, 34, [at[k], 0, 0], R + 0.55, R * 0.62 + 0.35); else stage.look(0, 38, [1.35, 0, 0], 6.4, 2);
    stage.dirty = true;
  }

  /* ---- losing the turn ---- */
  const stops = [...document.querySelectorAll('#losing .card')].map(c => c.dataset.s === 'first' ? ends[0] : c.dataset.s === 'last' ? ends[1] : c.dataset.s === 'vanish' ? data.vanish : +c.dataset.s);
  /* Each card has its place on the route. Between them the place moves smoothly and never backwards (a monotone cubic). */
  const rise = stops.slice(1).map((v, i) => v - stops[i]), slope = stops.map((_, i) => i === 0 ? rise[0] : i === stops.length - 1 ? rise[i - 1] : 2 * rise[i - 1] * rise[i] / (rise[i - 1] + rise[i]));
  const along = t => { const x = t * (stops.length - 1), k = Math.min(stops.length - 2, Math.floor(x)), h = x - k, g = h * h * (3 - 2 * h); return stops[k] + rise[k] * g + h * (1 - h) * ((1 - h) * slope[k] - h * slope[k + 1]); };
  const gx = t => 12 + 296 * t, gy = e => 104 - 90 * e / 5.4;
  $('curve').setAttribute('d', 'M' + Array.from({ length: 241 }, (_, i) => `${gx(i / 240).toFixed(1)} ${gy(state(along(i / 240)).excess).toFixed(1)}`).join('L'));
  $('from').setAttribute('y1', gy(path[0].excess)); $('from').setAttribute('y2', gy(path[0].excess));
  const split = ['length', 'bend', 'turn', 'size'].map(name => $(`t-${name}`)), most = Math.max(...path.flatMap(one => one.terms));          // the four bars share one scale
  let lost = 0, scene = '';
  function showRoute(t) {
    lost = t; const one = state(along(t)); route.set(...circle(one.radius, i => [one.re[i], one.im[i]]));
    route.R = one.radius;
    if (scene === 'losing') { marker.group.visible = true; marker.set([one.radius, 0, 0], [-BAND * one.re[0] * 1.35, 0, BAND * one.im[0] * 1.35], 0.6); }          // the white arrow stands where the least arrow is
    const x = gx(t), y = gy(one.excess); $('dot').setAttribute('cx', x); $('dot').setAttribute('cy', y); $('drop').setAttribute('x1', x); $('drop').setAttribute('x2', x); $('drop').setAttribute('y1', y); if (scene === 'losing') near();
    const turns = one.turns === null ? '–' : String(one.turns);
    $('energy').textContent = one.excess.toFixed(2); $('least').textContent = Math.abs(one.least).toFixed(2); $('left').textContent = turns;
    split.forEach((bar, i) => { bar.style.transform = `scaleX(${(one.terms[i] / most).toFixed(4)})`; bar.nextElementSibling.textContent = one.terms[i].toFixed(2); });
    $('where').value = Math.round(t * 1000); $('where').setAttribute('aria-valuetext', `energy ${one.excess.toFixed(2)}, shortest arrow ${Math.abs(one.least).toFixed(2)}, turns ${one.turns ?? 'cannot be counted'}`);
    stage.dirty = true;
  }
  /* The camera stands where the band will close, and comes nearer as the arrow there shrinks. */
  const near = () => { const c = 1 - Math.min(1, Math.abs(state(along(lost)).least)), g = c * c; stage.look(66, 34, [0.1 + (route.R - 0.2) * g, 0, 0], 1.75 - 0.75 * g, 1.2 - 0.35 * g); };

  /* ---- where the reader is ---- */
  let held = false, dressed = 'band', chosen = '1';
  const visible = name => {
    everything.forEach(one => one.group.visible = (cast[name] ?? []).includes(one)); marker.group.visible = false;
    if (name === 'explore') { eight.group.visible = chosen === '8'; route.group.visible = chosen !== '8'; }
  };
  function explore() {
    visible('explore'); const ring = data.rings[+chosen];
    if (chosen === '8') stage.look(205, 52, [0, 0, 0], 2.8, 1.8);
    else { route.set(...circle(ring.radius, (i, f) => [ring.size * Math.cos(ring.turns * f), ring.size * Math.sin(ring.turns * f)])); stage.look(30, 30, [0, 0, 0], ring.radius + 0.5, ring.radius * 0.6 + 0.4); }
    for (const b of document.querySelectorAll('[data-model]')) b.setAttribute('aria-pressed', String(b.dataset.model === chosen));
    stage.dirty = true;
  }
  /* How far through the cards of a screen: 0 at the first, 1 at the second, and so on. */
  function progress(section) {
    const y = section.cards.map(middle), l = line(); if (l <= y[0]) return 0; const last = y.length - 1; if (l >= y[last]) return last;
    const k = y.findIndex(v => v > l) - 1, gap = y[k + 1] - y[k], p = k + (l - y[k]) / gap; return CALM.matches ? Math.round(p) : k + settle(p - k, half(section.cards[k]) / gap, half(section.cards[k + 1]) / gap);
  }
  /* Rest on each card for as long as its words are passing, so that a shape can be looked at while its words are read. */
  const half = card => 0.45 * card.offsetHeight;
  const settle = (x, a, b) => { a = Math.max(0.18, Math.min(0.4, a)); b = Math.max(0.18, Math.min(0.4, b)); return Math.max(0, Math.min(1, (x - a) / (1 - a - b))); };
  const sections = [...document.querySelectorAll('[data-scene]')].map(el => ({ el, name: el.dataset.scene, cards: [...el.querySelectorAll('.card')] }));
  /* The clear part of the stage: beside the words, below the buttons and above the panel that belongs to the screen. */
  function room() {
    const wide = WIDE.matches, box = $('stage').getBoundingClientRect(), panel = $(`p-${scene}`)?.getBoundingClientRect(), top = $('tools').getBoundingClientRect().bottom;
    const from = Math.max(0, top - box.top) / box.height, to = panel?.height ? (panel.top - box.top) / box.height : 1, mid = (from + to) / 2 - 0.5;
    stage.room = { x: wide ? 0.19 : 0, y: mid, w: wide ? 0.54 : 0.9, h: (to - from) * 0.86 };
  }
  function read() {
    const l = line(), here = sections.find(({ el }) => { const r = el.getBoundingClientRect(); return r.top <= l && r.bottom > l; });
    const name = here ? here.name : ''; const fresh = name !== scene;
    if (fresh) { scene = name; root.dataset.scene = name; for (const p of document.querySelectorAll('.panel')) p.classList.toggle('on', p.id === `p-${name}`); stage.reset(); visible(name); room(); if (name === 'explore') explore(); if (name === 'start') { showRoute(0); stage.look(40, 24, [0, 0, 0], 1.9, 1.25); } }
    if (!here) return; if (held && !fresh) return; held = false;
    if (name === 'turns') { const p = progress(here), k = Math.min(2, Math.max(0, Math.round(p) - 1)); const focus = p > 0.5 && p < 3.75; showCount(k, focus ? Math.max(0, Math.min(1, 2 * (p - k - 0.5))) : 0, focus); }
    if (name === 'hold') showHold(progress(here) / (here.cards.length - 1));
    if (name === 'object') showObject(progress(here));
    if (name === 'costs') showCost(Math.max(0, Math.round(progress(here)) - 1) || (progress(here) < 0.5 ? 1 : 0));
    if (name === 'knots') showKnot(Math.round(progress(here)) ? (progress(here) > 1.5 ? 2 : 1) : 1);
    if (name === 'nudge') { const p = progress(here), k = Math.round(p); showNudge(k, 0.5 + 0.8 * Math.max(0, 0.5 - Math.abs(p - k))); }
    if (name === 'tests') { const p = progress(here), k = Math.min(1, Math.floor(p)); showTests(mix(TESTED[k], TESTED[k + 1], p - k)); }
    if (name === 'buckle') showBuckle(progress(here) / (here.cards.length - 1));
    if (name === 'strands') { stage.look(18, 16, [0, 0, 0], 2.05, 1.0); stage.dirty = true; }
    if (name === 'losing') showRoute(progress(here) / (here.cards.length - 1));
    document.body.style.setProperty('--read', scrollY / Math.max(1, document.body.scrollHeight - innerHeight));
  }
  addEventListener('scroll', () => { held = false; read(); }, { passive: true });
  const again = () => { stage.resize(); room(); read(); };
  addEventListener('resize', again); WIDE.addEventListener('change', again);
  new ResizeObserver(again).observe($('stage'));
  const calm = () => stage.still = CALM.matches; CALM.addEventListener('change', calm); calm();

  /* ---- the reader's own controls ---- */
  for (const [id, show] of [['s-hold', showHold], ['s-tests', showTests], ['s-buckle', showBuckle], ['s-nudge', t => showNudge(kind.k, t)]]) $(id).addEventListener('input', e => { held = true; show(e.target.value / 1000); });
  for (const [name, show] of [['cost', showCost], ['knot', showKnot], ['nudge', k => showNudge(k, 0.9)]]) for (const b of document.querySelectorAll(`[data-${name}]`)) b.addEventListener('click', () => { held = true; show(+b.dataset[name]); });
  $('round').addEventListener('input', e => { held = true; showCount(count.k, e.target.value / 1000, true); });
  $('where').addEventListener('input', e => { held = true; showRoute(e.target.value / 1000); });
  for (const b of document.querySelectorAll('[data-ring]')) b.addEventListener('click', () => { held = true; showCount(+b.dataset.ring, count.u || 0.35, true); });
  for (const b of document.querySelectorAll('[data-model]')) b.addEventListener('click', () => { chosen = b.dataset.model; stage.reset(); explore(); });
  for (const b of document.querySelectorAll('[data-turn]')) b.addEventListener('click', () => b.dataset.turn === '0' ? stage.reset() : stage.by(+b.dataset.turn, 0));
  $('dress').addEventListener('click', () => { dressed = { band: 'both', both: 'arrows', arrows: 'band' }[dressed]; [...rings, route, eight, bent, pushed, fall].forEach(r => r.show(dressed)); $('dress').textContent = { band: 'Show the arrows', both: 'Hide the band', arrows: 'Show the band' }[dressed]; stage.dirty = true; });

  /* ---- the clock: it draws only when something has changed ---- */
  let then = performance.now(), spin = 40;
  function tick(now) {
    const seconds = Math.min(0.1, (now - then) / 1000); then = now;
    if (scene === 'start' && !CALM.matches && !document.hidden) { spin += seconds * 5; stage.look(spin, 24, [0, 0, 0], 1.9, 1.25); }
    if (scene) stage.frame(seconds); requestAnimationFrame(tick);
  }
  read(); requestAnimationFrame(tick);
  const menu = document.querySelector('.menu'); menu.addEventListener('click', e => { if (e.target.closest('a')) menu.open = false; }); menu.addEventListener('keydown', e => { if (e.key === 'Escape') { menu.open = false; menu.firstElementChild.focus(); } });
  if (location.hash) document.querySelector(location.hash)?.scrollIntoView();
  root.dataset.ready = 'yes';
}
