// Opens a built page at many sizes, with a scrollbar that takes its own room as on a PC, and prints, as JSON, what does not fit:
//   "cut"      the equations that are wider than their place
//   "covered"  the sizes at which a button lies over the opening words
//   "behind"   the screens on which a panel or a button lies over the words of the cards, as they scroll past it
//   "spilt"    the screens on which words of the panel leave it, or lie over each other
// tests/test_website.py runs it as
//     node tests/page_fits.js FOLDER
// It needs Node with Playwright and its Chromium. It serves the folder to that browser only, and writes nothing.
const { chromium } = require('playwright'), http = require('http'), fs = require('fs'), path = require('path');
const KINDS = { '.js': 'text/javascript', '.html': 'text/html', '.css': 'text/css', '.json': 'application/json', '.jpg': 'image/jpeg', '.png': 'image/png', '.woff2': 'font/woff2' };
const WIDTHS = [320, 360, 375, 390, 412, 768, 899, 900, 960, 1024, 1100, 1180, 1366];          // phones, tablets both ways up, and computers
const LOW = [[900, 560], [900, 700], [1024, 600], [1024, 768], [1112, 640], [1366, 640]];        // windows where the title comes near the buttons
const BESIDE = [900, 940, 979, 980, 1024, 1060, 1099, 1100, 1180, 1366];                         // windows that set the cards beside the loop

/** Gives the page a function that lists the boxes in which an element's visible words are drawn, line by line; a formula counts as one. */
const helper = () => {
  window.words = element => {
    const walk = document.createTreeWalker(element, NodeFilter.SHOW_TEXT), boxes = new Map(); let node;
    while (node = walk.nextNode()) {
      const parent = node.parentElement; if (!node.textContent.trim() || !parent.checkVisibility()) continue;
      const formula = parent.closest('math'), range = document.createRange(); range.selectNodeContents(node);
      boxes.set(formula ?? node, [...(formula ?? range).getClientRects()].filter(b => b.width > 1));
    }
    return [...boxes.values()].flat();
  };
};

/** The page's equations that are wider than their place, each as its section and by how many pixels. */
const cut = () => [...document.querySelectorAll('.eq')].filter(e => e.checkVisibility() && e.scrollWidth > e.clientWidth).map(e => `${e.closest('section').id} +${e.scrollWidth - e.clientWidth}`);

/** By how many pixels a button of the view lies over a line of the opening words, at worst. */
const covered = () => {
  scrollTo(0, 0); let worst = 0; const buttons = [...document.querySelectorAll('#tools button')].filter(b => b.checkVisibility()).map(b => b.getBoundingClientRect());
  if (!buttons.length) throw new Error('the page shows no buttons, so this check would see nothing');
  for (const r of words(document.querySelector('#top'))) for (const b of buttons) if (Math.min(r.right, b.right) > Math.max(r.left, b.left)) worst = Math.max(worst, Math.round(Math.min(r.bottom, b.bottom) - Math.max(r.top, b.top)));
  return worst;
};

/** Every screen that has a panel, each shown in turn: where the words of its cards end under the panel or a button, and where the panel's own words do not fit. */
const meet = () => {
  const behind = [], spilt = [], root = document.documentElement, was = root.dataset.scene, panels = [...document.querySelectorAll('.panel')];
  for (const panel of panels) {
    const id = panel.id.slice(2); root.dataset.scene = id; for (const p of panels) p.classList.toggle('on', p === panel);
    const box = panel.getBoundingClientRect(), cards = [...document.querySelectorAll(`#${id} .card`)].flatMap(words), own = words(panel);
    if (!box.width || !cards.length || !own.length) throw new Error(`the screen ${id} shows no panel or no words, so this check would see nothing`);
    const from = Math.min(box.left, ...[...document.querySelectorAll('#tools button')].filter(b => b.checkVisibility()).map(b => b.getBoundingClientRect().left)), by = Math.round(Math.max(...cards.map(b => b.right)) - from);
    if (by > 0) behind.push(`${id} +${by}`);
    const over = (a, b) => Math.min(a.right, b.right) - Math.max(a.left, b.left) > 1 && Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top) > 4;
    if (own.some((a, i) => a.left < box.left + 18 || a.right > box.right - 18 || own.slice(i + 1).some(b => over(a, b)))) spilt.push(id);
  }
  root.dataset.scene = was; for (const p of panels) p.classList.toggle('on', p.id === `p-${was}`);
  return { behind, spilt };
};

(async () => {
  const folder = path.resolve(process.argv[2]), found = { equations: 0, cut: {}, covered: {}, behind: {}, spilt: {} };
  const server = http.createServer((q, r) => { const file = path.join(folder, q.url === '/' ? 'index.html' : q.url.split('?')[0]); fs.readFile(file, (none, data) => { r.writeHead(none ? 404 : 200, { 'content-type': KINDS[path.extname(file)] || 'text/plain' }); r.end(data); }); });
  await new Promise(ready => server.listen(0, '127.0.0.1', ready));
  const browser = await chromium.launch({ args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'], ignoreDefaultArgs: ['--hide-scrollbars'] });
  const page = await browser.newPage({ viewport: { width: 1366, height: 768 }, reducedMotion: 'reduce' });
  await page.goto(`http://127.0.0.1:${server.address().port}/`); await page.waitForSelector('[data-ready=yes]', { timeout: 60000 }); await page.evaluate(helper);
  if (await page.evaluate(() => innerWidth === document.documentElement.clientWidth)) throw new Error('the scrollbar takes no room, so this is not the page of a PC');
  await page.evaluate(async () => {          // each screen is passed once, so that its panel holds its numbers
    await document.fonts.ready; for (const one of document.querySelectorAll('main details')) one.open = true;
    for (const p of document.querySelectorAll('.panel')) { const cards = document.querySelectorAll(`#${p.id.slice(2)} .card`); cards[cards.length >> 1].scrollIntoView({ block: 'center' }); await new Promise(next => requestAnimationFrame(() => requestAnimationFrame(next))); }
  });
  for (const voice of ['plain', 'academic']) {
    await page.check(`input[value=${voice}]`, { force: true });
    for (const width of BESIDE) { await page.setViewportSize({ width, height: 800 }); await page.waitForTimeout(80); const seen = await page.evaluate(meet); for (const kind of ['behind', 'spilt']) if (seen[kind].length) found[kind][`${voice} ${width}`] = seen[kind]; }
  }
  found.equations = await page.evaluate(() => [...document.querySelectorAll('.eq')].filter(e => e.checkVisibility()).length);
  for (const width of WIDTHS) { await page.setViewportSize({ width, height: 800 }); await page.waitForTimeout(80); const seen = await page.evaluate(cut); if (seen.length) found.cut[width] = seen; }
  for (const [width, height] of LOW) { await page.setViewportSize({ width, height }); await page.waitForTimeout(80); const by = await page.evaluate(covered); if (by > 0) found.covered[`${width}x${height}`] = by; }
  await browser.close(); server.close(); console.log(JSON.stringify(found));
})().catch(wrong => { console.error(wrong.message); process.exit(1); });
