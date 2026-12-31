// Opens a built page at many sizes and prints, as JSON, what does not fit: the equations that are wider than their place
// ("cut"), and the sizes at which a button lies over the opening words ("covered"). tests/test_website.py runs it as
//     node tests/page_fits.js FOLDER
// It needs Node with Playwright and its Chromium. It serves the folder to that browser only, and writes nothing.
const { chromium } = require('playwright'), http = require('http'), fs = require('fs'), path = require('path');
const KINDS = { '.js': 'text/javascript', '.html': 'text/html', '.css': 'text/css', '.json': 'application/json', '.jpg': 'image/jpeg', '.png': 'image/png', '.woff2': 'font/woff2' };
const WIDTHS = [320, 360, 375, 390, 412, 768, 899, 900, 960, 1024, 1100, 1180, 1366];          // phones, tablets both ways up, and computers
const LOW = [[900, 560], [900, 700], [1024, 600], [1024, 768], [1112, 640], [1366, 640]];        // windows where the title comes near the buttons

/** The page's equations that are wider than their place, each as its section and by how many pixels. */
const cut = () => [...document.querySelectorAll('.eq')].filter(e => e.checkVisibility() && e.scrollWidth > e.clientWidth).map(e => `${e.closest('section').id} +${e.scrollWidth - e.clientWidth}`);

/** By how many pixels a button of the view lies over a line of the opening words, at worst. */
const covered = () => {
  scrollTo(0, 0); let worst = 0, node; const walk = document.createTreeWalker(document.querySelector('#top'), NodeFilter.SHOW_TEXT);
  const buttons = [...document.querySelectorAll('#tools button')].filter(b => b.checkVisibility()).map(b => b.getBoundingClientRect());
  if (!buttons.length) throw new Error('the page shows no buttons, so this check would see nothing');
  while (node = walk.nextNode()) {
    if (!node.textContent.trim() || !node.parentElement.checkVisibility()) continue;
    const range = document.createRange(); range.selectNodeContents(node);
    for (const r of range.getClientRects()) for (const b of buttons) if (Math.min(r.right, b.right) > Math.max(r.left, b.left)) worst = Math.max(worst, Math.round(Math.min(r.bottom, b.bottom) - Math.max(r.top, b.top)));
  }
  return worst;
};

(async () => {
  const folder = path.resolve(process.argv[2]), found = { equations: 0, cut: {}, covered: {} };
  const server = http.createServer((q, r) => { const file = path.join(folder, q.url === '/' ? 'index.html' : q.url.split('?')[0]); fs.readFile(file, (none, data) => { r.writeHead(none ? 404 : 200, { 'content-type': KINDS[path.extname(file)] || 'text/plain' }); r.end(data); }); });
  await new Promise(ready => server.listen(0, '127.0.0.1', ready));
  const browser = await chromium.launch({ args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader'] });
  const page = await browser.newPage({ viewport: { width: 1366, height: 768 }, reducedMotion: 'reduce' });
  await page.goto(`http://127.0.0.1:${server.address().port}/`); await page.waitForSelector('[data-ready=yes]', { timeout: 60000 });
  await page.check('input[value=academic]', { force: true });
  await page.evaluate(async () => { await document.fonts.ready; for (const one of document.querySelectorAll('main details')) one.open = true; });
  found.equations = await page.evaluate(() => [...document.querySelectorAll('.eq')].filter(e => e.checkVisibility()).length);
  for (const width of WIDTHS) { await page.setViewportSize({ width, height: 800 }); await page.waitForTimeout(80); const seen = await page.evaluate(cut); if (seen.length) found.cut[width] = seen; }
  for (const [width, height] of LOW) { await page.setViewportSize({ width, height }); await page.waitForTimeout(80); const by = await page.evaluate(covered); if (by > 0) found.covered[`${width}x${height}`] = by; }
  await browser.close(); server.close(); console.log(JSON.stringify(found));
})().catch(wrong => { console.error(wrong.message); process.exit(1); });
