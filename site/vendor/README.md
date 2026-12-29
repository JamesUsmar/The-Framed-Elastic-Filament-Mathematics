# three.js, stored with the site

`three.bundle.js` is the part of three.js 0.188.0 that the site uses (MIT licence, `LICENSE-three.txt`), so that a page loads nothing from another site. It was made from the npm package with esbuild:

```
npm install three@0.188.0 esbuild
npx esbuild entry.js --bundle --minify --format=esm --legal-comments=eof --outfile=three.bundle.js
```
