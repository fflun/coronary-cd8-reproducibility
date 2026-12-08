// Editable Graphviz DOT -> SVG and PNG. No research data or remote calls.
const fs = require('fs');
const path = require('path');
const deps = process.env.CODEX_RENDER_NODE_MODULES;
if (!deps) throw new Error('Set CODEX_RENDER_NODE_MODULES to an installed node_modules directory containing @viz-js/viz and sharp.');
const {instance} = require(path.join(deps, '@viz-js/viz'));
const sharp = require(path.join(deps, 'sharp'));
(async () => {
 const input = process.argv[2];
 if (!input || !input.endsWith('.dot')) throw new Error('Expected explicit .dot source');
 const viz=await instance();
 const svg=viz.renderString(fs.readFileSync(input,'utf8'), {format:'svg',engine:'dot'});
 const base=input.slice(0,-4);
 fs.writeFileSync(base+'.svg',svg);
 await sharp(Buffer.from(svg)).resize({width:2300,withoutEnlargement:false}).png().toFile(base+'.png');
 console.log(JSON.stringify({source:input,graphviz:viz.graphvizVersion,svg:base+'.svg',png:base+'.png'}));
})();
