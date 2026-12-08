// Render standalone, source-backed SVG scientific figures; no analysis or remote fetch.
const fs = require('fs');
const sharp = require('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/sharp');
const plan = JSON.parse(fs.readFileSync('results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/figure_plan.json', 'utf8'));
(async () => {
  for (const row of plan) {
    await sharp(row.svg, {density: 200}).png().toFile(row.svg.replace(/\.svg$/, '.png'));
  }
})().catch(error => { console.error(error); process.exit(1); });
