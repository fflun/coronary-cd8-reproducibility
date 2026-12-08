// Standalone scientific figure files only; no fetching, scoring or statistical analysis.
const fs=require('fs');
const sharp=require('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/sharp');
const work='results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/run01';
(async()=>{
  if(process.argv.includes('--preflight')) {
    await sharp(Buffer.from('<svg xmlns="http://www.w3.org/2000/svg" width="120" height="60"><rect width="120" height="60" fill="white"/><text x="10" y="35" font-size="18">Test 123</text></svg>')).png().toFile(work+'/synthetic_render.png');
    fs.writeFileSync(work+'/renderer_preflight.json',JSON.stringify({node:process.version,sharp:sharp.versions,synthetic_only:true,PASS:true},null,2));
  } else {
    const plan=JSON.parse(fs.readFileSync(work+'/figure_plan.json','utf8'));
    for(const row of plan) await sharp(row.svg,{density:160}).png().toFile(row.svg.replace(/\.svg$/,'.png'));
  }
})().catch(e=>{console.error(e);process.exit(1)});
