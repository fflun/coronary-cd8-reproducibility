const fs=require('fs'),path=require('path');
const sharp=require('C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/sharp');
const root=path.resolve(__dirname,'../..');
const receipt=JSON.parse(fs.readFileSync(path.join(root,'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/figure_sources_v1a.json'),'utf8'));
(async()=>{for(const svg of receipt.svg){const png=svg.replace(/\.svg$/,'.png');if(fs.existsSync(png)){if(!svg.includes('01_fixed19_effects'))continue; if(!fs.existsSync(path.join(root,'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/figure_QA_before',path.basename(png))))throw Error('No preserved draft');}await sharp(svg,{density:160}).png().toFile(png);console.log(png)}})();
