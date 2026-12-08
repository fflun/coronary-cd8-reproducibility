import fs from 'node:fs/promises';
import {FileBlob,PresentationFile} from 'file:///C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules/@oai/artifact-tool/dist/artifact_tool.mjs';
const root='C:/Users/CYZ20/Documents/单细胞测序';
const p=await PresentationFile.importPptx(await FileBlob.load(root+'/reports/导师汇报_20261021_v2a/成品/人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx'));
console.log((await p.inspect({kind:'slide,textbox,shape,table',search:'KEGG|GO指向|全部15群|DE/GO',maxChars:25000})).ndjson);
console.log((await p.inspect({kind:'slide',maxChars:10000})).ndjson);
for (const i of [1,2,12,16]) {console.log('PAGE',i+1);console.log((await p.export({slide:p.slides.items[i],format:'layout'})));}
