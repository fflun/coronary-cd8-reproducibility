import fs from 'node:fs/promises';import crypto from 'node:crypto';import {FileBlob,PresentationFile} from '@oai/artifact-tool';
const root='C:/Users/CYZ20/Documents/单细胞测序/reports/CD127前置与空间参考映射_20261207_v1';
const p=await PresentationFile.importPptx(await FileBlob.load(root+'/output/冠脉C2_CD127主结果与空间映射_20261207.pptx'));
await fs.mkdir(root+'/build/final_previews',{recursive:true});const rows=[];
for(let i=0;i<p.slides.items.length;i++){
 const n=String(i+1).padStart(2,'0'),b=await p.export({slide:p.slides.items[i],format:'png',scale:1.25}),v=Buffer.from(await b.arrayBuffer());
 await fs.writeFile(root+`/build/final_previews/slide_${n}.png`,v);const old=await fs.readFile(root+`/build/previews/slide_${n}.png`);const hash=x=>crypto.createHash('sha256').update(x).digest('hex');rows.push({slide:i+1,identical_to_reviewed_candidate:hash(v)===hash(old)});
}
await fs.writeFile(root+'/build/final_render_check.json',JSON.stringify(rows,null,2));
console.log(JSON.stringify({slides:rows.length,changed:rows.filter(x=>!x.identical_to_reviewed_candidate).map(x=>x.slide)}));
