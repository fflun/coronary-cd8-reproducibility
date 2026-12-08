import fs from 'node:fs/promises';
import crypto from 'node:crypto';
import {FileBlob, PresentationFile} from '@oai/artifact-tool';
const root='C:/Users/CYZ20/Documents/单细胞测序';
const base=root+'/reports/C2主线汇报与定义对齐_20261205_v1';
const final=base+'/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx';
const p=await PresentationFile.importPptx(await FileBlob.load(final));
const out=base+'/build/final_previews';
await fs.mkdir(out,{recursive:true});
const rows=[];
for(let i=0;i<p.slides.items.length;i++){
 const n=String(i+1).padStart(2,'0');
 const b=await p.export({slide:p.slides.items[i],format:'png',scale:1.25});
 const v=Buffer.from(await b.arrayBuffer());
 await fs.writeFile(out+'/slide_'+n+'.png',v);
 const old=await fs.readFile(base+'/build/previews/slide_'+n+'.png');
 const hash=a=>crypto.createHash('sha256').update(a).digest('hex');
 rows.push({slide:i+1,identical_to_reviewed_render:hash(v)===hash(old)});
}
await fs.writeFile(base+'/build/final_render_check.json',JSON.stringify(rows,null,2));
console.log(JSON.stringify({slides:rows.length,changed:rows.filter(r=>!r.identical_to_reviewed_render).map(r=>r.slide)}));
