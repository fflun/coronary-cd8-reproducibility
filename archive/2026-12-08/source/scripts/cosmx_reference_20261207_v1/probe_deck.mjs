import fs from 'node:fs/promises';
import {FileBlob,PresentationFile} from '@oai/artifact-tool';
const root='C:/Users/CYZ20/Documents/单细胞测序',base=root+'/reports/CD127前置与空间参考映射_20261207_v1/build';
const source=root+'/reports/C2主线汇报与定义对齐_20261205_v1/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx';
const p=await PresentationFile.importPptx(await FileBlob.load(source));
const s=await p.inspect({select:'$.slides[*]',include:['id','index','title','elements.id','elements.kind','elements.text','elements.position','notes.text']});
await fs.writeFile(base+'/before_inspect.json',JSON.stringify(s.records,null,2));
await fs.writeFile(base+'/before_layouts.json',JSON.stringify((await p.inspect({select:'$.layouts[*]'})).records,null,2));
for(const i of [0,3,7,8,10]){const b=await p.export({slide:p.slides.items[i],format:'png',scale:1});await fs.writeFile(base+`/before_${i+1}.png`,new Uint8Array(await b.arrayBuffer()));}
console.log(JSON.stringify(s.records.map(x=>({index:x.index,title:x.title})),null,2));
