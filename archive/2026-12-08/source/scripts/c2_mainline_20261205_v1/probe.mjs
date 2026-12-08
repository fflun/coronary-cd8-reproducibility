import fs from 'node:fs/promises';
import {FileBlob, Presentation, PresentationFile} from '@oai/artifact-tool';
const root='C:/Users/CYZ20/Documents/单细胞测序';
const build=root+'/reports/C2主线汇报与定义对齐_20261205_v1/build';
const input=root+'/reports/江老师汇报_20261205_9页精简主讲版_含备用页/冠脉早期记忆样CD8_汇报精简版_20261205.pptx';
const syn=Presentation.create({slideSize:{width:1280,height:720}});
const sl=syn.slides.add();
const box=sl.shapes.add({geometry:'textbox',position:{left:50,top:50,width:600,height:100}});
box.text='Synthetic preflight';
await(await PresentationFile.exportPptx(syn)).save(build+'/synthetic_preflight.pptx');
await fs.writeFile(build+'/environment_preflight.json',JSON.stringify({time:new Date().toISOString(),node:process.version,synthetic_pptx_export:'pass',real_data_read:false},null,2));
const p=await PresentationFile.importPptx(await FileBlob.load(input));
const snap=await p.inspect({select:'$.slides[*]',include:['id','index','title','layout','elements.id','elements.kind','elements.text','elements.position','elements.style','notes.text']});
await fs.writeFile(build+'/import_inspect.json',JSON.stringify(snap.records,null,2));
console.log('imported',p.slides.items.length,'slides; masters',p.masters.items.length);
for(const i of [0,3,5,6,7,8]){
  try{const b=await p.export({slide:p.slides.items[i],format:'png',scale:1});await fs.writeFile(build+`/before_${i+1}.png`,new Uint8Array(await b.arrayBuffer()));console.log('rendered',i+1);}catch(e){console.log('render failed',i+1,e.message);break;}
}
