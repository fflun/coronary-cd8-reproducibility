import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {pathToFileURL} from 'node:url';
import {createRequire} from 'node:module';
const ROOT='C:/Users/CYZ20/Documents/单细胞测序';
const DIR=path.join(ROOT,'reports/导师汇报_20261021_v2'), WORK=path.join(DIR,'制作'), OUT=path.join(DIR,'成品');
const MOD='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
process.env.RUNTIME_NODE_MODULES=MOD;
process.env.CODEX_PRIMARY_RUNTIME_NODE_MODULES=MOD;
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1017.22135/skills/presentations';
const PY='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe';
const {Presentation,PresentationFile,FileBlob}=await import(pathToFileURL(MOD+'/@oai/artifact-tool/dist/artifact_tool.mjs').href);
const req=createRequire(path.join(WORK,'runtime.cjs')); const sharp=req('sharp');
const SOURCE=path.join(ROOT,'reports/导师汇报_20261021_v1/成品_20261021/单细胞科研全流程汇报_20261021_放映版.pptx');
const sourceHash=crypto.createHash('sha256').update(await fs.readFile(SOURCE)).digest('hex');
const data=JSON.parse(await fs.readFile(path.join(WORK,'slides.json'),'utf8'));
if(data.length!==18)throw Error('Expected 18 main slides');
const inputs=new Map();
async function protect(p){const full=path.isAbsolute(p)?p:path.join(ROOT,p);const b=await fs.readFile(full);inputs.set(full,{path:full,bytes:b.length,sha256:crypto.createHash('sha256').update(b).digest('hex')});return b;}
await protect(SOURCE); await protect('STATUS.md');
for(const s of data){for(const p of s.sources)await protect(p);if(s.image)await protect(s.image);}
for(const p of ['详细附录与方法细节.md','导师追问备答手册.md','答辩速查卡.md','证据定位索引.md'])await protect('reports/导师汇报_20261021_v1/'+p);
const pres=await PresentationFile.importPptx(await FileBlob.load(SOURCE));
if(pres.slides.items.length!==45)throw Error('Original deck not 45 slides');
await fs.writeFile(path.join(WORK,'imported_structure.json'),JSON.stringify({masters:pres.masters.items.map(x=>({id:x.id,name:x.name})),slides:pres.slides.items.map(s=>({id:s.id,frame:s.frame,placeholders:s.placeholders.summary()}))},null,2));
console.log('SOURCE_IMPORTED 45 slides');
// Preserve the original 27 appendix slides, tables, image placements and speaker notes.
pres.slides.keep(Array.from({length:27},(_,i)=>i+18));
const originalAppendices=[...pres.slides.items];
for(const [i,s]of originalAppendices.entries()){
 s.hidden=true;
 s.speakerNotes.text='本页为已完成分支的方法备查。历史备选不代表当前执行计划；当前优先级见主讲第18页。群10注释与最新深度结果以新主讲为准。\n\n'+s.speakerNotes.text;
 for(const sh of s.shapes.items){if(String(sh.text).includes('备讲附录'))sh.text=String(sh.text).replace('备讲附录','历史方法备查');}
}
const FONT='Microsoft YaHei', titles=[],main=[],tableOwners=[],figureRecords=[];
function text(s,t,x,y,w,h,size=30,color='#263D4D',bold=false){const a=s.shapes.add({geometry:'textbox',name:t.slice(0,40),position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});a.text=t;a.text.style={typeface:FONT,fontSize:size,color,bold,wrap:'square',autoFit:'none',verticalAlignment:'top',insets:0};return a;}
function base(title,num){const s=pres.slides.add();s.background.fill='#FFFFFF';text(s,title,64,44,1472,104,44,'#122F43',true);text(s,'2026-10-21  阶段汇报；研究方向待讨论',64,850,1370,26,18,'#657480');text(s,String(num),1480,850,50,26,18,'#657480');return s;}
function table(s,d){let h=d.rows.length>=7?550:d.rows.length>=6?510:450;const t=s.tables.add({rows:d.rows.length,columns:d.rows[0].length,left:64,top:172,width:1472,height:h,values:d.rows,columnWidths:d.columns.map(a=>1472*a/d.columns.reduce((x,y)=>x+y,0))});t.borders.assign({fill:'#D8E1E6',width:1});for(let r=0;r<d.rows.length;r++)for(let c=0;c<d.rows[0].length;c++){const a=t.getCell(r,c);a.fill=r===0?'#173D50':r%2?'#F1F5F6':'#FFFFFF';a.text.style={typeface:FONT,fontSize:d.rows.length>=7?26:28,color:r===0?'#FFFFFF':'#203849',bold:r===0,wrap:'square',autoFit:'none',verticalAlignment:'middle',insets:12};}}
async function picture(s,p,num,x=64,y=154,w=1472,h=548){const b=await protect(p),dim=await sharp(b).metadata(),scale=Math.min(w/dim.width,h/dim.height),fw=dim.width*scale,fh=dim.height*scale;s.images.add({blob:b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),contentType:'image/png',alt:path.basename(p)+'；既有原图，不重绘数据',fit:'contain',position:{left:x+(w-fw)/2,top:y+(h-fh)/2,width:fw,height:fh}});figureRecords.push({slide:num,path:p,sha256:crypto.createHash('sha256').update(b).digest('hex')});}
for(const [i,d]of data.entries()){
const s=base(d.title,i+1); main.push(s); titles.push({page:i+1,title:d.title,main:true});
if(d.kind==='cover'){text(s,d.headline,76,235,1450,140,54,'#145D65',true);d.lines.forEach((t,j)=>text(s,t,76,445+j*102,1440,85,32));}
if(d.kind==='table'){table(s,d);tableOwners.push(i+1);}
if(d.kind==='image')await picture(s,d.image,i+1);
if(d.kind==='image_side'){await picture(s,d.image,i+1,64,160,1040,550);d.lines.forEach((t,j)=>text(s,t,1140,210+j*120,380,100,30,j===0?'#145D65':'#263D4D',j===0));}
if(d.kind==='text')d.lines.forEach((t,j)=>text(s,t,76,215+j*145,1440,120,38,j===0?'#145D65':'#263D4D',j===0));
if(d.take)text(s,d.take,76,735,1440,62,28,'#145D65',true);
if(d.caution)text(s,d.caution,76,802,1440,40,23,'#765625');
s.speakerNotes.text=`第${i+1}页 ${d.title}\n\n逐句讲稿\n${d.notes}\n\n图怎么读\n${d.take||d.headline}\n${d.caution||''}\n\n资料来源（只引用已有完成结果）\n${d.sources.map(p=>path.join(ROOT,p)).join('\n')}\n${d.image?'原图：'+(path.isAbsolute(d.image)?d.image:path.join(ROOT,d.image)):''}`;
}
const u=base('罗论文四套UCell：完整原图备查',46);u.hidden=true;
await picture(u,'results/figures/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/02_four_UCell_distributions.png',46,64,150,1472,630);
text(u,'已完成的描述性评分；四基因记忆程序也在naive中较高，不能直接解释为自我更新。',76,800,1440,40,24,'#765625');
u.speakerNotes.text='备讲：原文四套程序4/6/7/23基因，官方UCell2.14.0。图为细胞分布，没有新增P值。完整原图及其参数见reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_controller_acceptance.md。记忆最高不等于stem-like确证。';
const orderSnapshot=await pres.inspect({select:'$.slides[*]',include:['id','index'],fileName:'before-reorder.ndjson'});
await fs.writeFile(WORK+'/order_inspection.json',JSON.stringify(orderSnapshot,null,2));
const ids=orderSnapshot.ndjson.split('\n').filter(Boolean).map(l=>JSON.parse(l)).filter(x=>x.id?.startsWith('sl/')).map(x=>x.id);
if(ids.length!==46)throw Error('Canonical slide inventory '+ids.length);
pres.slides.reorder([...ids.slice(27,45),...ids.slice(0,27),ids[45]]);
for(const [i,s]of originalAppendices.entries())titles.push({page:19+i,original_page:19+i,main:false,title:'历史方法备查 '+(19+i)});
titles.push({page:46,main:false,title:'罗论文四套UCell完整原图'});
for(const [i,s]of pres.slides.items.entries()){if(s.tables.items.length&&!tableOwners.includes(i+1))tableOwners.push(i+1);}
await fs.writeFile(path.join(WORK,'source_hashes_pre.json'),JSON.stringify([...inputs.values()],null,2));
await fs.writeFile(path.join(WORK,'figure_sources.json'),JSON.stringify(figureRecords,null,2));
await fs.writeFile(path.join(WORK,'slide_map.json'),JSON.stringify(titles,null,2));
const candidate=path.join(WORK,'candidate.pptx');await(await PresentationFile.exportPptx(pres)).save(candidate);
console.log('DRAFT_EXPORTED '+pres.slides.items.length);
const {finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const finalPath=path.join(OUT,'人源动脉CD8_导师进展汇报_v2.pptx');
await finalizePresentation({explicitTotalSlideCount:46,workspaceDir:DIR,candidatePath:candidate,finalPath,pythonExecutable:PY,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','15240000,8572500','--validate-bullet-geometry','--validate-heading-fit',...tableOwners.flatMap(n=>['--require-native-table-slide',String(n)])],requiredNativeTableOwnerSlides:tableOwners,fontPolicy:{basis:'reference',families:[FONT],referencePath:SOURCE,referenceSha256:sourceHash},verifyArtifactToolImport:true,receiptPath:WORK+'/finalizer_receipt.json'});
let unchanged=true;for(const r of inputs.values()){const b=await fs.readFile(r.path);r.post_sha256=crypto.createHash('sha256').update(b).digest('hex');r.unchanged=r.post_sha256===r.sha256;unchanged&&=r.unchanged;}
await fs.writeFile(WORK+'/source_integrity_post.json',JSON.stringify({unchanged,inputs:[...inputs.values()]},null,2));if(!unchanged)throw Error('SOURCE_CHANGED');
let guide='# 导师汇报v2：逐页讲稿\n\n先讲18页，约12–15分钟；第19–46页为隐藏备查。论文方向未定，Discussion暂缓。本次只整理已完成结果。\n\n';
for(const[i,d]of data.entries())guide+=`## 第${i+1}页 ${d.title}\n\n${d.notes}\n\n**这一页要让老师记住：** ${d.take||d.headline}\n\n${d.caution||''}\n\n`;
guide+='## 老师可能最先问的六个问题\n\n1. 为什么不直接叫Tpex？\n\n我们已能描述记忆伴效应状态，但耗竭前体身份及自我更新没有直接证据；状态注释仍可开展。\n\n2. 为什么现在看群10，以前127呢？\n\n127是旧互斥规则候选；群10是现行15群内按罗论文全部群对照后确定的研究状态，问题和定义不同，旧名单不改。\n\n3. 最扎实的结果是什么？\n\n群10内记忆与效应/HLA-II共同检出，同供者相对群6的程序区别方向稳定。相对0/3的分离较弱，要一起报告。\n\n4. 疾病联系做到哪？\n\n比例和程序差距已经检查，但没有明确ICM/NICM关联；ICM/NICM也不是健康与斑块进展对照。\n\n5. 五个队列为什么重点只谈一个？\n\n图谱包含五来源，但群10的245个细胞中240个来自GSE314596，主要定量比较就限制在该来源，不能将五来源说成五次验证。\n\n6. 下一步究竟做什么？\n\n先请老师确认主要对象和疾病问题，再只选一项能改变解释的补充；本轮没有批准新计算。\n';
await fs.writeFile(OUT+'/逐页讲稿_先向老师汇报.md',guide);
const escape=t=>t.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
let html=`<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>导师进展汇报v2：讲稿与备答</title><style>body{font:17px/1.8 'Microsoft YaHei',sans-serif;max-width:1100px;margin:40px auto;padding:0 30px;color:#173043}pre{white-space:pre-wrap;font:inherit}h2{margin-top:50px}nav{position:sticky;top:0;background:white;padding:10px}a{color:#145d65}</style><h1>导师进展汇报v2</h1><nav><a href="#main">18页讲稿</a>　<a href="#old">原42问与方法</a></nav><section id="main"><pre>${escape(guide)}</pre></section><section id="old"><h2>历史分支备查，非当前下一步授权</h2><p>以下原42问及方法保留。涉及群10的最新状态、深度比较和后续优先级，以前18页为准。旧P页号指旧版，不是本版主讲页号。A01–A12仍对应本版19–45页。</p>`;
for(const f of ['详细附录与方法细节.md','导师追问备答手册.md','证据定位索引.md'])html+=`<h2>${escape(f.replace('.md',''))}</h2><pre>${escape(await fs.readFile(path.join(ROOT,'reports/导师汇报_20261021_v1',f),'utf8'))}</pre>`;
html+='</section></html>';await fs.writeFile(OUT+'/讲稿与方法备答.html',html);
await fs.writeFile(OUT+'/阅读与放映说明.md','# 导师汇报v2\n\n请先打开同目录PPTX，前18页为最新主讲，约12–15分钟。第19–45页保留原12节方法附录，第46页是四套UCell原图。这28页默认隐藏，不在连续放映中自动出现；需要时在编辑视图定位或取消隐藏。\n\n主讲重点是实际做过什么、证据支持什么、希望老师指导什么，不是已经确定的论文主张。Discussion和论文定稿暂缓。\n\n每页均有演讲者备注。另附逐页讲稿MD和离线HTML，后者包含原42问及方法。旧版PPT完整保留在 ../.. /导师汇报_20261021_v1/成品_20261021 中；科学结果及旧图不改。新页文字、数据表可编辑，科研原图作为完整PNG嵌入，不冒充可编辑原始图数据。\n\n本次没有新评分、统计、DE、通路或服务器操作。\n');
console.log('AUTHORING_COMPLETE '+finalPath);
