import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {pathToFileURL} from 'node:url';
import {Presentation, PresentationFile} from '@oai/artifact-tool';
import sharp from 'sharp';

const ROOT='C:/Users/CYZ20/Documents/单细胞测序/reports/导师汇报_20261021_v1';
const WORK=path.join(ROOT,'制作_20261021'), OUT=path.join(ROOT,'成品_20261021');
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1017.22135/skills/presentations';
const PY='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe';
const FONT='Microsoft YaHei';
const read=n=>fs.readFile(path.join(ROOT,n),'utf8');
const sourceFiles=['README_交接与制作阻断.md','逐页详细讲稿.md','详细附录与方法细节.md','导师追问备答手册.md','答辩速查卡.md','图表导航清单.md','证据清单.json','证据定位索引.md'];
const inputs=[]; for(const f of sourceFiles){const b=await fs.readFile(path.join(ROOT,f));inputs.push({file:f,bytes:b.length,sha256:crypto.createHash('sha256').update(b).digest('hex')});}
await fs.writeFile(path.join(WORK,'input_snapshot.json'),JSON.stringify(inputs,null,2));
const [mainMd,appMd,qaMd,navMd]=await Promise.all(['逐页详细讲稿.md','详细附录与方法细节.md','导师追问备答手册.md','图表导航清单.md'].map(read));
const sources=JSON.parse(await read('证据清单.json'));
function sections(md,prefix){return [...md.matchAll(new RegExp('^## ('+prefix+'\\d{2})｜([^\\n]+)\\n([\\s\\S]*?)(?=^## '+prefix+'\\d{2}｜|$(?![\\s\\S]))','gm'))].map(m=>({id:m[1],title:m[2].trim(),body:m[3].trim()}));}
const mains=sections(mainMd,'P'), apps=sections(appMd,'A'), questions=sections(qaMd,'Q');
if(mains.length!==18||apps.length!==12||questions.length!==42)throw Error(`Content counts ${mains.length}/${apps.length}/${questions.length}`);
const figs={};for(const m of navMd.matchAll(/^## (F\d+)｜([^\n]+)\n([\s\S]*?)(?=^## |$(?![\s\S]))/gm)){const p=m[3].match(/\]\(<([^>]+)>\)/);if(p)figs[m[1]]={title:m[2],path:p[1],notes:m[3]};}
function plain(s){return s.replace(/\*\*/g,'').replace(/`/g,'').replace(/^#{1,4} /gm,'').trim();}
function tables(s){return [...s.matchAll(/(?:^\|.*\|\r?\n?)+/gm)].map(m=>m[0].trim().split(/\r?\n/).filter(l=>!/^\|[\s:|\-]+\|$/.test(l)).map(l=>l.slice(1,-1).split('|').map(x=>plain(x.trim()))));}
function field(s,k){const m=s.match(new RegExp('\\*\\*'+k+'：\\*\\*\\s*([^\\n]+)'));return m?plain(m[1]):'';}
const pres=Presentation.create({slideSize:{width:1600,height:900}});
const slides=[], tableSlides=[], figureHashes=[];
function text(slide,s,x,y,w,h,size=28,color='#173043',bold=false){const a=slide.shapes.add({geometry:'textbox',name:s.slice(0,32),position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});a.text=s;a.text.style={typeface:FONT,fontSize:size,color,bold,wrap:'square',autoFit:'none',verticalAlignment:'top',insets:0};return a;}
function base(id,title,source){const s=pres.slides.add();s.background.fill='#FFFFFF';text(s,title,64,46,1472,106,title.length>32?40:44,'#122F43',true);text(s,`${id}   ${source||'2026-10-21  单细胞项目汇报'}`,64,850,1370,26,18,'#657480');text(s,String(pres.slides.items.length),1480,850,50,26,18,'#657480');slides.push({number:pres.slides.items.length,id,title});return s;}
function note(s,sec,extras=''){const related=questions.filter(q=>q.body.includes(sec.id));const ids=[...new Set((sec.body+extras).match(/S\d{2}[A-Z]?/g)||[])];const refs=ids.map(id=>{const q=sources.find(r=>r.source_id===id);return q?`${id}: ${q.absolute_path}\n定位: ${q.locator_or_use||''}`:id;}).join('\n');s.speakerNotes.text=plain(`${sec.id} ${sec.title}\n\n${sec.body}\n\n${extras}\n\n来源定位\n${refs}\n\n相关备答\n${related.map(q=>`${q.id} ${q.title}\n${q.body}`).join('\n\n')}`);}
function lines(s,items,x=76,y=195,w=1440,size=32,gap=120){items.forEach((a,i)=>text(s,a,x,y+i*gap,w,gap-20,size,i===0?'#145D65':'#263D4D',i===0));}
function table(s,values,x=64,y=190,w=1472,h=520,widths=null,size=25){const opts={rows:values.length,columns:values[0].length,left:x,top:y,width:w,height:h,values};if(widths)opts.columnWidths=widths.map(a=>a*w/widths.reduce((v,b)=>v+b,0));const t=s.tables.add(opts);t.borders.assign({fill:'#D8E1E6',width:1});for(let r=0;r<values.length;r++)for(let c=0;c<values[0].length;c++){const a=t.getCell(r,c);a.fill=r===0?'#173D50':r%2?'#F1F5F6':'#FFFFFF';a.text.style={typeface:FONT,fontSize:size,color:r===0?'#FFFFFF':'#203849',bold:r===0,wrap:'square',autoFit:'none',insets:12,verticalAlignment:'middle'};}tableSlides.push(pres.slides.items.indexOf(s)+1);return t;}
async function fig(s,id,x=64,y=160,w=1472,h=570){if(id==='F06')throw Error('F06 prohibited in current TCR presentation');const f=figs[id],b=await fs.readFile(f.path);const dim=await sharp(b).metadata();const scale=Math.min(w/dim.width,h/dim.height);const fw=dim.width*scale,fh=dim.height*scale;s.images.add({blob:b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),contentType:'image/png',alt:`${id} ${f.title} 原图不变`,fit:'contain',position:{left:x+(w-fw)/2,top:y+(h-fh)/2,width:fw,height:fh}});figureHashes.push({slide:pres.slides.items.indexOf(s)+1,id,path:f.path,sha256:crypto.createHash('sha256').update(b).digest('hex')});return `${id}: ${f.path}\n${f.notes}`;}
for(const sec of mains){let s;let extra='';if(sec.id==='P01'){s=base(sec.id,'血管病变CD8 T细胞的转录状态研究');text(s,'从Tpex相关问题，到可重复的转录证据',76,222,1450,100,51,'#145D65',true);lines(s,['研究问题：病变血管CD8是否具有前体耗竭样状态？','现有支持：记忆相关RNA模式与部分可重复表达差异','待验证：Tpex身份、实际功能与临床作用'],76,398,1420,31,106);}else{s=base(sec.id,sec.title);}
switch(sec.id){
case 'P02': table(s,[['研究层','已有产物','集合关系'],['五来源图谱','49,783 T；16,323 CD8；当前SNN15','原127 / supporting473 / 参考18分别保留'],['独立颈动脉','2,698 core；A90 / B222；患者内比较','不与冠脉127构成筛选漏斗'],['复现与解释','外部迁移、完整背景、深度及ADT检查','不同背景分别报告'],['临床与TCR','供者级比较；单供者RNA+TCR','TCR 15/12仅为该单样本候选']],64,190,1472,505,[1.1,2,2.2],27);text(s,'分析依赖不等于生物学分化路径；Mouse及暂停支线见附录A12',76,750,1430,60,27,'#765625');break;
case 'P03':table(s,tables(sec.body)[0],64,190,1472,570,[1.05,1.9,2.3,.8],25);break;
case 'P04':table(s,[['阶段','产物','保留的解释范围'],['来源级QC','作者对象 / 公开矩阵接入','未统一从FASTQ重跑'],['四来源全组织','262,773细胞','GSE184073不入组织组成'],['五来源T / CD8','49,783 / 16,323','多marker与冲突证据入口'],['当前CD8工作分区','真实SNN15；k20 / res0.6','旧NN11保留历史，不混用群号'],['方法核验','counts继承、DF合成接口检查','不等于污染清零或批次影响消失']],64,190,1472,555,[1.2,2,2.7],26);text(s,'来源QC阈值、真实DF资料缺口与Harmony版本范围：见A02',76,775,1420,40,25,'#765625');break;
case 'P05':extra+=await fig(s,'F01',64,156,1060,650);lines(s,['49,783个T细胞','KEEP 16,323 CD8','多marker、骨架群和冲突证据','1,711个CD8A/B双dropout仍因骨架支持保留'],1160,195,370,27,130);break;
case 'P06':extra+=await fig(s,'F03',64,160,1472,575);text(s,'16,323个细胞；真实SNN15。GSE314596贡献81.66%，来源集中仍限制泛化',76,768,1440,62,28,'#145D65',true);break;
case 'P07':extra+=await fig(s,'F12',64,176,1472,505);text(s,'独立GSE253903：core 2,698；A90 / B222；混合C6的20细胞保持HOLD',76,706,1450,48,28,'#145D65',true);text(s,'图中GSM数量不是患者效应；A/B是相对RNA模式，不是已确证Tpex',76,775,1450,43,27,'#765625');break;
case 'P08':text(s,'候选分数 = mean-z(TCF7, LEF1, CCR7, IL7R) − mean-z(GZMB, FGFBP2)',70,174,1460,85,32,'#145D65',true);table(s,[['层','记忆与候选分数','检出及终末条件'],['A：较严格','两项均≥Q75','核心≥3/4；TCF7或LEF1检出；终末读出较低'],['B：较宽','排除A后，两项均≥Q50','核心≥2/4；TCF7或LEF1检出；终末读出较低'],['C / U','效应样层 / 其余未决层','同背景非A/B参照，不是实验认证阴性']],64,295,1472,365,[1,1.4,2.8],29);text(s,'来源内分位数是项目操作性规则；定义基因只提供内部一致性',76,730,1440,70,30,'#765625');break;
case 'P09':extra+=await fig(s,'F15',64,155,1030,665);lines(s,['发现：7患者，143 / 467','外部：8患者，17/19可评价且同向','效应均减弱；4项获固定853家族支持','部分转录复现，不是身份复制'],1135,190,400,27,142);break;
case 'P10':extra+=await fig(s,'F04',64,166,1472,500);text(s,'16患者 A671 / B215；530非定义基因中75项BH支持',76,685,1440,44,29,'#145D65',true);text(s,'MYC q：原0.009034；加UMI 0.724160；外部A/B 0.927016',76,750,1440,60,29,'#765625');break;
case 'P11':table(s,[['读出 / 版本','测量或输入','解释'],['IFNγ响应RNA集合','Hallmark定义200成员','不是IFNG分泌或受体蛋白'],['旧受限背景','853个非定义基因排序','不能代替完整背景'],['完整背景','各分支实际可检验非定义基因','各自程序范围和校正家族'],['最新单D敏感性','固定6个IFN集合，含覆盖不足NA','队列内六项BH；不是全局FDR']],64,190,1472,530,[1.3,1.7,2.2],28);text(s,'α/γ共享成员及细胞毒重叠需区分；集合名称不证明刺激特异性',76,762,1430,58,29,'#765625');break;
case 'P12':extra+=await fig(s,'F05',64,154,1472,590);text(s,'γ200：四队列NES均负；单D后仅GSE253903保留队列内六项BH支持',76,759,1450,58,28,'#145D65',true);break;
case 'P13':extra+=await fig(s,'F08',64,171,1472,495);text(s,'实测ADT定义TR_Tcm背景：8对，AB98 / 非AB345；图内终点仍是RNA',76,689,1450,47,28,'#145D65',true);text(s,'IFN RNA q=0.03649；单D q=0.03092。五表面蛋白不支持一致MHC下降',76,758,1450,63,28,'#765625');break;
case 'P14':extra+=await fig(s,'F16',64,159,1472,560);text(s,'疾病21人主范围；每行独立模型。24个预定回归均无P或BH q<0.05',76,735,1450,45,28,'#145D65',true);text(s,'原图“Tpex”为历史相对程序名，非确证细胞数；P>0.05不证明无关联',76,790,1450,42,25,'#765625');break;
case 'P15':extra+=await fig(s,'F07',64,170,1472,505);text(s,'AZ-AT3：1供者；strict 343 / 配对264；broad 421 / 配对324',76,704,1450,47,30,'#145D65',true);text(s,'strict = 原池326 + 同审查池外17；健康血液SingleR参考不认证Tpex',76,773,1450,47,27,'#765625');break;
case 'P16':table(s,tables(sec.body)[0],64,205,1472,310,[1,1.3,2,1.3,2.3],27);text(s,'候选15 RNA / 12可靠配对，未达到冻结30 / 20支持度；未开展候选组推断',76,568,1440,80,31,'#145D65',true);text(s,'共享10处于条件置换范围内；单供者，不推断抗原或分化方向',76,704,1440,75,31,'#765625');extra+='\n新版数字来自S27 strict_all/broad_all。F06未使用。';break;
case 'P17':table(s,[['证据层','当前结论'],['已经建立','可追溯图谱；相对RNA候选规则；部分患者内和外部转录差异'],['有限支持','IFN响应方向线索；支持程度依赖背景、深度与校正范围'],['仍未确证','Tpex身份、自我更新/分化功能，以及临床效应'],['不支持升级','蛋白未形成一致确证；单供者TCR不足以补齐身份']],64,204,1472,520,[1,3.4],32);break;
case 'P18':lines(s,['主线：记忆相关CD8转录状态及IFN响应，是否作为论文中心？','补证据：优先独立可比背景，还是蛋白门与直接功能？','A/B：保留为补充分层，还是作为主要比较？','TCR：保留单供者描述，等待更多匹配独立供者'],76,210,1440,34,125);text(s,'以上是备选方向，没有启动新实验或新计算，也不预设一定获得阳性',76,765,1440,55,27,'#765625');break;
}note(s,sec,extra);}

// Appendix retains all twelve sections. Dense tables are split, never flattened to screenshots.
for(const sec of apps){const all=tables(sec.body);let count=0;for(let ti=0;ti<all.length;ti++){const vals=all[ti],max=sec.id==='A03'?7:sec.id==='A08'?4:6;for(let i=1;i<vals.length;i+=max){count++;const sub=[vals[0],...vals.slice(i,i+max)];const suffix=all.length>1||vals.length>max+1?`  (${ti+1}.${Math.floor((i-1)/max)+1})`:'';const s=base(sec.id,sec.title+suffix,`备讲附录 ${sec.id}  ·  2026-10-21`);const ncol=sub[0].length;const widths=ncol===2?[1.15,4]:ncol===3?(sec.id==='A03'?[.4,.6,5]:[1.5,1.5,2.8]):ncol===4?[1.25,1.6,1.6,2.5]:ncol===5?[1.2,1.6,1.4,1.8,1.8]:ncol===6?[1.35,.55,.9,1.3,1.3,1.3]:[1.5,.5,.5,.5,1.2,.7,1.5];table(s,sub,64,182,1472,sub.length<=5?Math.min(475,sub.length*110):565,widths,sec.id==='A03'?25:23);const cue=field(sec.body,'不能声称');text(s,'不得据此声称：'+cue,76,sub.length<=5?701:790,1440,sub.length<=5?115:50,20,'#765625');note(s,sec);}}
 if(sec.id==='A03'||sec.id==='A04'){const id=sec.id==='A03'?'F09':'F13';const s=base(sec.id,sec.id==='A03'?'当前SNN15的多基因程序描述':'A/B定义marker的内部一致性',`备讲附录 ${sec.id}  ·  原图`);const extra=await fig(s,id,64,150,1472,645);text(s,sec.id==='A03'?'点面积为检出比例；颜色为平均RNA。群号不是分化顺序':'定义基因符合规则，不构成独立身份验证；原图不改',76,803,1440,34,24,'#765625');note(s,sec,extra);}
}
await fs.writeFile(path.join(WORK,'slide_map.json'),JSON.stringify(slides,null,2));
await fs.writeFile(path.join(WORK,'figure_source_hashes.json'),JSON.stringify(figureHashes,null,2));
const candidate=path.join(WORK,'build','candidate.pptx');
await (await PresentationFile.exportPptx(pres)).save(candidate);
console.log(`DRAFT_EXPORTED ${slides.length} slides ${candidate}`);
// Artifact rendering also validates the authoring surface before native application rendering.
for(let i=0;i<pres.slides.items.length;i++){try{const b=await pres.export({slide:pres.slides.items[i],format:'png',scale:1});await fs.writeFile(path.join(WORK,'render',`artifact_${i+1}.png`),new Uint8Array(await b.arrayBuffer()));console.log('ARTIFACT_RENDER_OK',i+1);}catch(e){console.log('ARTIFACT_RENDER_LIMITATION',i+1,String(e).slice(0,500));break;}}
const {finalizePresentation}=await import(pathToFileURL(path.join(SKILL,'container_tools/artifact_tool_utils.mjs')).href);
const finalPath=path.join(OUT,'单细胞科研全流程汇报_20261021_放映版.pptx');
const receipt=await finalizePresentation({explicitTotalSlideCount:slides.length,workspaceDir:ROOT,candidatePath:candidate,finalPath,pythonExecutable:PY,integrityValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_package_integrity.py'),layoutValidatorPath:path.join(SKILL,'container_tools/inspect_presentation_layout_geometry.py'),layoutArgs:['--expected-slide-size-emu','15240000,8572500','--validate-bullet-geometry','--validate-heading-fit',...[...new Set(tableSlides)].flatMap(n=>['--require-native-table-slide',String(n)])],requiredNativeTableOwnerSlides:[...new Set(tableSlides)],fontPolicy:{basis:'design',families:[FONT]},verifyArtifactToolImport:true,receiptPath:path.join(WORK,'finalizer_receipt_final.json')});
console.log('FINALIZED',JSON.stringify(receipt));

// Offline companion: complete source manuscript, all 42 answers and stable source links.
const escape=s=>s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
let guide=`<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>单细胞科研汇报 讲稿与备答</title><style>body{font:17px/1.8 'Microsoft YaHei',sans-serif;color:#173043;max-width:1050px;margin:40px auto;padding:0 30px}h1,h2{line-height:1.4}h2{margin-top:50px}pre{white-space:pre-wrap;font:inherit}a{color:#145d65}nav{position:sticky;top:0;background:white;padding:10px;border-bottom:1px solid #ccc}@media print{nav{display:none}h2{break-before:page}pre{font-size:11pt}}</style><h1>单细胞科研全流程汇报</h1><p>2026-10-21。主讲18页，附录12节。此手册保留完整逐页讲稿、方法细节、42个问答及来源。PPT演讲者备注另含逐页全文。</p><nav><a href="#quick">速查</a>　<a href="#main">逐页讲稿</a>　<a href="#appendix">方法附录</a>　<a href="#qa">42问备答</a>　<a href="#sources">证据定位</a></nav>`;
for(const [id,name]of[['quick','答辩速查卡.md'],['main','逐页详细讲稿.md'],['appendix','详细附录与方法细节.md'],['qa','导师追问备答手册.md'],['sources','证据定位索引.md']]){let md=await read(name);guide+=`<h2 id="${id}">${escape(name.replace('.md',''))}</h2><pre>${escape(md)}</pre>`;}guide+='</html>';await fs.writeFile(path.join(OUT,'讲稿_方法与42问备答.html'),guide);
await fs.writeFile(path.join(OUT,'页码与内容索引.txt'),slides.map(s=>`${String(s.number).padStart(2,'0')}\t${s.id}\t${s.title}`).join('\n'));
console.log('COMPANIONS_OK');

