import fs from 'node:fs/promises';
import crypto from 'node:crypto';
import {pathToFileURL} from 'node:url';
const ROOT='C:/Users/CYZ20/Documents/单细胞测序';
const DIR=ROOT+'/reports/导师汇报_20261022_v2b',W=DIR+'/制作',O=DIR+'/成品';
const OLD=ROOT+'/reports/导师汇报_20261021_v2a';
const SOURCE=OLD+'/成品/人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx';
const MOD='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
process.env.RUNTIME_NODE_MODULES=MOD;process.env.CODEX_PRIMARY_RUNTIME_NODE_MODULES=MOD;
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1017.22135/skills/presentations';
const PY='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe';
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
await fs.mkdir(W,{recursive:true});await fs.mkdir(O,{recursive:true});
if(process.argv.includes('--finalize')){
 const{finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
 await finalizePresentation({explicitTotalSlideCount:48,workspaceDir:DIR,candidatePath:W+'/candidate_show.pptx',finalPath:O+'/01_人源动脉CD8_导师汇报_v2b_KEGG已补齐.pptx',pythonExecutable:PY,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','15240000,8572500','--validate-bullet-geometry','--validate-heading-fit','--require-native-table-slide','47'],requiredNativeTableOwnerSlides:[47],fontPolicy:{basis:'reference',families:['Microsoft YaHei'],referencePath:SOURCE,referenceSha256:sha(await fs.readFile(SOURCE))},verifyArtifactToolImport:true,receiptPath:W+'/finalizer_receipt.json'});
 console.log('FINALIZED');process.exit(0);
}
const{PresentationFile,FileBlob}=await import(pathToFileURL(MOD+'/@oai/artifact-tool/dist/artifact_tool.mjs').href);
const sources=[SOURCE,ROOT+'/STATUS.md',ROOT+'/PROJECT_CURRENT.md',ROOT+'/reports/HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md',ROOT+'/results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022/01_KEGG_context.png'];
const pre=[];for(const p of sources){const b=await fs.readFile(p);pre.push({path:p,bytes:b.length,sha256:sha(b),role:p.endsWith('PROJECT_CURRENT.md')?'administrative_before':'preserve'});}
await fs.writeFile(W+'/sources_pre.json',JSON.stringify(pre,null,2));
await fs.copyFile(ROOT+'/PROJECT_CURRENT.md',W+'/PROJECT_CURRENT_before.md');
const p=await PresentationFile.importPptx(await FileBlob.load(SOURCE));
const edits=[];
function rep(target,a,b){target.text.replace(a,b);edits.push({from:a,to:b});}
rep(p.resolve('tb/6hg3ylc3').getCell(3,2),'DE、GO完成；KEGG尚未完成','DE、GO及KEGG均已完成');
rep(p.resolve('tb/juho7qhg').getCell(4,1),'全部15群注释、群10参照比较、DE/GO、深度检查','15群注释、群10对照、DE/GO/KEGG与深度检查');
rep(p.resolve('tb/218vyhwf').getCell(4,1),'有DE/GO转录线索，疾病联系尚未明确','有DE/GO/KEGG转录线索，疾病联系尚未明确');
rep(p.resolve('sh/32ponyts'),'GO指向HLA-II与翻译相关转录背景','GO与KEGG补充群10的转录功能背景');
rep(p.resolve('sh/21gnuts7'),'GO是转录功能注释，不是功能实验；条目共享基因。KEGG尚未完成。','KEGG上调24项通过BH校正，下调0项（详见47页）。注释不等同实测功能。');
for(const s of p.slides.items){
 for(const sh of s.shapes.items){if(sh.text?.toString().includes('2026-10-21  阶段汇报'))sh.text.replace('2026-10-21  阶段汇报','2026-10-22  阶段汇报');}
}
const segments=JSON.parse(await fs.readFile(OLD+'/制作/segments_timed.json','utf8'));
const seg=segments.find(s=>s.page===13);const oldSpeech=seg.speech;
seg.topic='差异基因、GO与已补齐的KEGG';
seg.speech='按罗论文后续步骤，我们完成了差异基因、GO和KEGG。群10相对其他CD8有一百五十五个上调、四十九个下调基因。KEGG上调侧二十四项通过校正，主要补充HLA相关免疫、黏附和核糖体转录背景。这些是同一套RNA差异的功能注释，还不能证明实际功能增强，来源和深度影响也保留。';
const qRefs={1:'1、39、40',2:'6、12、13、21',3:'2、3',4:'9、33',6:'11、12',8:'1、4、5、7、8、10、14、16',9:'15、16',10:'17、18、20、23',11:'8、19、20',12:'17、21、22、23',13:'24–32',14:'34',15:'35、36',16:'2、3、34、37、38',17:'4、5、39',18:'40'};
for(const[i,s]of p.slides.items.entries()){
 let n=s.speakerNotes.text;
 n=n.replace(oldSpeech,seg.speech).replace('主题：差异基因和GO补充什么','主题：差异基因、GO与已补齐的KEGG');
 n=n.replaceAll('KEGG因资源不可用未评价，不是阴性。','KEGG于2026-10-22已完成。沿原155上/49下，2,343个KEGG背景，上调203项中24项、下调117项中0项通过方向内BH<0.05。补充HLA、黏附和核糖体转录解释，仍是同RNA注释。');
 n=n.replaceAll('GO是转录功能注释，不是功能实验；条目共享基因。KEGG尚未完成。','GO与KEGG都是转录功能注释，条目共享基因，不能当作独立功能验证。KEGG原图和参数见新增47–48页。');
 if(i===12)n+='\n\n【KEGG补充来源】reports/HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md。主10 vs rest为240 vs 13090，clusterProfiler4.18.4 enrichKEGG，官方hsa快照2026-10-22。GO原图保留，其小字KEGG未评价只记录制图当时状态，现行结果见47–48页。\n【简单回答】原图这一页讲GO，新增KEGG与其解释相符，不能算独立验证。24项不是24种机制，疾病名条目大量复用HLA-II基因。';
 if(qRefs[i+1])n+='\n\n【老师追问导航】同目录《03_老师追问_先短答再讲细节》问题'+qRefs[i+1]+'。先用一句话回答，老师继续问再展开参数。';
 s.speakerNotes.text=n;
}
function text(sl,t,x,y,w,h,size=26,color='#122F43',bold=false){const sh=sl.shapes.add({geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});sh.text=t;sh.text.style={typeface:'Microsoft YaHei',fontSize:size,color,bold};return sh;}
function newSlide(title,n){const s=p.slides.add();s.background.fill='#FFFFFF';text(s,title,64,44,1472,104,44,'#122F43',true);text(s,'2026-10-22  KEGG补充备查',64,848,1300,32,18,'#697A8A');text(s,String(n),1480,848,60,32,18,'#697A8A');return s;}
const s47=newSlide('KEGG结果与实际命中基因',47);
text(s47,'群10 vs 同研究其余CD8：240 vs 13,090；沿用155上调 / 49下调基因',64,154,1472,52,28);
const vals=[['代表性条目','命中基因数','BH校正P','怎样理解'],['造血细胞谱系','12','4.04×10⁻⁸','CD5/CD7、受体与HLA等表达'],['细胞黏附分子相互作用','11','8.90×10⁻⁶','HLA、ICAM2、SELL、TIGIT等'],['核糖体','19','7.72×10⁻⁵','多个RPL/RPS及MRPL10'],['抗原加工与呈递','9','3.31×10⁻⁴','CD74、HLA-C及7个HLA-II']];
const tb=s47.tables.add({rows:5,columns:4,left:64,top:226,width:1472,height:340,columnWidths:[440,190,240,602],values:vals});
tb.cells.block({row:0,column:0,rowCount:5,columnCount:4}).assign({textStyle:{typeface:'Microsoft YaHei',fontSize:26,color:'#122F43'},margins:{left:14,right:12,top:12,bottom:10}});
tb.cells.block({row:0,column:0,rowCount:1,columnCount:4}).assign({fill:'#EAF1F4',textStyle:{typeface:'Microsoft YaHei',fontSize:26,color:'#122F43',bold:true}});
tb.borders.assign({fill:'#CAD6DD',width:1,style:'solid'});
text(s47,'完整结果：上调24 / 203项通过；下调0 / 117项通过（BH < 0.05）',64,606,1472,52,30,'#14636C',true);
text(s47,'背景为2,343个可检验且有KEGG关联的基因。上下调分别校正。',64,671,1472,48,26);
text(s47,'多个条目共享HLA基因。疾病名称不代表患者患该病，也不证明疾病机制。',64,743,1472,66,26,'#765625');
s47.speakerNotes.text='【附录，不占五分钟主讲】\n先答：KEGG补全了RNA差异的功能解释，没有新增细胞或患者。\n全量372人源通路，软件按背景大小与命中返回203上/117下；上24通过、下0通过。4,538测试基因，4,451唯一Entrez，2,343 KEGG背景；DE可映射96上/30下。enrichKEGG ORA，hsa，minGS10/max500，p/q cutoffs1为全结果导出，解释阈值仍BH<.05。上/下分别校正。\n上表4项为解释用精选，完整24项没有删改。Asthma七个命中全为HLA-II，不是临床联系。GeneRatio及富集P不代表实际功能增强。\n来源：reports/HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md；results/tables/HUMAN_CD8_LUO_KEGG_RESUME_20261022/KEGG_all_results.csv、KEGG_hit_genes.csv。官方快照2026-10-22，Last update2026-10-21，clusterProfiler4.18.4。老师追问见备答24–32。';
const s48=newSlide('KEGG原图：上调侧有富集，下调侧未通过校正',48);
s48.images.add({blob:new Uint8Array(await fs.readFile(ROOT+'/results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022/01_KEGG_context.png')),contentType:'image/png',alt:'原KEGG上下调各前10项，无重画或筛选',fit:'contain',position:{left:64,top:155,width:850,height:665}});
text(s48,'读图时先看三点',960,186,576,52,32,'#14636C',true);
text(s48,'1. 横轴为−log10(BH校正P)\n上下调刻度不同，按各自刻度读。\n\n2. 点大小为命中基因数\n不是通路实际活性。\n\n3. 病名条目多含相同HLA基因\n不按疾病名字逐项解释机制。',960,270,576,390,28);
text(s48,'下调最低BH P=0.110992\n保留未通过结果，不降低阈值。',960,690,576,108,28,'#765625');
s48.speakerNotes.text='【附录原图】保持已验收PNG原样。上下调各按校正P列前10项，并不涵盖全部24个上调显著条目。核糖体和抗原加工与呈递可查47页及完整表，不能误以为原图未列就不显著。图中疾病名称按数据库原名保留，它们不是临床结果。\n来源：results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022/01_KEGG_context.png及同任务执行报告。老师追问见备答24–32。';
await fs.writeFile(W+'/segments_timed.json',JSON.stringify(segments,null,2));
await fs.writeFile(W+'/edit_log.json',JSON.stringify({science_calculation:false,original_slides:46,new_slides:48,edits,notes_updated:true,source_pre:pre},null,2));
const route=segments.map(s=>s.page).join(' → ');
let guide='# 五分钟口头汇报：KEGG已补齐版\n\n原页码顺序：'+route+'。保留18页主讲，另30页附录；新增47–48页仅在老师问KEGG时打开。时间是排练建议，不自动翻页。\n\n';
for(const s of segments)guide+=`## ${s.start}–${s.end}　翻到第${s.page}页\n\n${s.speech}\n\n下一页：${s.next??'结束，请老师指导'}。\n\n`;
guide+='## 不用念出的使用提醒\n\nPPT按F5默认进入12站“五分钟汇报”。如果阅读软件忽略自定义放映，请按上述原页码跳页。主讲PDF是1–18页普通顺序，和短讲顺序不同。每页备注保留详细讲解。四十问备答用于被追问时查阅，不要全部背诵。\n';
await fs.writeFile(O+'/02_五分钟口头汇报_翻页版.md',guide);
let full='# 逐页讲稿与备注 v2b\n\nKEGG已于2026-10-22补齐。旧图中“未评价”保留为当时制图说明，现行结果见第47–48页。\n\n';
for(const[i,s]of p.slides.items.entries())full+=`## 第${i+1}页\n\n${s.speakerNotes.text}\n\n`;
await fs.writeFile(O+'/05_逐页详细讲稿与备注.md',full);
await fs.copyFile(ROOT+'/reports/导师汇报_20261021_v1/导师追问备答手册.md',O+'/06_原42问历史备查.md');
await fs.copyFile(ROOT+'/reports/导师汇报_20261021_v1/详细附录与方法细节.md',O+'/07_原方法附录历史备查.md');
await(await PresentationFile.exportPptx(p)).save(W+'/candidate_notes.pptx');
console.log(JSON.stringify({status:'AUTHORED',slides:48,route,notes:48}));
