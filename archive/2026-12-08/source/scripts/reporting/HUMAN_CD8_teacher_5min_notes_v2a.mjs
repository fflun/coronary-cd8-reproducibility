import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {pathToFileURL} from 'node:url';
const ROOT='C:/Users/CYZ20/Documents/单细胞测序';
const DIR=ROOT+'/reports/导师汇报_20261021_v2a', WORK=DIR+'/制作', OUT=DIR+'/成品';
const OLD=ROOT+'/reports/导师汇报_20261021_v2';
const SOURCE=OLD+'/成品/人源动脉CD8_导师进展汇报_v2.pptx';
const MOD='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
process.env.RUNTIME_NODE_MODULES=MOD;process.env.CODEX_PRIMARY_RUNTIME_NODE_MODULES=MOD;
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1017.22135/skills/presentations';
const PY='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe';
const hash=b=>crypto.createHash('sha256').update(b).digest('hex');
await fs.mkdir(OUT,{recursive:true});
if(process.argv.includes('--finalize')){
 const {finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
 await finalizePresentation({explicitTotalSlideCount:46,workspaceDir:DIR,candidatePath:WORK+'/candidate_show.pptx',finalPath:OUT+'/人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx',pythonExecutable:PY,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','15240000,8572500','--validate-bullet-geometry','--validate-heading-fit'],fontPolicy:{basis:'reference',families:['Microsoft YaHei'],referencePath:SOURCE,referenceSha256:hash(await fs.readFile(SOURCE))},verifyArtifactToolImport:true,receiptPath:WORK+'/finalizer_receipt.json'});
 console.log('FINALIZED');process.exit(0);
}
const {PresentationFile,FileBlob}=await import(pathToFileURL(MOD+'/@oai/artifact-tool/dist/artifact_tool.mjs').href);
const segments=JSON.parse(await fs.readFile(WORK+'/五分钟段落.json','utf8'));
if(segments.reduce((a,b)=>a+b.seconds,0)!==300)throw Error('Timing must sum to 300');
const sourcePaths=[SOURCE,OLD+'/成品/逐页讲稿_先向老师汇报.md',OLD+'/成品/讲稿与方法备答.html',ROOT+'/STATUS.md',ROOT+'/PROJECT_CURRENT.md'];
const protectedFiles=[];for(const p of sourcePaths){const b=await fs.readFile(p);protectedFiles.push({path:p,bytes:b.length,sha256:hash(b),role:p.endsWith('PROJECT_CURRENT.md')?'administrative_before':'preserve'});}
await fs.writeFile(WORK+'/sources_pre.json',JSON.stringify(protectedFiles,null,2));
await fs.copyFile(ROOT+'/PROJECT_CURRENT.md',WORK+'/PROJECT_CURRENT_before.md');
const pres=await PresentationFile.importPptx(await FileBlob.load(SOURCE));
if(pres.slides.items.length!==46)throw Error('Expected 46 slides');
const mm=s=>`${Math.floor(s/60)}:${String(s%60).padStart(2,'0')}`;
const route=segments.map(s=>s.page).join(' → ');
let elapsed=0;
for(const [i,s]of segments.entries()){s.segment=i+1;s.start=mm(elapsed);elapsed+=s.seconds;s.end=mm(elapsed);s.next=i+1<segments.length?segments[i+1].page:null;}
const routeText='5分钟路线（原PPT页码）：'+route+'。时间为排练建议，不自动翻页。';
const oldNotes=pres.slides.items.map(s=>s.speakerNotes.text);
let full='# 导师汇报v2a：五分钟优先，详细讲稿备查\n\n'+routeText+'\n\n原46页顺序与页码不变。使用“5分钟汇报”自定义放映顺序，或在普通放映中输入原页码后按Enter跳页。只有12页进入短讲。\n\n';
for(const[i,s]of pres.slides.items.entries()){
 const seg=segments.find(x=>x.page===i+1);
 const intro=seg?`【5分钟口头汇报 第${seg.segment}/12段】\n原PPT第${seg.page}页；${seg.start}–${seg.end}，约${seg.seconds}秒\n主题：${seg.topic}\n\n${seg.speech}\n\n【翻页】${seg.next?`下一段到原PPT第${seg.next}页。自定义放映按下一页即可；普通放映输入${seg.next}后按Enter。`:'本段结束后停下，请老师指导，不自动讲附录。'}`:`【5分钟汇报：本页跳过，追问时备查】\n${routeText}\n原详细讲稿与来源保留如下。`;
 s.speakerNotes.text=intro+'\n\n================ 原详细讲解与来源 ================\n'+oldNotes[i];
 full+=`## 原PPT第${i+1}页\n\n${s.speakerNotes.text}\n\n`;
}
await fs.writeFile(WORK+'/segments_timed.json',JSON.stringify(segments,null,2));
await fs.writeFile(WORK+'/notes_before.json',JSON.stringify(oldNotes,null,2));
await fs.writeFile(OUT+'/逐页讲稿_v2a_含五分钟提示.md',full);
let guide='# 五分钟口头汇报与翻页提示\n\n'+routeText+'\n\n本稿兼顾前期主要成果与最近按罗论文完成的状态研究。数字不逐项念，优先讲正文。正常语速约5分钟，请排练一次。\n\n';
guide+='| 时间 | 原PPT页码 | 本段目的 | 下一页 |\n|---|---:|---|---:|\n';
for(const s of segments)guide+=`| ${s.start}–${s.end} | ${s.page} | ${s.topic} | ${s.next??'结束'} |\n`;
for(const s of segments)guide+=`\n## ${s.start}–${s.end} · 翻到第${s.page}页\n\n${s.speech}\n\n**翻页提示：${s.next?'接着到第'+s.next+'页':'讲完停下，请老师指导'}。**\n`;
guide+='\n## 备查页\n\n第3页项目总览，第5页处理流程，第6页SNN版本，第7页全群marker，第12页DE火山图，第17页证据总结，以及第19–46页方法附录。短讲跳过不代表删除或未完成。\n\n## 使用方法\n\n打开同目录PPTX，按F5应进入“5分钟汇报”自定义放映。原46页仍在编辑视图，页码保持不变。若软件未采用自定义放映，选择“幻灯片放映→自定义幻灯片放映→5分钟汇报”；也可普通放映时输入原页码后按Enter。演讲者备注先显示五分钟段落，其后保留详细讲解与来源。不使用自动计时翻页。\n';
await fs.writeFile(OUT+'/五分钟口头汇报_翻页版.md',guide);
const esc=s=>s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
let html='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>五分钟汇报：翻页讲稿</title><style>body{font:18px/1.8 "Microsoft YaHei",sans-serif;max-width:900px;margin:40px auto;padding:0 28px;color:#173043}h2{margin-top:40px;color:#145d65}nav{background:#f1f5f6;padding:18px}a{color:#145d65}small{color:#647480}section{break-inside:avoid}@media print{body{font-size:14px}nav{position:static}}</style><h1>五分钟汇报与翻页提示</h1><p>'+esc(routeText)+'</p><nav>'+segments.map(s=>`<a href="#p${s.page}">${s.start} 第${s.page}页</a>`).join('　')+'</nav>';
for(const s of segments)html+=`<section id="p${s.page}"><h2>${s.start}–${s.end}　原PPT第${s.page}页</h2><small>${esc(s.topic)}，约${s.seconds}秒</small><p>${esc(s.speech)}</p><b>${s.next?'下一段翻到第'+s.next+'页':'结束，请老师指导'}</b></section>`;
html+='<h2>详细讲解</h2><p>每页PPT备注保留详细讲稿和来源。完整逐页稿见同目录Markdown。原方法和42问见旧版讲稿，科学内容未改。</p><p><a href="../../导师汇报_20261021_v2/成品/讲稿与方法备答.html">打开原方法与问答备查</a></p></html>';
await fs.writeFile(OUT+'/五分钟口头汇报_翻页版.html',html);
await(await PresentationFile.exportPptx(pres)).save(WORK+'/candidate_notes.pptx');
console.log(JSON.stringify({status:'NOTES_AUTHORED',slides:46,route:segments.map(s=>s.page),planned_seconds:300,spoken_han:segments.map(s=>s.speech).join('').match(/[\u3400-\u9fff]/g).length}));
