// Local document rendering only. Reuses existing figures; no scientific computation.
const fs=require('fs'),path=require('path'),{pathToFileURL,fileURLToPath}=require('url');
const root=path.resolve(__dirname,'../..'),out=path.join(root,'results/HUMAN_CD8_CLINICAL_WRITING_20261015_v1/preview');
const deps='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const specs=[['manuscript','完整英文稿','HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4h.md'],['clinical','临床整合说明及既有图件','HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_clinical_addendum_v4h.md'],['exclusion','作者样本排除核查','HUMAN-CD8-AUTHOR-SAMPLE-EXCLUSION-REVIEW-20261015.md']].map(([id,title,name])=>({id,title,source:path.join(root,'reports',name)}));
(async()=>{
 const {marked}=await import(pathToFileURL(path.join(deps,'marked/lib/marked.esm.js')).href);
 const {chromium}=require(path.join(deps,'playwright'));fs.mkdirSync(out,{recursive:true});
 const local=new Map(specs.map(x=>[x.source,x.id+'.html']));
 for(const x of specs){
  let content=marked.parse(fs.readFileSync(x.source,'utf8')).replace(/(href|src)="([^"]+)"/g,(all,attr,url)=>{
   if(/^(https?:|#|data:)/.test(url))return all;
   const p=path.resolve(path.dirname(x.source),decodeURIComponent(url));return `${attr}="${local.get(p)||pathToFileURL(p).href}"`;
  }).replaceAll('<table>','<div class="table-wrap"><table>').replaceAll('</table>','</table></div>');
  const html=`<!doctype html><html lang="${x.id==='manuscript'?'en':'zh-CN'}"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${x.title} · v4h</title><style>body{margin:0;background:#f1f4f5;color:#20343d;font:17px/1.7 Georgia,'Microsoft YaHei',serif}main{max-width:1160px;margin:24px auto;padding:28px;background:white}header{background:#234c5b;color:white;padding:20px}nav{display:flex;gap:22px;flex-wrap:wrap}nav a{color:white}h1,h2,h3{font-family:Arial,'Microsoft YaHei';line-height:1.4}h1{font-size:27px}h2{font-size:24px}h3{font-size:21px}a{color:#216482;overflow-wrap:anywhere}.table-wrap{overflow:auto}table{width:100%;border-collapse:collapse;min-width:700px;font:14px/1.6 Arial,'Microsoft YaHei'}th,td{padding:8px;border:1px solid #d4dde0;vertical-align:top}th{background:#edf3f5}img{max-width:100%;height:auto;display:block;margin:auto}code{overflow-wrap:anywhere;font-size:14px}@media(max-width:600px){main{margin:8px;padding:14px}}</style><header>15 OCT 2026 · v4h · 写作整合，无新分析<nav>${specs.map(s=>`<a href="${s.id}.html">${s.title}</a>`).join('')}</nav></header><main>${content}</main></html>`;
  fs.writeFileSync(path.join(out,x.id+'.html'),html);
 }
 const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',args:['--disable-gpu','--allow-file-access-from-files']});
 const page=await browser.newPage();await page.route(/^https?:\/\//,r=>r.abort());const checks=[];
 for(const width of [1440,430])for(const x of specs){
  await page.setViewportSize({width,height:1000});await page.goto(pathToFileURL(path.join(out,x.id+'.html')).href);await page.evaluate(()=>document.fonts.ready);
  const view=await page.evaluate(()=>({width:innerWidth,scroll:document.documentElement.scrollWidth,images:[...document.images].map(i=>i.complete&&i.naturalWidth>0)}));
  const broken=[];for(const url of await page.locator('a').evaluateAll(xs=>xs.map(x=>x.href)))if(url.startsWith('file:')&&!fs.existsSync(fileURLToPath(url)))broken.push(url);
  checks.push({id:x.id,width,...view,broken,pass:view.scroll<=width&&view.images.every(Boolean)&&broken.length===0});
  if(width===1440&&x.id==='clinical')await page.screenshot({path:path.join(out,'clinical-top.png')});
 }
 await browser.close();fs.writeFileSync(path.join(out,'render_receipt.json'),JSON.stringify(checks,null,2));
 if(checks.some(x=>!x.pass))throw Error('Document display QA failed');console.log(JSON.stringify({pages:3,desktop_mobile_checks:6,pass:true}));
})().catch(e=>{console.error(e);process.exitCode=1;});
