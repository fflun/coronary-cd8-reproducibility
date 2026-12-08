// Local document rendering and file checks only; no scientific calculations.
const fs=require('fs'),path=require('path'),{pathToFileURL,fileURLToPath}=require('url');
const root=path.resolve(__dirname,'../..');
const run=path.join(root,'results/HUMAN_CD8_MANUSCRIPT_SYMPTOM_ADDENDUM_20261013_v1');
const out=path.join(run,'preview'),qa=path.join(run,'qa');
const deps='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const {chromium}=require(path.join(deps,'playwright'));
const pre='HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_';
const specs=[
 ['index','论文结论与本次补充','HUMAN-CD8-MANUSCRIPT-SYMPTOM-ADDENDUM-20261013_readme_v1.md'],
 ['manuscript','Methods / Results / Discussion',pre+'manuscript_v4b.md'],
 ['symptoms','Supplementary Note 2 / Table 14',pre+'symptom_supplement_v4b.md'],
 ['acceptance','本次正式验收','HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01_controller_acceptance_v1.md'],
 ['figures','既有主图与补充图',pre+'figures_v4b.md'],
 ['sources','完整证据索引',pre+'source_index_v4b.md'],
 ['terminology','术语与解释边界',pre+'terminology_ledger_v4b.md'],
 ['qc','Supplementary Note 1 / QC provenance',pre+'QC_supplement_v4a.md']
].map(([id,title,file])=>({id,title,source:path.join(root,'reports',file)}));
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
(async()=>{
 const {marked}=await import(pathToFileURL(path.join(deps,'marked/lib/marked.esm.js')).href);
 for(const dir of [out,qa])fs.mkdirSync(dir,{recursive:true});
 const map=new Map(specs.map(x=>[x.source,x.id+'.html']));
 const css=`*{box-sizing:border-box}body{margin:0;background:#f2f4f5;color:#24343e;font:17px/1.7 Georgia,'Microsoft YaHei',serif}header{background:#214d60;color:white;padding:22px 5%}header small{color:#dcebf0;font-family:Arial}h1,h2,h3{font-family:Arial,'Microsoft YaHei';line-height:1.4}h1{font-size:27px}h2{font-size:23px;color:#254f62}h3{font-size:20px}header h1{color:white}nav{display:flex;flex-wrap:wrap;gap:12px 22px;font:15px Arial,'Microsoft YaHei'}nav a{color:white}main{max-width:1180px;margin:24px auto;background:white;padding:26px 36px}a{color:#1d6381;overflow-wrap:anywhere}section{margin:16px 0}table{border-collapse:collapse;width:100%;min-width:700px;font:14px/1.6 Arial,'Microsoft YaHei'}.table-wrap{overflow:auto;margin:16px 0}td,th{border:1px solid #d1dce1;padding:8px;vertical-align:top}th{background:#edf3f6}code{font-size:14px;overflow-wrap:anywhere}pre{overflow:auto}img{max-width:100%;height:auto;display:block;margin:16px auto}footer{text-align:center;font:14px Arial,'Microsoft YaHei';padding:24px;color:#5f6d76}@media(max-width:700px){main{padding:16px;margin:10px}header{padding:18px}h1{font-size:23px}body{font-size:16px}}@media print{header,footer{display:none}main{margin:0;padding:0}h2,h3{break-after:avoid}table{min-width:0}tr,img{break-inside:avoid}.table-wrap{overflow:visible}body{background:white;font-size:11pt}}`;
 const nav=specs.filter(x=>x.id!=='qc').map(x=>`<a href="${x.id}.html">${esc(x.title)}</a>`).join('');
 for(const d of specs){
  let html=marked.parse(fs.readFileSync(d.source,'utf8')).replace(/(href|src)="([^"]+)"/g,(all,attr,url)=>{
   if(/^(https?:|#|data:)/i.test(url))return all;
   // marked percent-encodes Unicode paths; decode once before filesystem resolution.
   // pathToFileURL then provides the single correct URL encoding.
   const p=path.resolve(path.dirname(d.source),decodeURIComponent(url));
   return `${attr}="${map.get(p)||pathToFileURL(p).href}"`;
  }).replace(/<table>/g,'<div class="table-wrap"><table>').replace(/<\/table>/g,'</table></div>');
  html=html.split(/(?=<h[23]>)/).map(x=>`<section>${x}</section>`).join('');
  const final=`<!doctype html><html lang="${['index','acceptance','terminology'].includes(d.id)?'zh-CN':'en'}"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${esc(d.title)}</title><style>${css}</style><header><small>13 OCT 2026 · MANUSCRIPT v4b · EXISTING RESULTS ONLY</small><h1>${esc(d.title)}</h1><nav>${nav}</nav></header><main>${html}</main><footer>原始科学结果与旧稿保留 · GZMA仅探索线索 · 尚未确立症状关联</footer></html>`;
  fs.writeFileSync(path.join(out,d.id+'.html'),final);
 }
 const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',args:['--disable-gpu','--allow-file-access-from-files']});
 const page=await browser.newPage({viewport:{width:1440,height:1000}});
 await page.route(/^https?:\/\//,r=>r.abort());
 const checks=[];
 for(const width of [1440,430]){
  await page.setViewportSize({width,height:1000});
  for(const d of specs){
   await page.goto(pathToFileURL(path.join(out,d.id+'.html')).href);
   await page.evaluate(()=>document.fonts.ready);
   const info=await page.evaluate(()=>({width:innerWidth,scrollWidth:document.documentElement.scrollWidth,images:[...document.images].map(x=>({loaded:x.complete&&x.naturalWidth>0,naturalWidth:x.naturalWidth})),tables:document.querySelectorAll('table').length}));
   const bad=[];
   for(const url of await page.locator('a').evaluateAll(xs=>xs.map(x=>x.href)))if(url.startsWith('file:')&&!fs.existsSync(fileURLToPath(url)))bad.push(url);
   checks.push({page:d.id,width,...info,badLinks:bad,pass:info.scrollWidth<=width&&info.images.every(x=>x.loaded)&&bad.length===0});
   if(d.id==='index')await page.screenshot({path:path.join(qa,`index-${width}.png`),fullPage:true});
   if(d.id==='symptoms'&&width===1440){
    for(const title of ['Supplementary Table 14a','Supplementary Table 14b','Supplementary Table 14c','Interpretation and limitations']){
     const part=page.locator('section').filter({has:page.getByRole('heading',{name:new RegExp('^'+title.replace(/[.*+?^${}()|[\]\\]/g,'\\$&'))})});
     await part.screenshot({path:path.join(qa,title.replaceAll(' ','-')+'.png')});
    }
   }
  }
 }
 await browser.close();
 fs.writeFileSync(path.join(qa,'render_receipt.json'),JSON.stringify(checks,null,2));
 if(checks.some(x=>!x.pass))throw Error('Document QA failure; see saved receipt');
 console.log(JSON.stringify({pages:specs.length,desktop_mobile_checks:checks.length,all_pass:true}));
})().catch(e=>{console.error(e);process.exitCode=1;});
