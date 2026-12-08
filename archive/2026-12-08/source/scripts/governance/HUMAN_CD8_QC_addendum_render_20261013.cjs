// Writing, local rendering and file-integrity checks only. No scientific analysis.
const fs=require('fs'),path=require('path'),crypto=require('crypto');
const {pathToFileURL,fileURLToPath}=require('url');
const root=path.resolve(__dirname,'../..');
const run=path.join(root,'results/HUMAN_CD8_MANUSCRIPT_QC_ADDENDUM_20261013_v1');
const out=path.join(run,'preview'),qa=path.join(run,'qa');
const deps='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const hash=p=>crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex');
const prefix='reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_';
const docs=[
 ['index','中文结论与疾病对照建议','reports/HUMAN-CD8-MANUSCRIPT-QC-ADDENDUM-20261013_readme_v1.md'],
 ['manuscript','论文 v4a',prefix+'manuscript_v4a.md'],
 ['figures','原图与修订图注',prefix+'figures_v4a.md'],
 ['qc','QC补充说明',prefix+'QC_supplement_v4a.md'],
 ['sources','证据索引',prefix+'source_index_v4a.md'],
 ['terminology','术语',prefix+'terminology_ledger_v4a.md']
].map(([id,title,source])=>({id,title,source:path.join(root,source)}));
const originals=JSON.parse(fs.readFileSync(path.join(run,'old_manuscript_hashes.json'),'utf8'));
const protection=originals.map(x=>({...x,actual_sha256:hash(path.join(root,x.path))}));
if(protection.some(x=>x.sha256!==x.actual_sha256))throw Error('Old manuscript hash changed');
const figureText=fs.readFileSync(docs[2].source,'utf8');
const oldFigureText=fs.readFileSync(path.join(root,prefix+'figures_v4.md'),'utf8');
const imgs=s=>[...s.matchAll(/!\[[^\]]*\]\(([^)]+)\)/g)].map(x=>x[1]);
if(JSON.stringify(imgs(figureText))!==JSON.stringify(imgs(oldFigureText)))throw Error('Scientific image list changed');
const imageProtection=imgs(figureText).map(p=>({path:p,sha256:hash(p)}));
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
(async()=>{
 fs.mkdirSync(out,{recursive:true});fs.mkdirSync(qa,{recursive:true});
 const {marked}=await import(pathToFileURL(path.join(deps,'marked/lib/marked.esm.js')).href);
 const {chromium}=require(path.join(deps,'playwright'));
 const map=new Map(docs.map(x=>[x.source,x.id+'.html']));
 const nav=docs.map(d=>`<a href="${d.id}.html">${d.title}</a>`).join(' ');
 const css=`*{box-sizing:border-box}body{margin:0;background:#f4f6f7;color:#213139;font:18px/1.7 Georgia,'Microsoft YaHei',serif}header{background:#173e51;color:white;padding:22px 5%}nav{display:flex;gap:18px;flex-wrap:wrap;font:15px Arial,'Microsoft YaHei'}nav a{color:white}main{max-width:1080px;margin:24px auto;background:white;padding:34px 40px}h1,h2,h3{font-family:Arial,'Microsoft YaHei';line-height:1.35}h1{font-size:29px}h2{font-size:24px;color:#205267}h3{font-size:21px}a{color:#185e7b;overflow-wrap:anywhere}code{font-size:14px;overflow-wrap:anywhere}table{width:100%;border-collapse:collapse;table-layout:fixed;font:14px/1.5 Arial,'Microsoft YaHei'}th,td{padding:9px;border:1px solid #cdd7dc;vertical-align:top;overflow-wrap:anywhere}th{background:#edf3f5}img{display:block;max-width:100%;height:auto;margin:18px auto}footer{font-size:14px;color:#52656e;padding:20px}small{font:14px Arial,'Microsoft YaHei'}@media(max-width:700px){main{margin:8px;padding:16px}table{font-size:12px}th,td{padding:4px}}`;
 for(const d of docs){
  const md=fs.readFileSync(d.source,'utf8');
  const body=marked.parse(md).replace(/(href|src)="([^"]+)"/g,(full,att,url)=>{
   if(/^(https?:|#|data:)/i.test(url))return full;
   // marked percent-encodes non-ASCII image paths; decode once before file URL conversion.
   const target=path.resolve(path.dirname(d.source),decodeURIComponent(url));
   return `${att}="${map.get(target)||pathToFileURL(target).href}"`;
  });
  fs.writeFileSync(path.join(out,d.id+'.html'),`<!doctype html><html lang="${d.id==='index'?'zh-CN':'en'}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${esc(d.title)}</title><style>${css}</style></head><body><header><small>13 OCT 2026 · v4a · WRITING ONLY</small><h1>${esc(d.title)}</h1><nav>${nav}</nav></header><main>${body}</main><footer>旧稿、原图与数值结果保留；本轮没有新增分析。临床比较是建议，尚未启动。</footer></body></html>`);
 }
 const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',args:['--disable-gpu','--allow-file-access-from-files']});
 const page=await browser.newPage({viewport:{width:1440,height:1000}});
 await page.route(/^https?:\/\//,r=>r.abort());
 const checks=[];
 for(const d of docs){
  await page.goto(pathToFileURL(path.join(out,d.id+'.html')).href);await page.evaluate(()=>document.fonts.ready);
  const visual=await page.evaluate(()=>({viewport:innerWidth,width:document.documentElement.scrollWidth,brokenImages:[...document.images].filter(i=>!i.complete||!i.naturalWidth).length}));
  const missing=[];for(const url of await page.locator('a').evaluateAll(es=>es.map(e=>e.href))){if(url.startsWith('file:')&&!fs.existsSync(fileURLToPath(url)))missing.push(url);}
  checks.push({id:d.id,...visual,missingLinks:missing,pass:visual.width<=visual.viewport&&visual.brokenImages===0&&missing.length===0});
  if(d.id==='index'||d.id==='qc')await page.screenshot({path:path.join(qa,d.id+'.png'),fullPage:false});
  if(d.id==='manuscript'){
   await page.getByRole('heading',{name:'Public QC provenance limited the strength of external replication',exact:true}).scrollIntoViewIfNeeded();
   await page.screenshot({path:path.join(qa,'manuscript-QC.png')});
  }
 }
 await page.setViewportSize({width:430,height:900});await page.goto(pathToFileURL(path.join(out,'index.html')).href);
 const narrow=await page.evaluate(()=>({viewport:innerWidth,width:document.documentElement.scrollWidth}));
 checks.push({id:'index-narrow',...narrow,pass:narrow.width<=narrow.viewport});
 await page.screenshot({path:path.join(qa,'index-narrow.png')});await browser.close();
 for(const x of imageProtection)if(hash(x.path)!==x.sha256)throw Error('Original image changed');
 const wordCount=s=>(s.match(/\S+/g)||[]).length;
 const oldMs=fs.readFileSync(path.join(root,prefix+'manuscript_v4.md'),'utf8');
 const newMs=fs.readFileSync(docs[1].source,'utf8');
 const results=s=>s.split('## Results')[1].split('## Methods')[0];
 const receipt={task:'MANUSCRIPT QC ADDENDUM',scientific_analysis_performed:false,old_files:protection,original_images:imageProtection,render_checks:checks,results_words:{before:wordCount(results(oldMs)),after:wordCount(results(newMs))}};
 fs.writeFileSync(path.join(qa,'render_and_integrity_receipt.json'),JSON.stringify(receipt,null,2));
 const paths=docs.map(d=>d.source).concat(fs.readdirSync(out).map(f=>path.join(out,f)));
 const manifest=paths.map(p=>({path:path.relative(root,p),bytes:fs.statSync(p).size,sha256:hash(p)}));
 fs.writeFileSync(path.join(run,'output_manifest.json'),JSON.stringify(manifest,null,2));
 console.log(JSON.stringify({pages:docs.length,images:imageProtection.length,checks,old_files_unchanged:true}));
 if(checks.some(x=>!x.pass))process.exitCode=1;
})().catch(e=>{console.error(e);process.exitCode=1;});
