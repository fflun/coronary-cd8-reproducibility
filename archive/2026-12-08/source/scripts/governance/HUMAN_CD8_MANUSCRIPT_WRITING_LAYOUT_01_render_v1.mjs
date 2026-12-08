// Local document rendering only; no network requests or scientific calculations.
import fs from 'node:fs';
import path from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {createRequire} from 'node:module';
const require = createRequire(import.meta.url);
const dep = 'C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const {chromium} = require(path.join(dep,'playwright'));
const {marked} = await import(pathToFileURL(path.join(dep,'marked/lib/marked.esm.js')).href);
const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..');
const run = path.join(root,'results/HUMAN_CD8_MANUSCRIPT_WRITING_LAYOUT_01_v1');
const cfg = JSON.parse(fs.readFileSync(path.join(run,'render_input_v1.json'),'utf8'));
const out = path.join(run,'preview'); fs.mkdirSync(out,{recursive:true});
const qa = path.join(run,'qa'); fs.mkdirSync(qa,{recursive:true});
const esc = s => String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const css = `*{box-sizing:border-box}html{scroll-behavior:auto}body{margin:0;background:#eef2f4;color:#1d2c36;font:17px/1.65 Georgia,'Times New Roman','Microsoft YaHei',serif}a{color:#215778;text-decoration:underline;text-underline-offset:3px;overflow-wrap:anywhere}header{background:#153f55;color:white;padding:24px max(24px,calc((100vw - 1160px)/2));font-family:Arial,'Microsoft YaHei',sans-serif}header .eyebrow{letter-spacing:1px;font-size:13px;text-transform:uppercase;color:#d2e3eb}header h1{font-size:28px;margin:5px 0 10px}nav{display:flex;gap:18px;flex-wrap:wrap;font-size:15px}nav a{color:#e8f3f8}main{max-width:1220px;margin:28px auto 50px;padding:0 24px}.paper{max-width:920px;background:white;margin:auto;padding:36px 44px;box-shadow:0 2px 12px #173b5110}.prose-block{padding:14px 0;border-top:1px solid #dee5e8}h1,h2,h3,h4{font-family:Arial,'Microsoft YaHei',sans-serif;line-height:1.25;overflow-wrap:anywhere}h1{font-size:30px}h2{font-size:25px;color:#174b64;margin-top:32px}h3{font-size:21px;margin-top:22px}p{margin:14px 0}table{width:100%;border-collapse:collapse;table-layout:fixed;font:14px/1.45 Arial,'Microsoft YaHei',sans-serif}th,td{border:1px solid #cbd5dc;padding:10px;text-align:left;vertical-align:top;overflow-wrap:anywhere}th{background:#e8f0f4}code{font:14px/1.5 Consolas,monospace;background:#eef2f5;padding:2px 4px;overflow-wrap:anywhere}ul{padding-left:22px}.figure-page{background:white;padding:26px 30px;max-width:1220px;margin:auto}.figure-page h2{margin:0 0 10px}.panel-tag{font:700 15px Arial,sans-serif;color:#456170;margin:10px 0}.scientific-image{display:block;width:100%;height:auto;object-fit:contain;max-width:100%;border:1px solid #e4e9ec}.caption{font:16px/1.65 Arial,'Microsoft YaHei',sans-serif;max-width:1080px;margin:24px auto 10px}.caption b{color:#174b64}.meta{font:13px/1.5 Arial,sans-serif;color:#536974;overflow-wrap:anywhere}.cards{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px}.card{display:block;background:white;padding:20px;border:1px solid #ccd8df;text-decoration:none;color:#173d52;font-family:Arial,'Microsoft YaHei',sans-serif}.card h3{margin:0 0 8px;font-size:20px}.note{background:#e9f1f5;border-left:4px solid #497a96;padding:16px;font:16px/1.6 Arial,'Microsoft YaHei',sans-serif}.backlinks{font:15px Arial,sans-serif;display:flex;gap:24px;margin:18px 0}footer{font:13px Arial,sans-serif;text-align:center;padding:25px;color:#48606f}@media(max-width:700px){body{font-size:16px}main{padding:0 12px}.paper{padding:20px}.figure-page{padding:16px}.cards{grid-template-columns:1fr}table{font-size:12px}th,td{padding:5px}header{padding:18px}}@media print{body{background:white}header,nav,.backlinks,footer{display:none}main{margin:0;padding:0}.paper,.figure-page{padding:0;box-shadow:none}.prose-block{break-inside:auto}h2,h3{break-after:avoid}.scientific-image{break-inside:avoid}.caption{break-inside:auto}a{color:inherit}table{break-inside:auto}}`;
const nav = `<nav><a href="index.html">Review home</a><a href="manuscript.html">Methods &amp; Results</a><a href="figures.html">Main figures</a><a href="supplement.html">Supplement</a><a href="source-index.html">Source tables</a><a href="terminology.html">Terminology</a></nav>`;
const wrap = (title,body) => `<!doctype html><html lang="en"><head><meta charset="UTF-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${esc(title)}</title><style>${css}</style></head><body><header><div class="eyebrow">Frozen human evidence · review draft v1 · 22 Sep 2026</div><h1>${esc(title)}</h1>${nav}</header><main>${body}</main><footer>Writing and layout only. Original data, figures and scientific results unchanged. Not a complete submission.</footer></body></html>`;
const localDocLink = new Map(cfg.docs.map(d=>[path.resolve(d.source),d.id+'.html']));
localDocLink.set(path.resolve(root,'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_figures_v1.md'),'figures.html');
for(const doc of cfg.docs){
 let html=marked.parse(fs.readFileSync(doc.source,'utf8'));
 html=html.replace(/(href|src)="([^"]+)"/g,(full,att,url)=>{
  if(/^(https?:|#|data:)/i.test(url))return full;
  const dest=path.resolve(path.dirname(doc.source),url);
  return `${att}="${localDocLink.get(dest)||pathToFileURL(dest).href}"`;
 });
 if(doc.id==='manuscript'){
  // Review sections, not artificial journal pagination. Each subsection is screenshot-verifiable.
  const pieces=html.split(/(?=<h3>)/);
  html=pieces.map((s,i)=>`<section class="prose-block" data-section="${i}">${s}</section>`).join('');
 }
 fs.writeFileSync(path.join(out,doc.id+'.html'),wrap(doc.title,`<article class="paper">${html}</article>`));
}
for(const [i,p] of cfg.panels.entries()){
 const historical=p.historical_note?'<p class="note">Historical image labels are retained verbatim. Current manuscript authority: accepted seven-state working partition and 12 study-declared patients; older “proposed / not verified patient” footers describe the drawing date, not current metadata status.</p>':'';
 const body=`<article class="figure-page"><h2>${esc(p.label)} | ${esc(p.title)}</h2><div class="panel-tag">${p.group==='Fig1'?'FROZEN-COUNT SCHEMATIC':'ORIGINAL SCIENTIFIC PANEL · UNCHANGED'}</div>${historical}<a href="${pathToFileURL(p.source).href}"><img class="scientific-image" src="${pathToFileURL(p.source).href}" width="${p.width}" height="${p.height}" alt="${esc(p.label+' '+p.title)}"></a><div class="caption"><b>${esc(p.label)}.</b> ${esc(p.caption)}</div><p class="meta">Source: ${esc(path.relative(root,p.source).replaceAll('\\','/'))}<br>Original ${p.width} × ${p.height}; click image for full resolution. Panel numbering is outside the original image.</p><div class="backlinks">${i>0?`<a href="${cfg.panels[i-1].id}.html">Previous panel</a>`:''}${i<cfg.panels.length-1?`<a href="${cfg.panels[i+1].id}.html">Next panel</a>`:''}</div></article>`;
 fs.writeFileSync(path.join(out,p.id+'.html'),wrap(p.label,body));
}
for(const [name,place] of [['figures','main'],['supplement','supplement']]){
 const cards=cfg.panels.filter(p=>p.placement===place).map(p=>`<a class="card" href="${p.id}.html"><h3>${esc(p.label)}</h3>${esc(p.title)}<p class="meta">${p.width} × ${p.height} original pixels · complete caption</p></a>`).join('');
 fs.writeFileSync(path.join(out,name+'.html'),wrap(place==='main'?'Main figure book':'Supplementary figure book',`<p class="note">Panels are displayed individually at readable width rather than compressed into a single plate. Original axes, colours, titles and data are retained. Full legends explain historical labels and present interpretation boundaries.</p><div class="cards">${cards}</div>`));
}
fs.writeFileSync(path.join(out,'index.html'),wrap('Human arterial CD8 · manuscript review',`<article class="paper"><h2>Methods, Results and accepted figures</h2><p>Three separate evidence roles: coronary discovery, GSE253903 patient comparisons and GSE246315 module context. This package contains no new statistical or biological analysis.</p><div class="note">中文阅读提示：这是已验收结果的英文写作与版面稿，不是新增科学结果。候选仍为RNA操作性定义；方向稳定不等于持续显著；外部模块支持不是Tpex身份验证。</div><div class="cards"><a class="card" href="manuscript.html"><h3>Read the manuscript</h3>Five Results sections, Methods and denominator table</a><a class="card" href="figures.html"><h3>Main figures 1–5</h3>Original panels, full captions, one readable panel per page</a><a class="card" href="supplement.html"><h3>Supplementary figures 1–6</h3>Lineage, source, depth and negative-result limits retained</a><a class="card" href="source-index.html"><h3>Original source tables</h3>Complete results, including nonsignificant and untested entries</a></div><p><a href="terminology.html">Terminology ledger and interpretation rules</a></p><p>No Word or PDF was generated. Journal format, author ethics wording and submission declarations remain outside this draft.</p></article>`));
const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',args:['--disable-gpu','--allow-file-access-from-files']});
const page=await browser.newPage({viewport:{width:1320,height:1000},deviceScaleFactor:1});
await page.route(/^https?:\/\//,r=>r.abort());
const receipt=[];
for(const filename of fs.readdirSync(out).filter(f=>f.endsWith('.html')).sort()){
 await page.goto(pathToFileURL(path.join(out,filename)).href,{waitUntil:'load'});
 await page.evaluate(()=>document.fonts.ready);
 const info=await page.evaluate(()=>({title:document.title,scrollWidth:document.documentElement.scrollWidth,width:window.innerWidth,
  images:[...document.images].map(i=>({ok:i.complete&&i.naturalWidth>0,natural:i.naturalWidth,display:i.getBoundingClientRect().width})),
  brokenLocalLinks:[...document.querySelectorAll('a[href]')].filter(a=>!a.getAttribute('href')).length}));
 if(filename==='manuscript.html'){
  const sections=page.locator('.prose-block');
  for(let i=0;i<await sections.count();i++)await sections.nth(i).screenshot({path:path.join(qa,`text-section-${String(i).padStart(2,'0')}.png`)});
 } else await page.screenshot({path:path.join(qa,filename.replace('.html','.png')),fullPage:true});
 receipt.push({file:filename,...info,pass:info.scrollWidth<=info.width && info.images.every(i=>i.ok)});
}
await page.setViewportSize({width:390,height:844});
for(const f of ['index.html','manuscript.html','figures.html']){
 await page.goto(pathToFileURL(path.join(out,f)).href,{waitUntil:'load'});
 const r=await page.evaluate(()=>({width:innerWidth,scrollWidth:document.documentElement.scrollWidth}));
 receipt.push({file:f,viewport:'mobile',...r,pass:r.scrollWidth<=r.width});
}
await browser.close();
fs.writeFileSync(path.join(qa,'browser_render_receipt_v1.json'),JSON.stringify(receipt,null,2));
fs.appendFileSync(path.join(root,'logs',cfg.task+'.log'),`${new Date().toISOString()} RENDER ${receipt.length} browser checks; HTML page screenshots plus manuscript sections; no network, PDF or new analysis\n`);
if(receipt.some(r=>!r.pass))throw Error('Render check failed; inspect receipt');
console.log(JSON.stringify({html:fs.readdirSync(out).filter(f=>f.endsWith('.html')).length,render_checks:receipt.length,screenshots:fs.readdirSync(qa).filter(f=>f.endsWith('.png')).length}));
