// Document formatting/QA only. All scientific panels are unchanged source files.
const fs=require('fs'),path=require('path'),{pathToFileURL,fileURLToPath}=require('url');
const root=path.resolve(__dirname,'../..'),run=path.join(root,'results/HUMAN_CD8_REPLICATION_INTEGRATION_20261011_v1');
const cfg=JSON.parse(fs.readFileSync(path.join(run,'render_config.json'),'utf8'));
const deps='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const {chromium}=require(path.join(deps,'playwright'));
const out=path.join(run,'preview'),qa=path.join(run,'qa');fs.mkdirSync(out,{recursive:true});fs.mkdirSync(qa,{recursive:true});
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
(async()=>{
const {marked}=await import(pathToFileURL(path.join(deps,'marked/lib/marked.esm.js')).href);
const css=`*{box-sizing:border-box}body{margin:0;background:#f1f3f4;color:#202d35;font:18px/1.65 Georgia,'Microsoft YaHei',serif}header{padding:24px 5%;background:#153f55;color:white}header small{color:#d1e6ec}nav{display:flex;flex-wrap:wrap;gap:20px;font:16px Arial,'Microsoft YaHei'}nav a{color:white}main{max-width:1240px;margin:24px auto;padding:0 20px}article{background:white;padding:28px 36px;margin-bottom:24px}article.prose{max-width:980px;margin:auto}h1,h2,h3{font-family:Arial,'Microsoft YaHei';line-height:1.3}h1{font-size:28px}h2{font-size:24px;color:#1b4e66}h3{font-size:21px}a{color:#195878;overflow-wrap:anywhere}table{border-collapse:collapse;width:100%;font:14px/1.5 Arial,'Microsoft YaHei';table-layout:fixed}td,th{border:1px solid #d0d9dc;padding:8px;vertical-align:top;overflow-wrap:anywhere}th{background:#eef3f5}code{overflow-wrap:anywhere;font-size:14px}img{display:block;max-width:100%;height:auto;margin:auto}section.chunk{padding:12px 0;border-top:1px solid #dfe5e8}.note{border-left:4px solid #54839a;background:#eef5f8;padding:16px}.caption{font:16px/1.6 Arial,'Microsoft YaHei';margin-top:24px}.meta{font:13px/1.5 Arial,'Microsoft YaHei';overflow-wrap:anywhere;color:#57666c}.grid{display:grid;grid-template-columns:repeat(2,1fr);gap:16px}.card{background:white;padding:22px;border:1px solid #d1dce0;display:block;text-decoration:none}.tag{font:16px Arial,'Microsoft YaHei';padding-bottom:14px}footer{text-align:center;padding:24px;font:14px Arial,'Microsoft YaHei'}@media(max-width:700px){main{padding:8px}article{padding:16px}.grid{grid-template-columns:1fr}table{font-size:12px}td,th{padding:4px}}@media print{header,nav,footer{display:none}main{margin:0;padding:0}article{padding:0;break-after:page}body{background:white}h2,h3{break-after:avoid}img{break-inside:avoid}}`;
const nav='<nav><a href="index.html">中文导读</a><a href="manuscript.html">Results / Methods</a><a href="figures.html">4张主图</a><a href="supplement.html">补充图</a><a href="novelty.html">新增信息审查</a><a href="sources.html">完整证据</a><a href="terminology.html">术语</a></nav>';
const wrap=(title,body)=>`<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>${esc(title)}</title><style>${css}</style><header><small>11 OCT 2026 · MANUSCRIPT v4 · EXISTING EVIDENCE ONLY</small><h1>${esc(title)}</h1>${nav}</header><main>${body}</main><footer>原图与科学结果未改变 · 部分转录复现，不是Tpex身份验证 · 尚非完整投稿包</footer></html>`;
const docMap=new Map(cfg.docs.map(d=>[path.resolve(d.source),d.id+'.html']));
docMap.set(path.join(root,'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_figures_v4.md'),'figures.html');
function renderMd(text,source){return marked.parse(text).replace(/(href|src)="([^"]+)"/g,(full,att,url)=>{
 if(/^(https?:|#|data:)/i.test(url))return full;
 const dest=path.resolve(path.dirname(source),url);
 return `${att}="${docMap.get(dest)||pathToFileURL(dest).href}"`;
});}
for(const d of cfg.docs){let body=renderMd(fs.readFileSync(d.source,'utf8'),d.source);body=body.split(/(?=<h[23]>)/).map(s=>`<section class="chunk">${s}</section>`).join('');fs.writeFileSync(path.join(out,d.id+'.html'),wrap(d.title,`<article class="prose">${body}</article>`));}
for(const p of cfg.panels){
 // Some inherited captions contain an old image link after the prose; omit that
 // duplicate here. The dedicated source image remains byte-for-byte unchanged.
 p.caption=p.caption.replace(/!\[.*?\]\(.*?\)/g,'').replace('Panels a–b concern only','Main Fig. 2a–b concerns only').trim();
 const cap=renderMd(p.caption,path.join(root,'reports/figure-book.md'));
 const body=`<article><h2>${esc(p.label)} | ${esc(p.title)}</h2><p class="tag">UNCHANGED ORIGINAL PANEL · 点击原图查看完整分辨率</p><a href="${pathToFileURL(p.source).href}"><img src="${pathToFileURL(p.source).href}" alt="${esc(p.label)}"></a><div class="caption">${cap}</div><p class="meta">${esc(path.relative(root,p.source))}</p></article>`;
 fs.writeFileSync(path.join(out,p.id+'.html'),wrap(p.label,body));
}
for(const place of ['main','supplement']){
 const list=cfg.panels.filter(p=>p.placement===place);
 const cards=list.map(p=>`<a class="card" href="${p.id}.html"><strong>${esc(p.label)}</strong><br>${esc(p.title)}</a>`).join('');
 fs.writeFileSync(path.join(out,place==='main'?'figures.html':'supplement.html'),wrap(place==='main'?'Main figures 1–4':'Supplementary figures 1–12',`<article class="note">已有科学图逐面板展示，未压缩成难读的拼图。原图号/历史状态标签保留，现行图注说明其适用范围；英文Results使用本版新图号。完整主图共4组9个面板。</article><div class="grid">${cards}</div>`));
}
fs.writeFileSync(path.join(out,'index.html'),wrap('颈动脉CD8转录状态：发现、参照敏感性与部分复现',`<article class="prose"><h2>这版论文讲什么？</h2><p>同一患者、相近CD8背景中，RNA定义的记忆相关候选具有转录差异；更换参照后多数效应减弱，另一批患者中部分差异仍可重复。</p><div class="note">原19基因中17个外部可评价、均同方向但效应均减弱；4个达到统计标准，GZMA/CST7最稳健。不是19个全验证，不是Tpex确证。</div><h2>四张主图的阅读顺序</h2><ol><li>研究谁：七种工作状态与固定A/B候选。</li><li>发现什么：七患者C1配对转录差异。</li><li>是否受对照影响：同六患者更换参照后的保留与衰减。</li><li>另一批人能否看到：八患者适配背景内的部分复现。</li></ol><p><a href="manuscript.html">打开完整Results与Methods</a> · <a href="figures.html">打开主图</a> · <a href="novelty.html">查看新增信息与限制审查</a></p><h2>本轮实际完成</h2><p>论文v4、4组主图与12组补充图的可浏览图册、图注、术语及证据索引。未新增统计、评分、队列、身份筛选；旧v1–v3与原图保留。</p><p>尚未完成：投稿期刊选择、完整摘要/引言、作者与伦理声明。审查认为本稿有细分、累积性贡献，但不能保证发表，也未证明超出全部普通记忆连续谱。</p></article>`));
const browser=await chromium.launch({headless:true,executablePath:'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',args:['--disable-gpu','--allow-file-access-from-files']});
const page=await browser.newPage({viewport:{width:1440,height:1000}});await page.route(/^https?:\/\//,r=>r.abort());
const checks=[];
for(const f of fs.readdirSync(out).filter(f=>f.endsWith('.html'))){
 await page.goto(pathToFileURL(path.join(out,f)).href);await page.evaluate(()=>document.fonts.ready);
 const info=await page.evaluate(()=>({width:innerWidth,scrollWidth:document.documentElement.scrollWidth,images:[...document.images].map(i=>({ok:i.complete&&i.naturalWidth>0,width:i.naturalWidth,display:i.clientWidth}))}));
 const bad=[];for(const u of await page.locator('a').evaluateAll(els=>els.map(a=>a.href))){if(u.startsWith('file:')&&!fs.existsSync(fileURLToPath(u)))bad.push(u);}
 checks.push({file:f,...info,badLinks:bad,pass:info.scrollWidth<=info.width&&info.images.every(x=>x.ok)&&bad.length===0});
 if(/^F\d/.test(f)||['index.html','novelty.html'].includes(f))await page.screenshot({path:path.join(qa,f.replace('.html','.png')),fullPage:true});
 if(f==='manuscript.html'){
 const chunks=page.locator('.chunk');for(let i=0;i<await chunks.count();i++)await chunks.nth(i).screenshot({path:path.join(qa,`text-${i}.png`)});
 }
}
await browser.close();
fs.writeFileSync(path.join(qa,'render_receipt.json'),JSON.stringify(checks,null,2));
if(checks.some(x=>!x.pass))throw Error('Render/link check failure: inspect receipt');
console.log(JSON.stringify({pages:checks.length,passed:checks.filter(x=>x.pass).length}));
})();
