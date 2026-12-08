// Artifact integrity and writing-only closure; no expression or scientific models.
const fs=require('fs'),path=require('path'),crypto=require('crypto');
const root=path.resolve(__dirname,'../..');
const run=path.join(root,'results/HUMAN_CD8_REPLICATION_INTEGRATION_20261011_v1');
const sha=p=>crypto.createHash('sha256').update(fs.readFileSync(p)).digest('hex');
const snapshot=JSON.parse(fs.readFileSync(path.join(run,'input_snapshot.json'),'utf8'));
const integrity=snapshot.map(x=>({...x,post_bytes:fs.statSync(path.join(root,x.path)).size,post_sha256:sha(path.join(root,x.path))}));
if(integrity.some(x=>x.bytes!==x.post_bytes||x.sha256!==x.post_sha256))throw Error('Protected source drift');
const render=JSON.parse(fs.readFileSync(path.join(run,'qa/render_receipt.json'),'utf8'));
if(render.length!==34||render.some(x=>!x.pass))throw Error('Render not passed');
const reports=fs.readdirSync(path.join(root,'reports')).filter(n=>n.startsWith('HUMAN-CD8-REPLICATION-INTEGRATION-20261011_')||(n.startsWith('HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_')&&n.endsWith('_v4.md'))).map(n=>path.join(root,'reports',n));
const broken=[];
for(const p of reports){
  const text=fs.readFileSync(p,'utf8');
  for(const m of text.matchAll(/\]\(([^)]+)\)/g)){
    if(/^(https?:|#)/.test(m[1]))continue;
    const dest=path.resolve(path.dirname(p),m[1]);
    if(!fs.existsSync(dest))broken.push({file:p,target:dest});
  }
}
if(broken.length)throw Error(JSON.stringify(broken));
fs.writeFileSync(path.join(run,'final_validation_receipt.json'),JSON.stringify({time:new Date().toISOString(),protected:integrity,protected_pass:integrity.length,render_pages:34,render_pass:34,markdown_documents:reports.length,broken_local_links:broken,visual_review:'9 main panels; selected prose including added external Results and Table 1; old supplementary panels load-checked, not all visually re-audited',new_scientific_analysis:false,status_md_unchanged:true,project_current_updated:true},null,2));
const log=path.join(root,'logs/HUMAN-CD8-REPLICATION-INTEGRATION-20261011.log');
if(fs.existsSync(log))throw Error('Preserve prior closure log');
fs.writeFileSync(log,`${new Date().toISOString()}\nWRITING_AND_FIGURE_INTEGRATION_COMPLETE\nprotected ${integrity.length}/${integrity.length} bytes/SHA256 unchanged\nrender 34/34 PASS\nmain visual panels 9/9 inspected\nno expression read; no server; no scientific analysis\nminor editorial fixes: table row, duplicate image link, historical figure cross-reference\nPROJECT_CURRENT administrative pointer updated; STATUS preserved\nSTOP; no downstream task started\n`);
fs.copyFileSync(log,log+'.sealed');
function walk(dir){return fs.readdirSync(dir,{withFileTypes:true}).flatMap(e=>e.isDirectory()?walk(path.join(dir,e.name)):[path.join(dir,e.name)]);}
const scripts=fs.readdirSync(path.join(root,'scripts/governance')).filter(n=>n.startsWith('HUMAN_CD8_replication_manuscript_')&&n.includes('20261011')).map(n=>path.join(root,'scripts/governance',n));
const files=[...new Set([...reports,...scripts,...walk(run),log,log+'.sealed',path.join(root,'PROJECT_CURRENT.md')])].sort();
const manifest=files.map(p=>({path:path.relative(root,p).replaceAll('\\','/'),bytes:fs.statSync(p).size,sha256:sha(p)}));
const out=path.join(root,'results/tables/HUMAN-CD8-REPLICATION-INTEGRATION-20261011_output_manifest_v1.csv');
if(fs.existsSync(out))throw Error('Preserve prior manifest');
fs.writeFileSync(out,'path,bytes,sha256\n'+manifest.map(x=>`"${x.path}",${x.bytes},${x.sha256}`).join('\n')+'\n');
console.log(JSON.stringify({protected:integrity.length,artifacts:manifest.length,render_pass:34,manifest:out}));
