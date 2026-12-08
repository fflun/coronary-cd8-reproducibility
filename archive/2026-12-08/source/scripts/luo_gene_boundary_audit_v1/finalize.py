"""Close the evidence-only delivery after manual PNG inspection."""
from pathlib import Path
import json, hashlib, re, datetime
ROOT=Path(__file__).resolve().parents[2]
R=ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01'
P=ROOT/'reports/基因ID与父TNK_CD4CD8边界核查_20261114_v1'
T=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1'
F=ROOT/'results/figures/LUO_GENE_BOUNDARY_AUDIT_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
qa=json.loads((R/'delivery_QA.json').read_text(encoding='utf-8'))
assert qa['status']=='PASS'
md=(P/'论文定义与裁决边界.md').read_text(encoding='utf-8')
links=re.findall(r'\]\(([^)]+)\)',md)
missing=[v for v in links if not v.startswith(('http://','https://')) and not (P/v).resolve().exists()]
assert not missing,missing
qa['checks']['Markdown_source_links_exist']=True
qa['visual_review']={'status':'PASS','reviewed':['01_gene_ID_evidence.png','02_parent_CD4_CD8_protein.png','03_C7_C9_sample_protein.png'],'findings':'Labels, captions, legends and values readable. CCR7/SELL annotations moved to avoid covering points. Same-sample units and source/version displayed.'}
write(R/'delivery_QA.json',qa)
write(R/'execution_closeout.json',{
 'status':'EVIDENCE_AUDIT_COMPLETE',
 'closed_at':datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),
 'scope':'gene ID and synonym conflict inventory; parent TNK RNA/ADT boundary review; paper/code comparison',
 'formal_gene_or_cell_changes':0,'new_clustering_or_UMAP':False,
 'project_current_and_status_written':False,
 'technical_repairs':[
  {'stage':'extra ADT export','issue':'fread compressed input required unavailable R.utils','repair':'native gzfile interface; synthetic gzip/CLR round-trip then successful export','evidence':'remote/failed_extra_ADT01; remote/extra_ADT_repair.json; remote/extra_ADT_exit.json'},
  {'stage':'marker coverage table','issue':'missing source/gene combinations needed explicit missing rows','repair':'complete marker contract x five-source grid; original draft preserved','evidence':'marker_coverage_draft01.csv; delivery_QA.json'},
  {'stage':'report supplemental RNA summary','issue':"SyntaxError: '(' was never closed in deliver.py line 60, before any execution",'repair':'split grouped aggregation and join into separate statements; successful rendering and QA','evidence':'delivery_QA.json'}
 ],
 'interpretation':'Candidate name recovery and CD4/CD8 boundary issues are observed; causal contribution to compact UMAP remains undetermined.',
 'next_step_not_started':'Review mapping candidates and unresolved cell identities before any new method comparison.'
})
paths=[p for folder in [P,T,F,ROOT/'scripts/luo_gene_boundary_audit_v1'] for p in folder.iterdir() if p.is_file()]
paths += [R/'delivery_QA.json',R/'execution_closeout.json']
manifest=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths]
write(R/'delivery_manifest.json',manifest)
assert all((ROOT/v['path']).stat().st_size==v['bytes'] and sha(ROOT/v['path'])==v['sha256'] for v in manifest)
print(json.dumps({'status':'COMPLETE','files_verified':len(manifest),'visual_QA':'PASS','formal_changes':0,'paper_links':'PASS'},ensure_ascii=False))
