"""Writing QA only: transcribed values, local links, unchanged outputs and text diff."""
from pathlib import Path
import csv, hashlib, json, re, difflib
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CORONARY_HLAII_WRITING_20261014'
TASK='HUMAN-CORONARY-HLAII-WRITING-20261014'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
protected={
 'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4e.md':'7a1918c9fadb0a4ab894e12bf7ba65b666ec6b85dfc7c64a2042cae74029381a',
 'reports/HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_completion_v1.md':'129533d1bd47a3374e6e2816da238f83df6daa4af49fe34133bc8ed8bebba593',
 'results/tables/HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_output_manifest.csv':'f22ffec8339558f30f74daF5d9a7497cfb9ff37112312486e15a1d9eefbe90fb'.lower(),
}
assert not (RUN/'writing_receipt.json').exists(), 'Already closed; inspect before rerunning.'
for name,d in protected.items():assert sha(ROOT/name)==d,name
prior=read(ROOT/'results/tables/HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_output_manifest.csv')
for r in prior:
    p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['path']
old=ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4e.md'
new=ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4f.md'
extra=ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_coronary_addendum_v4f.md'
a=old.read_text(encoding='utf-8');b=new.read_text(encoding='utf-8')
for begin,end in [('### An independent carotid CD8 partition','## Methods'),('### GSE253903 input QC','## Discussion'),('## Table 2 |','## Table 3 |')]:
    assert a.split(begin,1)[1].split(end,1)[0]==b.split(begin,1)[1].split(end,1)[0],begin
assert a.split('## Table 3 |',1)[1].split('## Editorial status',1)[0]==b.split('## Table 3 |',1)[1].split('## Table 4 |',1)[0]
assert 'have not undergone an equivalent gene-level' not in b
assert '[CL21]' in b and 'unresolved lineage' in b
gene_rows=read(ROOT/'results/tables/HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_gene_direction_summary.csv')
indexed={(r['dataset'],r['gene']):r for r in gene_rows if r['scope']=='MATCHED_ALL'}
table=b.split('## Table 4 |',1)[1].split('**Legend.**',1)[0]
n=0
for line in table.splitlines():
    cols=line.split('|')[1:-1]
    if not cols or ('GSE198750',cols[0]) not in indexed:continue
    for ds,di,ci in [('GSE198750',1,2),('GSE314596',3,4)]:
        r=indexed[(ds,cols[0])]
        # Formatting comparison only, no new scientific summary.
        expected=f"{100*float(r['mean_detection_delta']):+.2f}".replace('-','−')
        assert cols[di]==expected,(cols[0],ds)
        assert cols[ci]=='/'.join(r[k] for k in ['units_g8_higher','units_g0_higher','units_tied'])
        n+=1
assert n==16
for p in (new,extra):
    for link in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
        if not link.startswith(('https:','http:','#')):assert (p.parent/link).exists(),link
assert sha(ROOT/'STATUS.md')==sha(RUN/'STATUS.md.before')
count=lambda s:len(s.split())
old_sec=a.split('### Coronary IFN differences',1)[1].split('### An independent carotid',1)[0]
new_sec=b.split('### Coronary IFN differences',1)[1].split('### An independent carotid',1)[0]
receipt={'utc':datetime.now(timezone.utc).isoformat(),'status':'WRITING COMPLETE / NO NEW ANALYSIS',
 'prior_scientific_manifest_files_unchanged':len(prior),'protected_files':protected,'table4_source_rows_checked':n,
 'table3_unchanged':True,'carotid_and_external_results_methods_unchanged':True,'local_links_exist':True,
 'coronary_results_word_count':{'before':count(old_sec),'after':count(new_sec),'addition':'two bounded HLA-II paragraphs; all numeric gene detail in Table 4'},
 'PROJECT_CURRENT':{'before':sha(RUN/'PROJECT_CURRENT.md.before'),'after':sha(ROOT/'PROJECT_CURRENT.md')},
 'STATUS_unchanged':True,'expression_read':False,'scientific_computation':False,'new_clinical_analysis':False}
(RUN/'writing_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'writing.diff').write_text('\n'.join(difflib.unified_diff(a.splitlines(),b.splitlines(),fromfile=old.name,tofile=new.name))+'\n',encoding='utf-8')
log=ROOT/'logs'/(TASK+'.log')
assert not log.exists()
log.write_text(receipt['utc']+' WRITING QA PASS; source values transcribed; prior outputs unchanged; no expression read or new analysis; STOPPED\n',encoding='utf-8')
sealed=log.with_name(log.name+'.sealed');assert not sealed.exists();sealed.write_bytes(log.read_bytes())
files=[new,extra,Path(__file__),log,sealed,*RUN.iterdir()]
manifest=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files if p.is_file()]
(RUN/'output_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False))
