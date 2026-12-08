"""Writing-only transcription and integrity checks; no expression/statistical analysis."""
import json,csv,hashlib,re
from pathlib import Path
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
old=R/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4f.md'
new=R/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4g.md'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(old)=='8c9159c0035db8e2d84e7bc205272e3d8802b2ae93bf5dad696ccf7f56c75d61'
a=old.read_text(encoding='utf-8');b=new.read_text(encoding='utf-8')
with (R/'results/tables/HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01_v1_output_manifest.csv').open(encoding='utf-8-sig') as f:mr=list(csv.DictReader(f))
assert all((R/x['path']).stat().st_size==int(x['bytes']) and sha(R/x['path'])==x['sha256'] for x in mr)
with (R/'results/tables/HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01_v1_source_evidence.csv').open(encoding='utf-8-sig') as f:s=list(csv.DictReader(f))
expected=[('GSE198750','0',271,116,60),('GSE198750','8',129,86,41),('GSE314596','0',2292,1407,1075),('GSE314596','8',401,339,280)]
for ds,state,n,m,t in expected:
    row=next(x for x in s if x['scope']=='ORIGINAL_ALL' and x['dataset']==ds and x['state']==state)
    assert tuple(int(row[k]) for k in ['n','HLA_multi','HLA_multi_t_cd8_supported'])==(n,m,t)
    assert '|'+format(n,',')+'|'+format(m,',')+'|' in b
assert '−15.10' in b and '+3.18' in b and 'Five negative units each contained only one retained pair' in b
assert 'That question remains untested for this broad-state contrast' not in b
# Preserve all non-HLA main-result content, and the original Table 4 numerical rows.
for start,end in [('### An independent carotid CD8 partition','## Methods'),('### GSE253903 input QC','## Discussion')]:
    assert a[a.index(start):a.index(end)]==b[b.index(start):b.index(end)]
def table4(s):return [x for x in s[s.index('## Table 4'):].splitlines() if x.startswith('|')][:10]
assert table4(a)==table4(b)
oldsec=a[a.index('### HLA-II genes'):a.index('### An independent carotid')]
newsec=b[b.index('### HLA-II signals'):b.index('### An independent carotid')]
paths=[new,R/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_coronary_addendum_v4g.md',R/'reports/HUMAN-CD8-CURRENT-RESULTS-AND-LITERATURE-POSITION-20261015.md']
local_links=[]
for p in paths:
    for dest in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
        if '://' in dest or dest.startswith('#'):continue
        target=(p.parent/dest).resolve();assert target.exists(),str(target);local_links.append(str(target))
receipt={'status':'WRITING_COMPLETE_NO_NEW_ANALYSIS','checked_at':datetime.now(timezone.utc).isoformat(),'source_manifest_entries_verified':len(mr),'old_v4f_preserved_sha256':sha(old),'non_hla_results_and_methods_unchanged':True,'table4_numerical_rows_unchanged':True,'hla_results_word_count_before':len(oldsec.split()),'hla_results_word_count_after':len(newsec.split()),'new_local_links_checked':len(local_links),'files':[{'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths],'literature_scope':'Targeted primary-source search; not systematic novelty certification','no_new_scores_models_or_clinical_tests':True}
out=R/'results/HUMAN_CD8_HLAII_WRITING_20261015_receipt.json';assert not out.exists();out.write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
