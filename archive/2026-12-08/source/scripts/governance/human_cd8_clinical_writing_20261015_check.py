"""Writing-only checks: source hashes, numerical transcription, links, unchanged sections.
No expression, scoring, matching, model, test, or new biological analysis.
"""
from pathlib import Path
import csv, hashlib, json, re
from datetime import datetime, timezone
R=Path(__file__).resolve().parents[2]
O=R/'results/HUMAN_CD8_CLINICAL_WRITING_20261015_v1'
P='HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with (R/p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
old=R/'reports'/f'{P}manuscript_v4g.md'; new=R/'reports'/f'{P}manuscript_v4h.md'
a=old.read_text(encoding='utf-8'); b=new.read_text(encoding='utf-8')
for start,end in [('### An independent carotid CD8 partition','## Methods'),('### GSE253903 input QC','## Discussion')]:
    assert a[a.index(start):a.index(end)]==b[b.index(start):b.index(end)],start
assert a[a.index('## Table 2'):a.index('## Editorial status')]==b[b.index('## Table 2'):b.index('## Table 6')]
cor=rows('results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_statistics.csv')
car=rows('results/tables/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_comparison_results_v1.csv')
cr={x['branch']:x for x in car}
order=['primary_ge5','sensitivity_ge3','primary_without_Sample4','depth_ge5','depth_ge5_same_patients_original','depth_ge3','depth_ge3_same_patients_original']
assert order[1] in cr, list(cr)
table=b[b.index('## Table 6'):b.index('## Editorial status')]
lines=[x for x in table.splitlines() if x.startswith('|')][2:]
assert len(lines)==11
def number(s):return float(s.replace('−','-'))
for line,row in zip(lines,cor+[cr[k] for k in order]):
    fields=line.split('|')
    d=row.get('D_pp',row.get('D'));lo=row.get('CI95_low',row.get('CI_low'));hi=row.get('CI95_high',row.get('CI_high'))
    assert abs(number(fields[3])-float(d))<=.0051,(line,d)
    low,high=fields[4].strip().split(' to ')
    assert abs(number(low)-float(lo))<=.0051 and abs(number(high)-float(hi))<=.0051
    ng=[int(x) for x in re.findall(r'^\s*(\d+)/(\d+)',fields[2])[0]]
    assert ng==[int(row.get('n_ICM',row.get('n_sym'))),int(row.get('n_NICM',row.get('n_asym')))]
    p=row.get('P_exploratory',row.get('P'))
    if p=='NA': assert 'NA; not tested' in fields[5]
    else: assert abs(float(re.match(r'\s*([\d.]+)',fields[5])[1])-float(p))<.00051
man=rows('results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_output_manifest.csv')
man+=json.loads((R/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_acceptance_v1/manifest.json').read_text(encoding='utf-8'))['files']
admin={'PROJECT_CURRENT.md','STATUS.md','AGENTS.md'}
man=[x for x in man if x['path'].replace('\\','/') not in admin]
for x in man:
    p=R/x['path']; assert p.stat().st_size==int(x['bytes']) and sha(p).lower()==x['sha256'].lower(),str(p)
units=rows('results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_unit_evidence.csv')
assert 'sample21' not in {x['unit'] for x in units}
code=(R/'results/GSE314596_sample20_source_recheck_20261010/paper_mergeFiles.Rmd').read_text(encoding='utf-8')
assert 'drop_samples <- c("sample21")' in code and '"sample10"' in code
files=[new,R/'reports'/f'{P}clinical_addendum_v4h.md',R/'reports/HUMAN-CD8-AUTHOR-SAMPLE-EXCLUSION-REVIEW-20261015.md']
links=0
for p in files:
    for link in re.findall(r'\]\(([^)]+)\)',p.read_text(encoding='utf-8')):
        if '://' in link or link.startswith('#'):continue
        assert (p.parent/link).resolve().exists(),(str(p),link)
        links+=1
record={'status':'WRITING_AND_SOURCE_REVIEW_COMPLETE_NO_NEW_ANALYSIS','time':datetime.now(timezone.utc).isoformat(),'table6_rows_checked':len(lines),'source_manifest_entries_hash_verified':len(man),'existing_carotid_results_methods_and_tables2to5_unchanged':True,'local_links_verified':links,'old_v4g_sha256':sha(old),'sample21_not_in_current14':True,'no_new_statistical_tests':True,'administrative_changes':[],'files':[]}
for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
    record['administrative_changes'].append({'path':name,'before_sha256':sha(O/'admin_before'/name),'after_sha256':sha(R/name)})
for p in files+[Path(__file__)]:record['files'].append({'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)})
(O/'writing_check_receipt.json').write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(record,ensure_ascii=False,indent=2))
