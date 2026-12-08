"""Read-only metadata linkage audit. No expression inputs or scientific testing.
Exact fields fixed before running: Age, Sex, Race, HF versus HF etiology, Stent.
Reduced-field matches are diagnostic only, never accepted as five-field joins.
"""
import csv, hashlib, json, re, sys
from pathlib import Path
from datetime import datetime, timezone
from collections import Counter, defaultdict

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/GSE314596_26sample_clinical_recheck_20261010'
TABLES=ROOT/'results/tables'
PREFIX='GSE314596_26sample_clinical_recheck_20261010'
SOURCES={
 'author_code':ROOT/'results/GSE314596_sample20_source_recheck_20261010/initial_global_annotate.Rmd',
 'author_merge':ROOT/'results/GSE314596_sample20_source_recheck_20261010/initial_mergeFiles.Rmd',
 'clinical':ROOT/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv',
 'object_summary':TABLES/'GSE314596_sample_metadata_summary.csv',
 'old_crosswalk':ROOT/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/tables/sample_clinical_crosswalk.csv',
 'b0_coverage':TABLES/'atlas_CD8_B0_distribution01_sample_coverage.csv',
 'reviewed_samples':TABLES/'atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv',
 'project_current':ROOT/'PROJECT_CURRENT.md', 'historical_status':ROOT/'STATUS.md',
}
FIELDS=['Age','Sex','Race','HF','Disease','Stent']
JOIN=['Age','Sex','Race','HF','Stent']
def digest(p, algorithm='sha256'): return hashlib.new(algorithm,p.read_bytes()).hexdigest()
def readcsv(p,skip=0):
 with p.open(encoding='utf-8-sig',newline='') as f:
  for _ in range(skip): next(f)
  return list(csv.DictReader(f))
def norm(v): return str(v).strip()
def save(name,rows):
 assert rows, name
 p=TABLES/f'{PREFIX}_{name}.csv'
 if p.exists(): raise RuntimeError(f'No overwrite: {p}')
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 return p
def main():
 OUT.mkdir(exist_ok=True)
 before={k:{'path':str(p),'bytes':p.stat().st_size,'sha256':digest(p)} for k,p in SOURCES.items()}
 assert digest(SOURCES['author_code'],'md5')=='f89978f0bdf475aa7c8176fbff95c09c'
 assert digest(SOURCES['author_merge'],'md5')=='97e859b6624a1828ed15409759feb7a6'
 assert digest(SOURCES['clinical'])=='e92e83f7256ab10e4f179107edbdf3cff3f1d1403c47ff387ce99e9348b55251'
 code=SOURCES['author_code'].read_text(encoding='utf-8-sig')
 author=defaultdict(dict); locations={}
 # Do not span earlier unrelated annotation functions while seeking metadata blocks.
 blocks=list(re.finditer(r'fun <- function\(x\) \{(?P<body>(?:(?!fun <- function).)*?)\}\s*cor\$(?P<field>Age|Sex|Race|HF|Disease|Stent) <- mapply\(fun, cor\$sampleID\)',code,re.S))
 assert len(blocks)==6
 for b in blocks:
  field=b['field']
  for m in re.finditer(r'x == "([^"]+)"\)\s*\{\s*"?([^"\}\s]+)"?\s*\}',b['body']):
   sid,value=m.groups();assert field not in author[sid]
   author[sid][field]=value
   locations[sid,field]=code.count('\n',0,b.start('body')+m.start())+1
 assert all(set(v)==set(FIELDS) for v in author.values())
 local=readcsv(SOURCES['object_summary']); assert len(local)==26
 clinical=readcsv(SOURCES['clinical'],1);assert len(clinical)==28 and len(clinical[0])==34
 assert len({r['Label'] for r in clinical})==28
 clinical_values={r['Label']:{'Age':norm(r['Age']),'Sex':norm(r['Sex']),'Race':norm(r['Race']),'HF':norm(r['HF etiology']),'Stent':norm(r['Stent'])} for r in clinical}
 b0=[r for r in readcsv(SOURCES['b0_coverage']) if r['dataset']=='GSE314596']
 assert len(b0)==26
 b0={r['working_or_sample_unit'].removeprefix('GSE314596_'):r for r in b0}
 old={r['object_working_ID_raw']:r for r in readcsv(SOURCES['old_crosswalk'])}
 reviewed=[r for r in readcsv(SOURCES['reviewed_samples']) if r['dataset']=='GSE314596']
 assert {r['sampleID'] for r in local}==set(b0)==set(old)
 assert sum(int(r['total_CD8']) for r in b0.values())==13330
 assert sum(int(r['candidate_n']) for r in b0.values())==121
 assert sum(int(r['n_cd8']) for r in reviewed)==13330
 assert sum(int(r['n_candidate127']) for r in reviewed)==121
 fieldrows=[];rows=[];diagnostics=[]
 for r in local:
  sid=r['sampleID'];a=author[sid]
  for field in FIELDS:
   fieldrows.append({'sampleID':sid,'field':field,'author_value':a[field],'object_export_value':norm(r[field]),'equal':a[field]==norm(r[field]),'author_line':locations[sid,field]})
  def matches(keys): return [label for label,c in clinical_values.items() if all(a[k]==c[k] for k in keys)]
  m3=matches(JOIN[:3]);m4=matches(JOIN[:4]);m5=matches(JOIN);m_nohf=matches(['Age','Sex','Race','Stent'])
  if len(m5)==1: status='UNIQUE_COMPOSITE_MATCH_PROVISIONAL'
  elif len(m5)>1: status='AMBIGUOUS_MULTIPLE_EXACT_MATCHES'
  elif m3: status='FIELD_CONFLICT_WITH_DEMOGRAPHIC_CANDIDATE'
  else: status='NO_MATCH'
  for label in m3:
   cv=clinical_values[label]
   diagnostics.append({'sampleID':sid,'possible_Label':label,'demographic_equal':True,'HF_author':a['HF'],'HF_clinical':cv['HF'],'Stent_author':a['Stent'],'Stent_clinical':cv['Stent'],'conflicting_fields':'|'.join(k for k in JOIN if a[k]!=cv[k]),'exact_five_fields':label in m5,'not_accepted_by_reduced_field_match':True})
  b=b0[sid]
  assert int(b['total_CD8'])==int(old[sid]['n_CD8'])
  rows.append({'sampleID':sid,**{'author_'+k:a[k] for k in FIELDS},'three_field_labels':'|'.join(m3),'four_field_labels':'|'.join(m4),'five_field_labels':'|'.join(m5),'five_field_n':len(m5),'without_HF_labels_diagnostic_only':'|'.join(m_nohf),'provisional_clinical_Label':m5[0] if len(m5)==1 else 'NA','link_class':status,'direct_ID_bridge':'NOT_FOUND_IN_REVIEWED_SOURCES','patient_independence':'NOT_SEPARATELY_CERTIFIED','n_CD8':int(b['total_CD8']),'n_candidate127':int(b['candidate_n']),'n_supporting473':int(b['supporting_n']),'GEX_GSM':old[sid]['GEO_GEX_raw'],'ADT_GSM':old[sid]['GEO_ADT_raw'],'source_GEO_status':old[sid]['GEO_match_status'],'sample_lesion_grade':'NA','clinical_tests_performed':False})
 assert all(r['equal'] for r in fieldrows)
 unique=[r for r in rows if r['link_class']=='UNIQUE_COMPOSITE_MATCH_PROVISIONAL']
 assert len({r['provisional_clinical_Label'] for r in unique})==len(unique)
 # Clinical-row reverse audit; no forced global assignment/elimination.
 reverse=[]
 for c in clinical:
  label=c['Label']; hits=[r['sampleID'] for r in rows if label in r['five_field_labels'].split('|')]
  near=[r['sampleID'] for r in rows if label in r['three_field_labels'].split('|')]
  extra=[sid for sid,a in author.items() if sid not in b0 and all(a[k]==clinical_values[label][k] for k in JOIN)]
  reverse.append({'clinical_Label':label,'exact_five_field_object_samples':'|'.join(hits),'demographic_possible_object_samples':'|'.join(near),'author_samples_outside_frozen26_exact_match':'|'.join(extra),'HF_etiology':c['HF etiology'],'Txp_LVAD':c['Txp/LVAD'],'Stent':c['Stent'],'independence_not_inferred_from_label_count':True})
 groups=[]
 for population,pop in [('all_frozen26_author_fields',rows),('unique_five_field_subset_provisional',unique)]:
  for field in ['HF','Disease','Stent']:
   for value in sorted({r['author_'+field] for r in pop}):
    rr=[r for r in pop if r['author_'+field]==value]
    groups.append({'population':population,'author_field':field,'value':value,'working_samples':len(rr),'samples':'|'.join(r['sampleID'] for r in rr),'n_CD8':sum(r['n_CD8'] for r in rr),'n_candidate127':sum(r['n_candidate127'] for r in rr),'n_supporting473':sum(r['n_supporting473'] for r in rr),'sample_independence_certified':False,'group_test_run':False})
 paths=[save('crosswalk',rows),save('author_object_fields',fieldrows),save('conflict_diagnostics',diagnostics),save('clinical_reverse',reverse),save('group_readiness',groups)]
 checks=[{'check':'clinical_28x34','observed':'28x34','status':'PASS'}, {'check':'author_object_156_fields_equal','observed':len(fieldrows),'status':'PASS'}, {'check':'frozen_sample_keys','observed':26,'status':'PASS'}, {'check':'CD8_and_candidate_closure','observed':'13330 / 121','status':'PASS'}, {'check':'unique_match_reverse_collision','observed':0,'status':'PASS'}, {'check':'author_files_Zenodo_MD5','observed':2,'status':'PASS'}]
 for k,p in SOURCES.items():
  now=digest(p);checks.append({'check':'input_unchanged_'+k,'observed':now,'status':'PASS' if now==before[k]['sha256'] else 'FAIL'})
 assert all(c['status']=='PASS' for c in checks)
 paths.append(save('checks',checks))
 (OUT/'input_integrity.json').write_text(json.dumps(before,ensure_ascii=False,indent=2),encoding='utf-8')
 summary={'timestamp_utc':datetime.now(timezone.utc).isoformat(),'classification':dict(Counter(r['link_class'] for r in rows)),'n_author_sample_keys':len(author),'n_object_sample_keys':26,'n_unique_composite':len(unique),'unique_subset_CD8':sum(r['n_CD8'] for r in unique),'unique_subset_candidate':sum(r['n_candidate127'] for r in unique),'no_expression_read':True,'no_network':True,'no_frozen_edits':True,'no_scientific_tests':True,'outputs':[str(p) for p in paths]}
 (OUT/'execution_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
 print(json.dumps(summary,ensure_ascii=False,indent=2))
 print('\n'.join(f"{r['sampleID']:9} {r['link_class']:48} {r['five_field_labels']:20} near={r['three_field_labels']} CD8={r['n_CD8']} candidate={r['n_candidate127']}" for r in rows))
if __name__=='__main__': main()
