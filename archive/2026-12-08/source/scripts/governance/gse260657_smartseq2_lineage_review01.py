"""Materialize blinded evidence cards; never automatically classify lineage.

Allowed source: previous 42-gene extraction and frozen calls. No downloads,
whole transcriptome, HLA outcome, state reclassification, or clinical test.
"""
from pathlib import Path
import json, csv, sys, math, hashlib, datetime, shutil, platform, bisect
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
OUT = ROOT/'results/HUMAN_GSE260657_SMARTSEQ2_LINEAGE_ENTRY_REVISION_01_v1'
DESIGN = ROOT/'reports/tasks/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_design_v1.md'
DESIGN_SHA = 'bcd567feffbf52dc2664b14700a42223dfb277c73a247a7eff98069f554ceb03'
GROUPS = {
 'T':['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2'],
 'CD8_CD4':['CD8A','CD8B','CD4'], 'GD':['TRDC','TRGC1','TRGC2'],
 'NK':['NKG7','KLRD1','FCGR3A','TYROBP'],
 'MYELOID':['LST1','LYZ','CD68','S100A8','S100A9'],
 'B':['MS4A1','CD79A'], 'EC':['PECAM1','VWF'], 'MURAL':['ACTA2','RGS5']}
GENES = [g for gs in GROUPS.values() for g in gs]
LABELS = ['PANEL_SUPPORTED_PROVISIONAL','LINEAGE_BOUNDARY','NOT_SUPPORTED_BY_PANEL','HOLD']
STATE_NAMES = ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
def record(p):
 p=Path(p); return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)}
def load(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,obj):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: json.dump(obj,f,ensure_ascii=False,indent=2); f.write('\n')
def textfile(p,s):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: f.write(s)
def table(p,rows,fields=None):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0])); w.writeheader(); w.writerows(rows)
def log(event,**kw):
 OUT.mkdir(parents=True,exist_ok=True)
 with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps({'time':now(),'event':event,**kw},ensure_ascii=False)+'\n')
def target(c): return c['CD8B_support'] is True or c['CD8A_only_support'] is True
def consensus(a,b):
 assert a in LABELS and b in LABELS
 return a if a==b else 'HOLD'
def pct(vals,x):
 if x is None: return None
 return 100*(bisect.bisect_left(vals,x)+bisect.bisect_right(vals,x))/(2*len(vals))
def quant(vals,q):
 if not vals: return None
 p=(len(vals)-1)*q; i=int(p); return vals[i]+(p-i)*(vals[min(i+1,len(vals)-1)]-vals[i])
def blinded(c,values,distributions):
 return {'review_id':c['review_id'],'cell':c['cell'],'plate':c['plate'],'well':c['well'],
  'route':'CD8B' if c['CD8B_support'] else 'CD8A_only',
  'old_boundary_flags':c['boundary_flags'],
  'genes':{g:{'reads':values[g], 'log1p':None if values[g] is None else math.log1p(values[g]),
    'same_plate_midrank_percentile':pct(distributions[g],values[g])} for g in GENES}}

def preflight():
 checks=[]
 def check(k,v):
  assert v,k; checks.append({'check':k,'pass':True})
 check('design_hash',sha(DESIGN)==DESIGN_SHA)
 check('27_unique_lineage_genes',len(GENES)==len(set(GENES))==27)
 check('no_outcome_or_state_gene',not any(g.startswith('HLA') or g in ['CD74','TCF7','LEF1','PRF1','GZMB'] for g in GENES))
 d={g:[0,0,10,100] for g in GENES}; vals={g:0 for g in GENES}; vals['CD8B']=None
 c={'review_id':'R0001','cell':'Plate_TEST_A01','plate':'TEST','well':'A01','CD8B_support':True,
  'boundary_flags':{'myeloid':True},'patient':'HIDDEN','symptom':'HIDDEN','state_screen':'HIDDEN'}
 b=blinded(c,vals,d)
 check('NA_not_zero',b['genes']['CD8B']['reads'] is None)
 check('clinical_and_state_fields_blinded','HIDDEN' not in json.dumps(b))
 check('fixed_gene_order',list(b['genes'])==GENES)
 check('midrank_ties',pct([0,0,10,100],0)==25)
 check('percentiles_are_descriptors_only',set(b)=={'review_id','cell','plate','well','route','old_boundary_flags','genes'})
 check('old_true_target',target({'CD8B_support':True,'CD8A_only_support':False}))
 check('outside_not_target',not target({'CD8B_support':False,'CD8A_only_support':False}))
 check('missing_not_target',not target({'CD8B_support':None,'CD8A_only_support':None}))
 check('agreed_label_preserved',consensus(LABELS[0],LABELS[0])==LABELS[0])
 check('review_disagreement_HOLD',consensus(LABELS[0],LABELS[1])=='HOLD')
 check('finite_log1p',math.isfinite(math.log1p(0)))
 check('quantile_reporting',quant([0,2,10],.5)==2)
 # x mode is used throughout; verify existing-output refusal synthetically.
 OUT.mkdir(parents=True,exist_ok=True)
 p=OUT/'synthetic_sentinel.txt'; textfile(p,'synthetic; no scientific input')
 try: textfile(p,'overwrite')
 except FileExistsError: check('no_overwrite',True)
 else: raise AssertionError('overwrite permitted')
 save(OUT/'synthetic_preflight.json',{'time':now(),'python':sys.version,'platform':platform.platform(),'checks':checks,'n':len(checks),'scientific_panel_read':False})
 save(OUT/'execution_freeze.json',{'time':now(),'design':record(DESIGN),'script':record(__file__),
   'authorization':'User authorized execution of frozen qualitative review; no HLA or symptom statistics',
   'local_workers':1,'internal_threads':1,'memory_budget_GB':1,'reviewer_mode':'two independent qualitative reviews, disagreement HOLD',
   'automatic_classifier':False,'cutoff_search':False})
 log('preflight_pass',n=len(checks)); print('PREFLIGHT PASS',len(checks))

def validate_code():
 f=load(OUT/'execution_freeze.json')
 current=load(OUT/'implementation_receipt_v1a.json') if (OUT/'implementation_receipt_v1a.json').exists() else f
 assert record(DESIGN)==f['design'] and record(__file__)==current['script']
def validate_inputs():
 for r in load(OUT/'protected_before.json'): assert record(ROOT/r['path'])==r,('input drift',r['path'])

def prepare():
 validate_code()
 assert not (OUT/'review_materials').exists(),'prepared output already exists'
 oldmanifest={r['path']:r for r in load(BASE/'output_manifest.json')}
 inputs=sorted(BASE.glob('panel_values/*.json'))+sorted(BASE.glob('cell_calls/*.json'))
 inputs += [BASE/'matrix_source_cell_bridge.json',BASE/'panel_mapping_v1c.json',BASE/'patient_coverage.json']
 for p in inputs:
  r=record(p); assert oldmanifest[r['path']]==r,('old artifact hash mismatch',r['path'])
 inputs += [BASE/'output_manifest.json',DESIGN,ROOT/'STATUS.md',ROOT/'reports/HUMAN-GSE260657-MINIMAL-CD8-COVERAGE-PREFLIGHT-01_completion_v1.md',
   ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4g.md']
 save(OUT/'protected_before.json',[record(p) for p in inputs])
 shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md')
 save(OUT/'input_authority_receipt.json',{'old_used_artifacts_verified':33,'admin_exception':'Historical PROJECT_CURRENT hash is not a scientific-input hash; current administrative file snapshotted separately','time':now()})
 allcells=[]; vals={}; old=[]; byplate=defaultdict(lambda: {g:[] for g in GENES})
 for p in sorted(BASE.glob('panel_values/*.json')):
  v=load(p); calls=load(BASE/'cell_calls'/p.name)
  assert [c['cell'] for c in calls]==v['cells']
  assert set(GENES)<=set(v['gene_rows']) and len(v['numeric_genes'])==42
  for i,c in enumerate(calls):
   key=(c['gsm'],c['cell']); assert key not in vals
   d={g:v['gene_rows'][g][i] for g in GENES}
   assert all(x is None or (math.isfinite(x) and x>=0) for x in d.values())
   vals[key]=d; allcells.append(c)
   for g in GENES:
    if d[g] is not None: byplate[c['plate']][g].append(d[g])
   if target(c): old.append(dict(c))
 old.sort(key=lambda c:(c['plate'],c['well'],c['gsm'],c['cell']))
 assert len(allcells)==7690 and len(old)==456
 for i,c in enumerate(old,1): c['review_id']=f'R{i:04d}'
 for d in byplate.values():
  for g in GENES: d[g].sort()
 # Administrative join withheld from reviewers until reviews committed.
 save(OUT/'private_join_do_not_review.json',old)
 contexts=[]; cards=[]; material=OUT/'review_materials'; material.mkdir()
 for plate,d in sorted(byplate.items()):
  cs=[c for c in old if c['plate']==plate]
  if not cs: continue
  lines=[f'# Plate {plate}: {len(cs)} review cells; {len(d[GENES[0]])} published wells',
   'All genes: same-plate context only; no known negative controls. Quantiles/ranks are descriptors, NOT thresholds.',
   'Zero = not detected; NA = missing. No state/clinical fields. No cross-gene raw-count ratios.',
   '', '|Gene|nonzero/all|all p50|all p90|positive p25|positive p50|positive p90|max|', '|---|---|---|---|---|---|---|---|']
  for g in GENES:
   a=d[g]; pos=[x for x in a if x>0]
   r={'plate':plate,'gene':g,'n':len(a),'n_positive':len(pos),'p50':quant(a,.5),'p90':quant(a,.9),
    'positive_p25':quant(pos,.25),'positive_p50':quant(pos,.5),'positive_p90':quant(pos,.9),'max':max(a) if a else None}
   contexts.append(r)
   fmt=lambda x:'NA' if x is None else f'{x:g}'
   lines.append('|'+ '|'.join([g,f'{len(pos)}/{len(a)}']+[fmt(r[k]) for k in ['p50','p90','positive_p25','positive_p50','positive_p90','max']])+'|')
  lines+=['','## Cell-by-cell evidence','Numbers are raw read counts with same-gene, same-plate midrank percentile in parentheses. Percentile ranks are not lineage scores.']
  for c in cs:
   b=blinded(c,vals[(c['gsm'],c['cell'])],d); cards.append(b)
   flags=','.join(k for k,v in c['boundary_flags'].items() if v is True)
   lines += ['',f"### {c['review_id']} | {c['cell']} | {b['route']} | old flags={flags}"]
   for k,gs in GROUPS.items():
    toks=[]
    for g in gs:
     e=b['genes'][g]; x=e['reads']; rank=e['same_plate_midrank_percentile']
     toks.append(f'{g}=NA' if x is None else f'{g}={x:g}({rank:.0f})')
    lines.append(k+': '+' '.join(toks))
  textfile(material/f'plate_{plate}.md','\n'.join(lines)+'\n')
  save(material/f'plate_{plate}_distributions.json',d)
 save(material/'cards.json',cards)
 table(material/'same_gene_plate_context.csv',contexts)
 save(material/'index.json',{'design':DESIGN.name,'genes':GENES,'cells':456,'plate_files':[p.name for p in sorted(material.glob('plate_*.md'))],
  'allowed_labels':LABELS,'review_schema':['review_id','label','t_evidence','alternative_evidence','context_evidence','reason'],
  'blinding':'No patient, clinical group, state labels, HLA expression or outcome fields; technical plate/cell retained',
  'caution':'No automatic quantile/cutoff classifier; qualitative per-cell evidence required. Do not inspect private join or the other reviewer decisions.'})
 log('blinded_materials_ready',n_cards=len(cards),n_plate_files=len(list(material.glob('plate_*.md'))),n_context_genes=27)
 validate_inputs(); print('MATERIALS READY',len(cards),len(list(material.glob('plate_*.md'))))

def read_review(name,expected):
 rows=load(OUT/'reviews'/f'{name}.json')
 assert isinstance(rows,list) and len(rows)==len(expected)
 assert len({r['review_id'] for r in rows})==len(rows)
 assert {r['review_id'] for r in rows}==set(expected)
 for r in rows:
  assert r['label'] in LABELS
  for k in ['t_evidence','alternative_evidence','context_evidence','reason']: assert isinstance(r[k],str) and r[k].strip(),(r['review_id'],k)
 return {r['review_id']:r for r in rows}

def finalize():
 validate_code(); validate_inputs()
 for r in load(OUT/'review_materials_manifest.json'): assert record(ROOT/r['path'])==r,('review material drift',r['path'])
 old=load(OUT/'private_join_do_not_review.json'); expected={r['review_id'] for r in old}
 a=read_review('reviewer_A',expected); b=read_review('reviewer_B',expected)
 # Freeze each independent decision file before unblinding or aggregation.
 save(OUT/'review_commit_manifest.json',[record(OUT/'reviews'/f'{x}.json') for x in ['reviewer_A','reviewer_B']])
 rows=[]
 for c in old:
  rid=c['review_id']; x=a[rid]; y=b[rid]; label=consensus(x['label'],y['label'])
  rows.append({'review_id':rid,'gsm':c['gsm'],'patient':c['patient'],'cell':c['cell'],'plate':c['plate'],
   'old_CD8B_support':c['CD8B_support'],'old_CD8A_only_support':c['CD8A_only_support'],
   'old_CD8_screen_eligible':c['CD8_screen_eligible'],'old_state_screen':c['state_screen'],
   'old_boundary_flags':json.dumps(c['boundary_flags'],sort_keys=True),
   'reviewer_A':x['label'],'reviewer_B':y['label'],'new_review_label':label,'review_agreement':x['label']==y['label'],
   'A_T_evidence':x['t_evidence'],'A_alternative_evidence':x['alternative_evidence'],'A_context':x['context_evidence'],'A_reason':x['reason'],
   'B_T_evidence':y['t_evidence'],'B_alternative_evidence':y['alternative_evidence'],'B_context':y['context_evidence'],'B_reason':y['reason']})
 table(OUT/'cell_lineage_review.csv',rows); save(OUT/'cell_lineage_review.json',rows)
 disag=[r for r in rows if not r['review_agreement']]
 table(OUT/'review_disagreements.csv',disag,fields=list(rows[0]))
 # All 15 patient keys from old coverage, never use clinical group for calculations.
 pold=load(BASE/'patient_coverage.json')
 if isinstance(pold,dict): raise AssertionError('inspect old patient coverage schema before finalizing')
 patients=sorted({c['patient'] for c in pold})
 patient_rows=[]
 for p in patients:
  rs=[r for r in rows if r['patient']==p]; keep=[r for r in rs if r['new_review_label']==LABELS[0]]
  n=Counter(r['new_review_label'] for r in rs); st=Counter(r['old_state_screen'] for r in keep)
  ks=[r for r in keep if r['old_CD8B_support']]; bst=Counter(r['old_state_screen'] for r in ks)
  pr={'patient':p,'old_preboundary_review_n':len(rs),'provisional_CD8':len(keep),'CD8B_supported':len(ks),'CD8A_only_supported':len(keep)-len(ks),
   'lineage_boundary':n[LABELS[1]],'not_supported':n[LABELS[2]],'hold':n[LABELS[3]],'disagreement_n':sum(not r['review_agreement'] for r in rs)}
  for s in STATE_NAMES: pr[s]=st[s]; pr['CD8B_'+s]=bst[s]
  for th in [3,5]:
   pr[f'both_states_ge{th}']=st['MEMORY_ONLY']>=th and st['CYTOTOXIC_ONLY']>=th
   pr[f'CD8B_both_states_ge{th}']=bst['MEMORY_ONLY']>=th and bst['CYTOTOXIC_ONLY']>=th
  patient_rows.append(pr)
 table(OUT/'patient_coverage.csv',patient_rows); save(OUT/'patient_coverage.json',patient_rows)
 totals=Counter(r['new_review_label'] for r in rows); states=Counter(r['old_state_screen'] for r in rows if r['new_review_label']==LABELS[0])
 summary={'n_reviewed':456,'label_counts':dict(totals),'agreement_n':456-len(disag),'disagreement_n':len(disag),
  'provisional_patients':sum(r['provisional_CD8']>0 for r in patient_rows),
  'CD8B_supported_cells':sum(r['CD8B_supported'] for r in patient_rows),'CD8B_patients':sum(r['CD8B_supported']>0 for r in patient_rows),
  'old_states_in_provisional':dict(states),'both_states_ge3_patients':[r['patient'] for r in patient_rows if r['both_states_ge3']],
  'both_states_ge5_patients':[r['patient'] for r in patient_rows if r['both_states_ge5']],
  'status':'QUALITATIVE LINEAGE REVIEW COMPLETE / PROVISIONAL EVIDENCE ONLY / NO CLINICAL TEST / STOPPED',
  'reviewers_are_models_not_human_experts':True,'calibrated_automatic_classifier':False,'symptom_fields_used_in_analysis':False}
 save(OUT/'summary.json',summary)
 after=[dict(record(ROOT/r['path']),same=record(ROOT/r['path'])==r) for r in load(OUT/'protected_before.json')]
 save(OUT/'protected_after.json',after); assert all(r['same'] for r in after)
 log('review_finalized',counts=dict(totals),disagreement=len(disag)); print(json.dumps(summary,ensure_ascii=False,indent=2))

def seal():
 validate_inputs()
 for name in ['review_materials_manifest.json','review_commit_manifest.json']:
  for r in load(OUT/name): assert record(ROOT/r['path'])==r,('review provenance drift',r['path'])
 artifacts=[record(p) for p in sorted(OUT.rglob('*')) if p.is_file() and p.name not in ['output_manifest.json','execution.jsonl','execution.jsonl.sealed']]
 artifacts += [record(__file__),record(DESIGN)]
 report=ROOT/'reports/HUMAN-GSE260657-SMARTSEQ2-LINEAGE-ENTRY-REVISION-01_completion_v1.md'
 if report.exists(): artifacts.append(record(report))
 log('sealed',artifacts_without_logs=len(artifacts),no_downstream=True)
 shutil.copy2(OUT/'execution.jsonl',OUT/'execution.jsonl.sealed')
 artifacts += [record(OUT/'execution.jsonl'),record(OUT/'execution.jsonl.sealed')]
 save(OUT/'output_manifest.json',artifacts)
 assert all(record(ROOT/r['path'])==r for r in artifacts)
 print('SEALED',len(artifacts),'artifacts')

def lock_materials():
 # Technical provenance amendment only; do not regenerate evidence or classify.
 validate_inputs()
 assert sha(DESIGN)==DESIGN_SHA
 files=[OUT/'private_join_do_not_review.json']+[p for p in sorted((OUT/'review_materials').rglob('*')) if p.is_file()]
 save(OUT/'review_materials_manifest.json',[record(p) for p in files])
 save(OUT/'implementation_receipt_v1a.json',{'time':now(),'script':record(__file__),
  'previous_script':load(OUT/'execution_freeze.json')['script'],
  'reason':'Code QA: explicitly lock derived cards and private join before independent review; verify again at finalize/seal',
  'scientific_rules_changed':False,'evidence_regenerated':False})
 log('derived_materials_locked',files=len(files),technical_provenance_amendment=True)
 print('LOCKED',len(files))

if __name__=='__main__':
 try: {'preflight':preflight,'prepare':prepare,'lock-materials':lock_materials,'finalize':finalize,'seal':seal}[sys.argv[1]]()
 except Exception as e:
  log('error',stage=sys.argv[1] if len(sys.argv)>1 else None,error=repr(e)); raise
