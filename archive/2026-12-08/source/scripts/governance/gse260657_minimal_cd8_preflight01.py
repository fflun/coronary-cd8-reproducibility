"""GSE260657: metadata + frozen 42-gene numeric allowlist ONLY; no HLA outcomes."""
from pathlib import Path
import sys, json, hashlib, datetime, urllib.request, urllib.error, ssl, time
import gzip, io, csv, re, math, shutil, platform
from collections import Counter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT/'results/HUMAN_GSE260657_MINIMAL_CD8_COVERAGE_PREFLIGHT_01_v1'
OLD = ROOT/'results/HUMAN_GSE260657_HLADRB1_CONTEXT_READINESS_01_v1'
DESIGN = ROOT/'reports/tasks/HUMAN-GSE260657-MINIMAL-CD8-COVERAGE-PREFLIGHT-01_design_v1.md'
HGNC = ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/hgnc_complete_set.json'
SOFT = ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE260657_metadata.txt'
GROUPS = {
 'T': 'CD3D CD3E CD3G TRAC TRBC1 TRBC2'.split(),
 'CD8_CD4': 'CD8A CD8B CD4'.split(),
 'GD': 'TRDC TRGC1 TRGC2'.split(),
 'NK': 'NKG7 KLRD1 FCGR3A TYROBP'.split(),
 'MYELOID': 'LST1 LYZ CD68 S100A8 S100A9'.split(),
 'B': 'MS4A1 CD79A'.split(), 'EC': 'PECAM1 VWF'.split(), 'MURAL': 'ACTA2 RGS5'.split(),
 'MEMORY': 'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(),
 'CYTO': 'PRF1 GZMB FGFBP2 GNLY'.split(),
 'AUXILIARY': 'GZMK CCL5 GZMH'.split()}
PANEL = sorted({g for gs in GROUPS.values() for g in gs})
assert len(PANEL) == 42 and not any(g.startswith('HLA') or g=='CD74' for g in PANEL)
BOUNDARY_REQUIRED = GROUPS['GD']+GROUPS['MYELOID']+GROUPS['B']+GROUPS['EC']+GROUPS['MURAL']
PRIMARY_REQUIRED = set(GROUPS['T']+['CD8A','CD8B']+BOUNDARY_REQUIRED+GROUPS['MEMORY']+GROUPS['CYTO'])

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for chunk in iter(lambda:f.read(1048576), b''): h.update(chunk)
 return h.hexdigest()
def rec(p):
 p=Path(p); return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)}
def save(p,obj):
 p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f: json.dump(obj,f,ensure_ascii=False,indent=2); f.write('\n')
def read(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def log(event,**kwargs):
 OUT.mkdir(parents=True,exist_ok=True)
 with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps({'time':now(),'event':event,**kwargs},ensure_ascii=False)+'\n')
def patients(): return read(OLD/'patient_source_coverage.json')['patients']
def implementation_files(): return sorted(OUT.glob('implementation_receipt_v1*.json'))
def implementation_tag(): return implementation_files()[-1].stem.replace('implementation_receipt_','') if implementation_files() else 'v1'
def validate_inputs():
 for r in read(OUT/'protected_before.json'): assert rec(ROOT/r['path'])==r, ('protected input drift',r['path'])
 freeze=read(implementation_files()[-1]) if implementation_files() else read(OUT/'execution_freeze.json')
 assert rec(Path(__file__))==freeze['script'], 'implementation not preflight-registered'
def mappings():
 docs=read(HGNC)['response']['docs']; approved={d['symbol']:d for d in docs}
 em={d['ensembl_gene_id']:d['symbol'] for d in docs if d.get('ensembl_gene_id')}
 previous_owners={}
 for d in docs:
  for k in d.get('prev_symbol',[]): previous_owners.setdefault(k,set()).add(d['symbol'])
 m={}; audit=[]
 for g in PANEL:
  d=approved[g]
  previous=[k for k in d.get('prev_symbol',[]) if previous_owners[k]=={g} and (k not in approved or k==g)]
  keys=[g,d.get('ensembl_gene_id')]+previous
  # Release uses SYMBOL-ENSG to disambiguate duplicate symbols. Accept only
  # a compound whose symbol AND stable ID both match the HGNC approved gene.
  if d.get('ensembl_gene_id'): keys.append(g+'-'+d['ensembl_gene_id'])
  for k in filter(None,keys):
   assert k not in m or m[k]==g, (k,g,m.get(k))
   m[k]=g
  audit.append({'symbol':g,'hgnc_id':d['hgnc_id'],'ensembl_gene_id':d.get('ensembl_gene_id'),'accepted_previous_symbols':previous,'ambiguous_previous_symbols_not_used':sorted(set(d.get('prev_symbol',[]))-set(previous))})
 return m,audit,em
def norm(s): return re.sub(r'^(ENSG\d+)\.\d+$',r'\1',s.strip().strip('"'))
def header(line):
 s=line.decode('utf-8-sig').rstrip('\r\n')
 cols=next(csv.reader([s],delimiter='\t')) if '\t' in s else s.split()
 cols=[c.strip('"') for c in cols]
 if cols and cols[0] in ('','gene','gene_id','Gene','Geneid','ID','id'): cols=cols[1:]
 assert cols and len(cols)==len(set(cols)), 'duplicate/empty cell header'
 return cols
def parse(stream,lookup,values=False):
 cells=header(next(stream)); seen=set(); rows={}; routes=[]; ids=[]; prefixes=Counter(); duplicate=[]
 for raw in stream:
  if not raw.strip(): continue
  # Only identifier is decoded for excluded rows. Their numeric payload is never parsed.
  parts=raw.split(None,1); original=parts[0].decode('utf-8').strip('"'); key=norm(original)
  ids.append(original); prefixes['human_ENSG' if key.startswith('ENSG') else 'mouse_ENSMUSG' if key.startswith('ENSMUSG') else 'other']+=1
  if key in seen: duplicate.append(key)
  seen.add(key)
  if key not in lookup: continue
  sym=lookup[key]
  assert sym not in rows, ('Multiple features map to panel gene',sym)
  if values:
   arr=[float(v.strip(b'"')) for v in parts[1].split()]
   assert len(arr)==len(cells),(sym,len(arr),len(cells))
   assert all(math.isfinite(v) and v>=0 for v in arr),('invalid panel number',sym)
   rows[sym]=arr
  else: rows[sym]=None
  routes.append({'raw_feature':original,'normalized_key':key,'symbol':sym})
 return {'cells':cells,'rows':rows,'routes':routes,'feature_ids':ids,'prefix_counts':dict(prefixes),'duplicated_feature_ids':duplicate,'missing':sorted(set(PANEL)-rows.keys())}

def classify(d):
 # Strict required-feature NA, rather than imputing absent genes as cell zeros.
 def n(gs): return None if any(d.get(g) is None for g in gs) else sum(d[g]>0 for g in gs)
 t=n(GROUPS['T']); ab=n(['TRAC','TRBC1','TRBC2']); cd=n(['CD8A','CD8B'])
 t_supported=None if t is None else t>=2
 b_support=None if t is None or ab is None or d.get('CD8B') is None else t>=2 and ab>=1 and d['CD8B']>0
 a_support=None if t is None or ab is None or cd is None else t>=3 and ab>=1 and d['CD8A']>0 and d['CD8B']==0
 gd=None if n(GROUPS['GD']) is None else d['TRDC']>0 and (d['TRGC1']>0 or d['TRGC2']>0)
 flags={'gamma_delta':gd}
 for k in ('MYELOID','B','EC','MURAL'):
  hit=n(GROUPS[k]); flags[k.lower()]=None if hit is None else hit>=2
 known_conflict=any(v is True for v in flags.values())
 all_conflicts_evaluable=all(v is not None for v in flags.values())
 cd8_support=True if b_support is True or a_support is True else False if b_support is False and a_support is False else None
 eligible=False if cd8_support is False or known_conflict else None if cd8_support is None or not all_conflicts_evaluable else True
 mem=n(GROUPS['MEMORY']); anchor=n('TCF7 LEF1 CCR7 SELL IL7R MAL'.split())
 memory=None if mem is None or anchor is None else mem>=2 and anchor>=1
 cy=n(GROUPS['CYTO'])
 cytotoxic=None if cy is None else (d['PRF1']>0 or d['GZMB']>0) and (d['FGFBP2']>0 or d['GNLY']>0)
 state='NOT_EVALUABLE_MISSING_FEATURE' if memory is None or cytotoxic is None else 'MIXED' if memory and cytotoxic else 'MEMORY_ONLY' if memory else 'CYTOTOXIC_ONLY' if cytotoxic else 'STATE_UNRESOLVED'
 return {'T_n_detected':t,'T_supported':t_supported,'alpha_beta_n_detected':ab,
  'CD8B_support':b_support,'CD8A_only_support':a_support,'CD4_detected':None if d.get('CD4') is None else d['CD4']>0,
  'boundary_flags':flags,'any_coherent_conflict':known_conflict,'CD8_screen_eligible':eligible,
  'memory_n_detected':mem,'memory_supported':memory,'cytotoxic_n_detected':cy,'cytotoxic_supported':cytotoxic,
  'state_screen':state,'NK_n_detected':n(GROUPS['NK'])}

def preflight():
 lookup,audit,_=mappings()
 tests=[]
 def check(name,truth): assert truth,name; tests.append({'check':name,'pass':True})
 check('42_unique_allowed_genes',len(PANEL)==42)
 fake=b'gene\tc1\tc2\nCD3D\t1\t0\nHLA-DRB1\tNEVER_PARSE_THIS\tBAD\nCD8B\t2\t3\n'
 p=parse(io.BytesIO(fake),lookup,True)
 check('forbidden_values_not_parsed',set(p['rows'])=={'CD3D','CD8B'})
 check('feature_absence_not_imputed',len(p['missing'])==40)
 z={g:0 for g in PANEL}
 def cell(gs): return classify({**z,**{g:1 for g in gs.split()}})
 a=cell('CD3D CD3E TRAC CD8B IL7R LTB')
 check('memory_cd8',a['CD8_screen_eligible'] and a['state_screen']=='MEMORY_ONLY')
 b=cell('CD3D CD3E TRAC CD8A PRF1 GNLY NKG7 KLRD1')
 check('cyto_cd8a_only_NK_not_exclusion',b['CD8_screen_eligible'] and b['CD8A_only_support'] and b['state_screen']=='CYTOTOXIC_ONLY')
 c=cell('CD3D CD3E TRAC CD8B IL7R LTB GZMB FGFBP2')
 check('mixed_not_forced',c['state_screen']=='MIXED')
 check('single_CD8A_not_CD8',cell('CD8A')['CD8_screen_eligible'] is False)
 check('gd_combination_flag',cell('CD3D CD3E TRAC CD8B TRDC TRGC1')['CD8_screen_eligible'] is False)
 check('single_gd_not_exclude',cell('CD3D CD3E TRAC CD8B TRDC')['CD8_screen_eligible'] is True)
 check('single_CD4_not_exclude',cell('CD3D CD3E TRAC CD8B CD4')['CD8_screen_eligible'] is True)
 check('myeloid_combination_flag',cell('CD3D CD3E TRAC CD8B LYZ LST1')['CD8_screen_eligible'] is False)
 check('missing_is_na',classify({})['CD8_screen_eligible'] is None)
 b_no_a={**z,**{g:1 for g in 'CD3D CD3E TRAC CD8B'.split()},'CD8A':None}
 check('CD8B_not_dependent_on_CD8A_feature',classify(b_no_a)['CD8B_support'] is True and classify(b_no_a)['CD8_screen_eligible'] is True)
 check('auxiliary_absence_not_global_gate',not (set(['CD4','NKG7','GZMK','CCL5','GZMH']) & PRIMARY_REQUIRED))
 check('composite_symbol_and_id_exact',lookup['RGS5-ENSG00000143248']=='RGS5' and 'RGS5-ENSG00000232995' not in lookup)
 check('exact_096_export_spelling',cell_key('Plate_096_A01')==('096s','A01'))
 check('exact_101_export_suffix',cell_key('Plate_20_101s_A02Plate_20_101s_A02_accepted_hits_sorted_rm_dup')==('101s','A02'))
 try: cell_key('Plate_20_101s_A02Plate_20_101s_A03_accepted_hits_sorted_rm_dup')
 except AssertionError: check('inconsistent_repeated_well_rejected',True)
 else: raise AssertionError('inconsistent repeated well accepted')
 for name,payload in [('negative',b'CD3D\t-1\t0\n'),('row_length',b'CD3D\t1\n'),('duplicate',b'CD3D\t1\t0\nCD3D\t1\t0\n')]:
  try: parse(io.BytesIO(b'gene\tc1\tc2\n'+payload),lookup,True)
  except AssertionError: check(name,True)
  else: raise AssertionError(name)
 if (OUT/'execution_freeze.json').exists():
  tag='v1'+chr(ord('a')+len(implementation_files()))
  save(OUT/f'synthetic_preflight_{tag}.json',{'time':now(),'python':sys.version,'platform':platform.platform(),'tests':tests,'scientific_data_read':False})
  save(OUT/f'implementation_receipt_{tag}.json',{'time':now(),'script':rec(Path(__file__)),'design':rec(DESIGN),'scientific_rules_unchanged':True,'scope':'Missingness/feature and exact barcode format adaptation; no expression-result-driven rule changes; prior stages preserved'})
  save(OUT/f'panel_mapping_{tag}.json',{'time':now(),'groups':GROUPS,'markers':audit,'HGNC':rec(HGNC),'compound_route':'SYMBOL-ENSG accepted only with exact approved symbol AND canonical HGNC Ensembl ID'})
  log('pre_value_implementation_repair',n_tests=len(tests),changes=['Ambiguous old CFAG alias excluded for S100A8/9 before first preflight','Missing auxiliary feature does not invalidate primary coverage','CD8B support independent of CD8A feature availability','Species gate before values','Validate frozen inputs and sources before read'])
  print('Implementation preflight PASS',len(tests)); return
 save(OUT/'synthetic_preflight.json',{'time':now(),'python':sys.version,'platform':platform.platform(),'tests':tests,'scientific_data_read':False})
 save(OUT/'panel_mapping_freeze.json',{'time':now(),'groups':GROUPS,'markers':audit,'HGNC':rec(HGNC)})
 protect=[ROOT/'STATUS.md',DESIGN,OLD/'patient_source_coverage.json',ROOT/'reports/HUMAN-GSE260657-HLADRB1-CONTEXT-READINESS-01_completion_v1.md',SOFT,HGNC,ROOT/'reports/tasks/HUMAN-HLADRB1-CLINICAL-STATE-GAP-VALIDATION-01_design_v1.md',ROOT/'reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4g.md']
 save(OUT/'protected_before.json',[rec(p) for p in protect])
 shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md')
 save(OUT/'execution_freeze.json',{'time':now(),'design':rec(DESIGN),'script':rec(Path(__file__)),'preflight':rec(OUT/'synthetic_preflight.json'),'panel':rec(OUT/'panel_mapping_freeze.json'),'workers':1,'threads':1,'memory_budget_GB':1})
 log('preflight_pass',n_tests=len(tests),marker_count=len(PANEL),note='Initial HGNC terminal read required explicit UTF-8; corrected before script/preflight, no scientific values read')
 print('Preflight PASS',len(tests))

def fetch_all():
 assert (OUT/'execution_freeze.json').exists()
 assert not (OUT/'NETWORK_STOP.json').exists(),'prior network STOP requires user recovery'
 urls=re.findall(r'!Sample_supplementary_file_1 = (ftp://[^\r\n]+)',SOFT.read_text(encoding='utf-8-sig'))
 assert len(urls)==15
 for u in urls:
  url=u.replace('ftp://','https://'); dest=OUT/'sources'/url.rsplit('/',1)[1]
  receipt=dest.with_suffix(dest.suffix+'.receipt.json')
  dest.parent.mkdir(parents=True,exist_ok=True)
  if dest.exists():
   assert receipt.exists() and read(receipt)['artifact']==rec(dest),'Incomplete existing source'
   continue
  for attempt in (1,2):
   start=now(); partial=Path(str(dest)+f'.attempt{attempt}.partial')
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'GSE260657 authorized panel coverage preflight'})
    with urllib.request.urlopen(req,timeout=45) as r, partial.open('xb') as f:
     size=0
     while True:
      chunk=r.read(262144)
      if not chunk: break
      size+=len(chunk); assert size<=25_000_000,'per patient source size cap'
      f.write(chunk)
     length=r.headers.get('Content-Length')
     assert not length or size==int(length),'truncated download'
     status=r.status; ctype=r.headers.get('Content-Type')
    with partial.open('rb') as f: assert f.read(2)==b'\x1f\x8b','not gzip source'
    partial.rename(dest)
    info={'start':start,'end':now(),'url':url,'attempt':attempt,'status':status,'content_type':ctype,'artifact':rec(dest)}
    save(receipt,info); log('download_complete',**info); print(dest.name,size,flush=True); break
   except Exception as e:
    detail={'start':start,'end':now(),'url':url,'attempt':attempt,'error':str(e),'partial':str(partial.relative_to(ROOT))}
    log('download_error',**detail)
    permanent=isinstance(e,(AssertionError,ssl.SSLCertVerificationError)) or 'CERTIFICATE_VERIFY_FAILED' in str(e) or isinstance(e,urllib.error.HTTPError) and e.code in (401,403,404)
    if attempt==2 or permanent:
     save(OUT/'NETWORK_STOP.json',detail); raise
    log('retry_wait',seconds=60); time.sleep(60)

def expected_wells():
 text=gzip.decompress((OLD/'sources/raw_filename_SRR.txt.gz').read_bytes()).decode('utf-8-sig')
 rows=csv.DictReader(io.StringIO(text[text.index('Run\t'):]),delimiter='\t'); result={}
 for r in rows:
  gsm=re.match(r'(GSM\d+)_',r['RunName']).group(1)
  plate,well=re.fullmatch(r'Plate_(.+)_([A-P]\d{2})\.fastq\.gz',r['FileList']).groups()
  result.setdefault(gsm,set()).add((plate,well))
 return result

def inspect():
 validate_inputs()
 lookup,_,em=mappings(); all_a=[]; tag=implementation_tag()
 for p in patients():
  path=OUT/'sources'/f"{p['gsm']}_{p['geo_title']}.txt.gz"
  assert read(path.with_suffix(path.suffix+'.receipt.json'))['artifact']==rec(path)
  with gzip.open(path,'rb') as f: d=parse(f,lookup,False)
  audit={**{k:v for k,v in d.items() if k!='rows'},'gsm':p['gsm'],'patient':p['patient_biopsy'],
    'n_features':len(d['feature_ids']),'n_cells':len(d['cells']),
    'n_exact_HGNC_Ensembl':sum(norm(k) in em for k in d['feature_ids']), 'numeric_values_parsed':0}
  save(OUT/f'feature_audit_{tag}'/f"{p['gsm']}.json",audit)
  all_a.append({k:v for k,v in audit.items() if k not in ('feature_ids','cells','routes')})
 save(OUT/f'feature_audit_summary_{tag}.json',all_a); log('identifier_only_audit_complete',patients=len(all_a),numeric_values_parsed=0)
 print(json.dumps(all_a,ensure_ascii=False,indent=2))

def cell_key(s):
 # Supported explicit plate/well syntax only; no nearest/fuzzy/patient inference.
 m=re.fullmatch(r'Plate_096_([A-P]\d{2})',s)
 if m: return ('096s',m.group(1))
 m=re.fullmatch(r'Plate_20_101s_([A-P]\d{2})Plate_20_101s_\1_accepted_hits_sorted_rm_dup',s)
 if m: return ('101s',m.group(1))
 for pat in (r'(?:Plate_)?(\d+s(?:new)?)[_.-]([A-P]\d{2})',r'([A-P]\d{2})[_.-](\d+s(?:new)?)'):
  m=re.fullmatch(pat,s)
  if m:
   a,b=m.groups(); return (b,a) if a[0] in 'ABCDEFGHIJKLMNOP' else (a,b)
 raise AssertionError(('unknown cell header syntax',s))

def extract():
 validate_inputs()
 lookup,_,_=mappings(); expected=expected_wells(); results=[]; audit=[]
 summary_path=sorted(OUT.glob('feature_audit_summary_v1*.json'))[-1]
 tag=summary_path.stem.replace('feature_audit_summary_','')
 # Close every exact source well BEFORE resuming any numeric parsing.
 bridge=[]
 for p in patients():
  identity=read(OUT/f'feature_audit_{tag}'/f"{p['gsm']}.json")
  keys=[cell_key(s) for s in identity['cells']]
  assert len(set(keys))==len(keys) and set(keys)==expected[p['gsm']],('header-source closure',p['gsm'])
  bridge.extend({'gsm':p['gsm'],'cell_header':s,'plate':k[0],'well':k[1],'mapping':'exact_standard' if s==f'Plate_{k[0]}_{k[1]}' else 'exact_export_format_repair_with_full_well_set_closure'} for s,k in zip(identity['cells'],keys))
 if not (OUT/'matrix_source_cell_bridge.json').exists(): save(OUT/'matrix_source_cell_bridge.json',bridge)
 log('all_patient_header_closure_before_values',cells=len(bridge),technical_adaptations='096 exported without s; 101 repeated well filename, exact backreference and source set closure, not 101snew identity assertion')
 for p in patients():
  gsm=p['gsm']; path=OUT/'sources'/f"{gsm}_{p['geo_title']}.txt.gz"
  identity=read(OUT/f'feature_audit_{tag}'/f'{gsm}.json')
  assert identity['prefix_counts'].get('mouse_ENSMUSG',0)==0,'mouse identifiers in human release; STOP BEFORE VALUES'
  assert identity['prefix_counts'].get('human_ENSG',0)>0 and identity['n_exact_HGNC_Ensembl']>0,'human identifier route unconfirmed; STOP BEFORE VALUES'
  assert read(path.with_suffix(path.suffix+'.receipt.json'))['artifact']==rec(path)
  panel_file=OUT/'panel_values'/f'{gsm}.json'; call_file=OUT/'cell_calls'/f'{gsm}.json'
  if panel_file.exists():
   prior=read(panel_file)
   d={**identity,'rows':prior['gene_rows'],'missing':prior['missing_features'],'cells':prior['cells']}
   log('reuse_completed_panel_extract',gsm=gsm)
  else:
   with gzip.open(path,'rb') as f: d=parse(f,lookup,True)
  assert d['prefix_counts'].get('mouse_ENSMUSG',0)==0,'mouse identifiers in human release'
  keys=[cell_key(s) for s in d['cells']]
  assert len(set(keys))==len(keys),'duplicate canonical well'
  missing=expected[gsm]-set(keys); extra=set(keys)-expected[gsm]
  assert not missing and not extra,(gsm,'matrix/source cell mismatch',len(missing),len(extra))
  calls=[]
  for i,c in enumerate(d['cells']):
   values={g:None if g not in d['rows'] else d['rows'][g][i] for g in PANEL}
   calls.append({'gsm':gsm,'patient':p['patient_biopsy'],'cell':c,'plate':keys[i][0],'well':keys[i][1],**classify(values)})
  if not panel_file.exists(): save(panel_file,{'gsm':gsm,'cells':d['cells'],'gene_rows':d['rows'],'missing_features':d['missing'],'numeric_genes':sorted(d['rows'])})
  if call_file.exists(): assert read(call_file)==calls,'previous completed calls changed'
  else: save(call_file,calls)
  eligible=[r for r in calls if r['CD8_screen_eligible'] is True]
  strong=[r for r in eligible if r['CD8B_support'] is True]
  states=Counter(r['state_screen'] for r in eligible); bst=Counter(r['state_screen'] for r in strong)
  evaluable=not (set(d['missing']) & PRIMARY_REQUIRED)
  b_evaluable=not (set(d['missing']) & (PRIMARY_REQUIRED-{'CD8A'}))
  lineage_evaluable=not(set(d['missing']) & set(GROUPS['T']+['CD8A','CD8B']+BOUNDARY_REQUIRED))
  b_lineage_evaluable=not(set(d['missing']) & set(GROUPS['T']+['CD8B']+BOUNDARY_REQUIRED))
  # No silent 0 when a required feature/lineage gate is missing.
  coverage={s:states.get(s,0) if evaluable else None for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']}
  results.append({'gsm':gsm,'patient':p['patient_biopsy'],'symptom':p['symptom_code_author'],
   'released_cells':len(calls),'T_multigene_supported':sum(r['T_supported'] is True for r in calls),
   'CD8B_supported_before_boundary':sum(r['CD8B_support'] is True for r in calls),
   'CD8A_only_supported_before_boundary':sum(r['CD8A_only_support'] is True for r in calls),
   'CD8_supported_with_conflict':sum((r['CD8B_support'] or r['CD8A_only_support']) is True and r['any_coherent_conflict'] for r in calls),
   'CD8_panel_eligible':len(eligible) if lineage_evaluable else None,'CD8B_panel_eligible':len(strong) if b_lineage_evaluable else None,
   'state_counts':coverage,'CD8B_only_state_counts':{s:bst.get(s,0) if b_evaluable else None for s in coverage},
   'both_states_ge3':all(coverage[s]>=3 for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY']) if evaluable else None,
   'both_states_ge5':all(coverage[s]>=5 for s in ['MEMORY_ONLY','CYTOTOXIC_ONLY']) if evaluable else None,
   'missing_features':d['missing'],'required_missing_features':sorted(set(d['missing']) & PRIMARY_REQUIRED),
   'evaluable':{'identity':not(set(d['missing']) & set(GROUPS['T']+['CD8A','CD8B'])),'boundary':not(set(d['missing']) & set(BOUNDARY_REQUIRED)),'memory':not(set(d['missing']) & set(GROUPS['MEMORY'])),'cytotoxic':not(set(d['missing']) & set(GROUPS['CYTO']))},
   'author_final_QC_membership_verified':False})
  vals=[v for a in d['rows'].values() for v in a]
  audit.append({'gsm':gsm,'cells':len(calls),'source_wells':len(expected[gsm]),'missing_wells':len(missing),'extra_wells':len(extra),'numeric_genes':len(d['rows']),
   'panel_nonzero':sum(v>0 for v in vals),'panel_noninteger':sum(not v.is_integer() for v in vals),'prohibited_numeric_gene_count':0})
 save(OUT/'patient_coverage.json',results); save(OUT/'cell_and_panel_audit.json',audit)
 summary={'patients':len(results),'released_cells':sum(r['released_cells'] for r in results),
  'all_required_features_present':all(not r['missing_features'] for r in results),
  'coverage_ge3':dict(Counter(r['symptom'] for r in results if r['both_states_ge3'] is True)),
  'coverage_ge5':dict(Counter(r['symptom'] for r in results if r['both_states_ge5'] is True)),
  'clinical_statistics_run':False,'HLA_numeric_values_read':False,'new_cluster_or_score':False}
 save(OUT/'coverage_summary.json',summary); log('panel_preflight_complete',**summary)
 print(json.dumps({'summary':summary,'patients':results},ensure_ascii=False,indent=2))

def finalize():
 before=read(OUT/'protected_before.json'); after=[{**rec(ROOT/r['path']),'unchanged':rec(ROOT/r['path'])==r} for r in before]
 assert all(r['unchanged'] for r in after)
 save(OUT/'protected_after.json',after)
 log('closeout',protected_unchanged=len(after),scientific_scope='panel coverage only')
 report=ROOT/'reports/HUMAN-GSE260657-MINIMAL-CD8-COVERAGE-PREFLIGHT-01_completion_v1.md'
 files=[p for p in OUT.rglob('*') if p.is_file() and not p.name.endswith('.partial')]+[Path(__file__).resolve(),DESIGN,report,ROOT/'PROJECT_CURRENT.md']
 save(OUT/'output_manifest.json',[rec(p) for p in sorted(files)])
 print('manifest files',len(files))

if __name__=='__main__':
 OUT.mkdir(parents=True,exist_ok=True)
 try: {'preflight':preflight,'fetch':fetch_all,'inspect':inspect,'extract':extract,'finalize':finalize}[sys.argv[1]]()
 except Exception as e:
  log('command_error',mode=sys.argv[1],error=repr(e)); raise
