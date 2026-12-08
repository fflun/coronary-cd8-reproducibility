"""Pure/local contracts for M0. No network or RDS operations at import."""
from pathlib import Path
import csv,json,hashlib,re
PREFIX='MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_'
QUERY='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds'
QSIZE=22419160;QSHA='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179'
REF='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/data/references/MOUSE_CD8_REFERENCE_MAP_01_v1/ref_TILAtlas_mouse_v1.rds'
URL='https://ndownloader.figshare.com/files/41398167';RSIZE=495696162;RMD5='679c7fe3cb1737e43cc2f84350331253'
MAIN_SHA='fec5a767354c91ab2ef209b0aa63af734d82ba44cb13e6ff80c96517352ec139'
UTILS_SHA='5bfb5f554e2de2b595c5d84b8679a2b41f16b32297b53c97c014cd89f5cd9e93'
REMOTE='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_toy_mask_completion01_remote'
SOURCE_ROOT='results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/ProjecTILs_source/ProjecTILs-1159e1778820180fd0233bbfc0d7f296e35bd25f'
# Path, explicit grain, explicit key columns, expected rows. Never infer scope from columns.
SCOPES=[
 ('results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv','cell',('cell_key',),1757),
 ('results/MA_GDT_ALIAS_TR1_v1/run02/tables/CD8_boundary_shadow.csv','cell',('cell_key',),1757),
 ('results/MA_GDT_ALIAS_TR1_v1/run02/tables/targeted_70_9_13_shadow.csv','target',('set_name','cell_key'),92),
 ('results/MA_S1_v1/run01/tables/cell_program_scores.csv','cell',('cell_key',),1757),
 ('results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv','cell',('cell_key',),1757),
 ('results/MA_S1_v1/run01/tables/original_partition_embedding.csv','cell',('cell_key',),1757),
 ('results/MA_U1_v1/run01/MA_U1_v1_biological_membership.csv','unit',('cohort_id','registered_unit_id'),29),
 ('results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv','unit_denominator',('cohort_id','unit_id'),29),
 ('results/tables/MA-U1_source_identifier_overlay_v1.csv','identifier_subset',('cohort_id','registered_unit_id'),5)]
def digest_file(path,algo='sha256'):
 h=hashlib.new(algo)
 with Path(path).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def save(path,obj):
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def table(path,rows):
 p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def read_tables(root):
 return {p:list(csv.DictReader((Path(root)/p).open(encoding='utf-8-sig',newline=''))) for p,_,_,_ in SCOPES}
def scope_lock(tables):
 # Caller must first verify file hashes against frozen authority.
 anchor=tables[SCOPES[0][0]]
 return {'query':sorted(r['cell_key'] for r in anchor),'units':sorted({(r['cohort'],r['unit']) for r in anchor}),
         'keys':{p:sorted(tuple(r[k] for k in fields) for r in tables[p]) for p,_,fields,_ in SCOPES}}
def validate_scopes(tables,lock):
 q=set(lock['query']);units={tuple(x) for x in lock['units']};assert len(q)==1757 and len(units)==29
 rows=[]
 for p,grain,fields,n in SCOPES:
  rs=tables[p];kk=[tuple(r[k] for k in fields) for r in rs]
  assert len(rs)==n and len(set(kk))==n,(p,'count/duplicate')
  assert sorted(kk)==sorted(tuple(x) for x in lock['keys'][p]),(p,'exact frozen IDs')
  assert all(all(v not in ('','NA','UNKNOWN') for v in k) for k in kk),(p,'missing key')
  if grain=='cell':assert {r['cell_key'] for r in rs}==q
  elif grain=='target':
   assert {r['set_name'] for r in rs}=={'original70','original13joint','original9'}
   for s,expected,inside in [('original70',70,True),('original13joint',13,True),('original9',9,False)]:
    subset=[r for r in rs if r['set_name']==s];assert len(subset)==expected
    assert all((r['cell_key'] in q)==inside for r in subset)
  elif grain in ('unit','unit_denominator'):assert set(kk)==units
  else:assert set(kk)<=units
  if grain=='unit_denominator':assert sum(int(r['n_CD8_KEEP']) for r in rs)==1757
  rows.append({'path':p,'grain':grain,'rows':n,'key':'+'.join(fields),'exact_frozen_ids':True,'status':'PASS'})
 return rows
REQUIRED={
 'environment':['logs/env_start.json','logs/env_exit.json','logs/env_stdout.log','logs/env_stderr.log','preflight/environment_receipt.json','preflight/package_versions.csv','preflight/sessionInfo.txt','preflight/sessionInfo_final.txt','preflight/library_paths.txt','preflight/version_fixture.csv','preflight/source_interface_receipt.json','preflight/author_make.projection.R','preflight/author_cellstate_predict.R','preflight/capture_cellstate_predict.R','preflight/toy_gate_checks.csv','preflight/serializer_checks.csv','preflight/serializer_schema.json','preflight/serializer.csv','preflight/ortholog_table_receipt.json','preflight/low_support_mask.dput'],
 'source':['input/source_file_receipt.json','sources/main.R','sources/utils.R'],
 'reference':['input/reference_file_receipt.json','logs/reference_acquisition.json','input/reference_read_intent.json','input/reference_read_receipt.json','logs/schema_start.json','logs/schema_exit.json','logs/schema_stdout.log','logs/schema_stderr.log','tables/reference_contract.csv','tables/reference_contract.json','tables/species_orthology_branch_audit.csv'],
 'integrity':['input/query_file_hash_receipt.json','input/remote_pre_post.json'],
 'closeout':['logs/worker_start.json','logs/worker_exit.json','logs/worker_stdout.log','logs/worker_stderr.log','reports/M0_executor_evidence.md','preflight/function_diff.txt']}
for name in ('general','tie','low_support','small_query'):
 REQUIRED['environment'] += [f'preflight/toy_{name}_input.json',f'preflight/toy_{name}_output.json']
def stage_contract():
 return {'authorization':'LOCAL_ONLY_CURRENTLY','future_remote_root':REMOTE,'resources':{'CPU_max':4,'memory_GiB_max':16,'R_threads':1,'workers':1},
 'stages':[
 {'id':'S0','producer':'local scope/integrity/script freeze','requires':[],'outputs':['sidecar_scope.csv','input_pre.json','script_freeze_pre.json'],'consumer':'S1'},
 {'id':'S1','producer':'remote source guard + env_body.R','requires':['S0'],'outputs':REQUIRED['source']+REQUIRED['environment'],'consumer':'S2'},
 {'id':'S2','producer':'worker acquire_reference','requires':['S1 exit0 and environment_receipt PASS'],'outputs':REQUIRED['reference'][:2],'consumer':'S3'},
 {'id':'S3','producer':'schema.R read reference once','requires':['S2 bytes MD5 SHA256 verified'],'outputs':REQUIRED['reference'][2:],'consumer':'S4'},
 {'id':'S4','producer':'worker hash query + ref post','requires':['S3 exit0 and schema PASS'],'outputs':REQUIRED['integrity'],'consumer':'S5'},
 {'id':'S5','producer':'worker report then exit; separate collector seals','requires':['S1','S2','S3','S4','worker exit0'],'outputs':REQUIRED['closeout']+['output_manifest_M0.json'],'consumer':'Controller reference lock'}],
 'failure':'preserve error/partial; RETURN; no automatic R restart','real_environment':'NOT_EXECUTED','real_reference':'NOT_EXECUTED','query_readRDS':'PROHIBITED','M1_M4':'PROHIBITED'}
def inventory(root,required):
 root=Path(root);rows=[]
 for rel in required:
  p=root/rel
  if not p.is_file():raise ValueError('MISSING_REQUIRED:'+rel)
  rows.append({'path':rel,'bytes':p.stat().st_size,'sha256':digest_file(p)})
 if len({r['path'] for r in rows})!=len(rows):raise ValueError('DUPLICATE_REQUIRED')
 return rows
def verify_rows(root,rows):
 for r in rows:
  p=Path(root)/r['path'];assert p.is_file() and p.stat().st_size==r['bytes'] and digest_file(p)==r['sha256'],r['path']
