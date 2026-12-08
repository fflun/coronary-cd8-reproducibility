"""Local IR1 integrity, sidecar-grain checks and script freeze; no SSH/RDS."""
from pathlib import Path
import csv,json,hashlib,sys,datetime
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01';D=BASE/'m0_ir1_01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def check(items,base):
 rows=[]
 for x in items:
  p=base/x['path'];h=sha(p);rows.append(dict(x,actual_bytes=p.stat().st_size,actual_sha256=h,match=p.stat().st_size==x['bytes'] and h==x['sha256']))
 return rows
def audit(stage):
 orig=json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json').read_text())
 ir=json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0-IR1_freeze_v1.json').read_text())
 old=json.loads((BASE/'resume01/output_manifest_return.json').read_text())
 records={'original36':check(orig['inputs'],ROOT),'ir1_inputs':check(ir['inputs'],ROOT),'previous_files':check(old['files'],BASE),'previous_scripts':check(old['scripts'],ROOT)}
 save(D/f'input/integrity_{stage}.json',records);assert all(r['match'] for rows in records.values() for r in rows),'INPUT_OR_PREVIOUS_OUTPUT_CONFLICT'
 return orig,records
if __name__=='__main__':
 stage=sys.argv[1]
 if stage=='pre':D.mkdir(exist_ok=False)
 orig,rec=audit(stage)
 if stage=='pre':
  paths=[x['path'] for x in orig['inputs'] if any(k in x['path'] for k in ['layer_membership','CD8_boundary_shadow','targeted_70','cell_program_scores','thresholds_and_working','original_partition_embedding','MA_U1_v1_biological','MA_U1_v1_unit','source_identifier_overlay'])]
  tables={p:list(csv.DictReader((ROOT/p).open(encoding='utf-8-sig',newline=''))) for p in paths};anchor=tables[paths[0]];keys={r['cell_key'] for r in anchor};units={(r['cohort'],r['unit']) for r in anchor};assert len(keys)==1757 and len(units)==29
  rows=[]
  for p,rs in tables.items():
   cols=list(rs[0]);expected='subset';fields=[]
   if 'set_name' in cols:fields=['set_name','cell_key'];expected='overlapping_sets_composite_key';assert {r['cell_key'] for r in rs}<=keys
   elif 'cell_key' in cols:fields=['cell_key'];expected='exact1757';assert {r['cell_key'] for r in rs}==keys and len(rs)==1757
   elif 'source_library_namespace' in cols:fields=['cohort_id','registered_unit_id'];expected='source_identifier_subset';assert {(r['cohort_id'],r['registered_unit_id']) for r in rs}<=units
   elif 'registered_unit_id' in cols:fields=['cohort_id','registered_unit_id'];expected='unit29';assert {(r['cohort_id'],r['registered_unit_id']) for r in rs}==units
   else:fields=['cohort_id','unit_id'];expected='unit29';assert {(r['cohort_id'],r['unit_id']) for r in rs}==units;assert sum(int(r['n_CD8_KEEP']) for r in rs)==1757
   kk=[tuple(r[f] for f in fields) for r in rs];assert len(set(kk))==len(kk) and all(all(v not in ('','NA') for v in k) for k in kk)
   rows.append({'path':p,'rows':len(rs),'columns':len(cols),'key':'+'.join(fields),'grain_rule':expected,'duplicate_keys':len(kk)-len(set(kk)),'status':'PASS'})
  save(D/'tables/sidecar_grain_audit.json',rows)
  with (D/'tables/sidecar_grain_audit.csv').open('x',newline='',encoding='utf-8-sig') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
  scripts=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_*')) if p.is_file()]
  save(D/'input/script_freeze.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scripts':scripts})
  save(D/'progress_initial.json',{'scope':'complete M0 IR1, not reconnect-only','local_inputs':'PASS','sidecars':'PASS','next':'remote PID/source then actual env toy then fixed reference/schema/query file hash','query_RDS_reads':0,'M1_M4':'PROHIBITED'})
 print(json.dumps({'stage':stage,'inputs':{k:len(v) for k,v in rec.items()},'status':'PASS'}))
