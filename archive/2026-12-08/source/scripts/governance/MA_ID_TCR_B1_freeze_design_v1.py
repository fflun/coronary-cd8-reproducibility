"""Freeze design and inspect prior schema/RNA labels; never read new TCR values."""
from pathlib import Path
import csv,hashlib,json
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
T=R/'results/tables'; checks=[]
def rows(p):
    with (R/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def rec(p):
    b=(R/p).read_bytes();return {'path':p,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def ck(n,ok):
    checks.append({'check':n,'pass':bool(ok)})
    assert ok,n
def save(name,data):
    with (T/name).open('x',encoding='utf-8',newline='\n') as f:json.dump(data,f,ensure_ascii=False,indent=2);f.write('\n')
names=['MA-ID-TCR-B1_design_checks_v1.json','MA-ID-TCR-B1_input_manifest_v1.json','MA-ID-TCR-B1_task_freeze_v1.json']
assert not any((T/n).exists() for n in names),'Preserve existing freeze'
# Existing reviewed artifacts, not their historical administrative STATUS snapshots.
for frozen in ['results/tables/MA-ID-TCR-INPUT-01_reviewed_freeze_v1.json','results/tables/MA-F1_reviewed_freeze_v1.json']:
    d=json.loads((R/frozen).read_text(encoding='utf-8'))
    entries=d.get('artifacts',d.get('entries',[]))
    ck('prior reviewed artifacts '+frozen,all(rec(x['path'])['sha256']==x['sha256'] for x in entries if x['path']!='STATUS.md'))
pref='results/MA_ID_TCR_INPUT_01_v1/run01/'
ns=rows(pref+'namespace_evidence.csv'); known=[x for x in ns if x['namespace_status']=='RESOLVED_EXACT_FILENAME']
schema=rows(pref+'schema_inventory.csv')
fields={x['archive_member']:{r['field_name'] for r in schema if r['archive_member']==x['archive_member']} for x in known}
ck('five exact namespace schemas',len(fields)==5)
ck('CDR3 absent all five',all(not({'cdr3','cdr3_nt'}&f) for f in fields.values()))
ck('new permitted fields exist',all({'chain','v_gene','j_gene','c_gene','raw_clonotype_id','raw_consensus_id'}<=f for f in fields.values()))
cross=rows(pref+'cell_key_crosswalk.csv')
from collections import Counter
ck('566 mapping closure',len(cross)==566 and len({r['cell_key'] for r in cross})==566)
ck('426 93 47 inherited',Counter(x['mapping_status'] for x in cross)=={'MAPPED_EXACT':426,'NO_EXACT_RECORD_TECHNICAL_ZERO':93,'NOT_EVALUATED_NAMESPACE_UNRESOLVED':47})
a=rows('results/MA_R2_v1/run01/tables/S1_flags_readonly.csv')
b=rows('results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv')
def norm(v):return v.lower() if v.lower() in {'true','false','na'} else v
aa={x['cell_key']:{k:norm(v) for k,v in x.items()} for x in a}
bb={x['cell_key']:{k:norm(v) for k,v in x.items()} for x in b}
ck('1757 frozen RNA flags semantically unchanged',len(a)==len(b)==1757 and aa==bb)
wang=[x for x in a if x['cohort']=='Wang2023']
ck('Wang RNA566 keys equal input crosswalk',len(wang)==566 and {x['cell_key'] for x in wang}=={x['cell_key'] for x in cross})
ck('13 joint total Wang8',sum(x['joint_flag'].lower()=='true' for x in a)==13 and sum(x['joint_flag'].lower()=='true' for x in wang)==8)
ck('eight frozen clusters',set(x['cluster'] for x in a)=={str(i) for i in range(8)})
ck('largest frozen unit243',max(Counter(x['registered_unit'] for x in wang).values())==243)
payload='data/raw/MA_ID_TCR_INPUT_01/figshare_21900735_v2/contig_annotations.zip'
ck('payload hash only no molecular parsing',rec(payload)['sha256']=='54fd86109d809c3d1b0b7257606ff10782b61ebf007e834286b45d9380424aeb')
inputs=[
 'reports/MA-ID-TCR-INPUT-01_controller_acceptance_v1.md',
 'results/tables/MA-ID-TCR-INPUT-01_reviewed_freeze_v1.json',
 pref+'execution_seal.json',pref+'output_manifest.csv',pref+'schema_inventory.csv',
 pref+'namespace_evidence.csv',pref+'cell_key_crosswalk.csv',pref+'technical_contig_cell_long.csv',pref+'mapping_coverage_by_unit.csv',
 payload,
 'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv',
 'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv',
 'results/MA_S1_v1/run01/tables/working_annotation_decisions.csv',
 'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv',
 'reports/MA-U1_controller_acceptance_v1.md',
 'reports/MA-S1_controller_acceptance_v1.md',
 'reports/MA-R2_controller_acceptance_v1.md',
 'reports/MA-F1_controller_closure_v1.md',
 'results/tables/MA-F1_reviewed_freeze_v1.json',
 'results/MA_ID_A1_v1/run01/source_cache/Wang_methods_live.xml',
 'reports/MA-ID-TCR-B1_design_adjudication_v1.md','STATUS.md']
save(names[0],{'task':'MA-ID-TCR-B1','mode':'DESIGN_ONLY','checks':checks,
 'new_TCR_values_read':False,'TCR_join_to_joint_cells_performed':False,
 'schema_fields':{k:sorted(v) for k,v in fields.items()},
 'RNA_joint8_key_hash':hashlib.sha256(('\n'.join(sorted(x['cell_key'] for x in wang if x['joint_flag'].lower()=='true'))+'\n').encode()).hexdigest(),
 'key_hash_encoding':'UTF-8 sorted exact strings, LF after every key including final key'})
save(names[1],{'task':'MA-ID-TCR-B1','inputs':[rec(p) for p in inputs],
 'STATUS_policy':'Point-in-time; subsequent Controller explicit authorization recorded separately',
 'value_scope':'Only five approved members and prior961 matching contig rows after execution authorization; other frozen inputs read-only as taskbook specifies',
 'CDR3_policy':'Absent; no sequence reconstruction or new source authorization'})
task=rec('reports/tasks/MA-ID-TCR-B1_executor_task_v1.md')
save(names[2],{'task':'MA-ID-TCR-B1','version':1,'frozen_at_utc':datetime.now(timezone.utc).isoformat(),
 'status':'DESIGN FROZEN / NOT AUTHORIZED FOR EXECUTION / NOT DISPATCHED',
 'taskbook':task,'input_manifest':rec('results/tables/'+names[1]),
 'design_checks':rec('results/tables/'+names[0]),'freeze_script':rec('scripts/governance/MA_ID_TCR_B1_freeze_design_v1.py'),
 'new_TCR_analysis_executed':False,'server_started':False,'executor_dispatched':False,
 'target_identity_ceiling':'NOT_ESTABLISHED / TPEX_READY_FALSE'})
print(json.dumps({'checks_passed':len(checks),'taskbook':task,'freeze':rec('results/tables/'+names[2])},ensure_ascii=False))
