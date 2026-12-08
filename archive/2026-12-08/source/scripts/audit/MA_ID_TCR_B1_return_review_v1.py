"""Review stopped attempt via prior projections/code and synthetic CSV only."""
from pathlib import Path
import json,csv,hashlib,io,ast
R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_TCR_B1_v1/run01';P=R/'results/MA_ID_TCR_INPUT_01_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(n,b):checks.append({'check':n,'pass':bool(b)});assert b,n
s=json.loads((O/'execution_seal.json').read_text())
ck('manifest hash',sha(O/'output_manifest.csv')==s['manifest_sha256'])
m=rows(O/'output_manifest.csv')
ck('16 sealed outputs',len(m)==16 and all(Path(x['path']).stat().st_size==int(x['bytes']) and sha(Path(x['path']))==x['sha256'] for x in m))
ck('sealed FAIL not analysis complete',s['QC_pass'] is False and s['requested_analysis_complete'] is False)
post=rows(O/'input_pre_post.csv')
ck('27 unchanged inputs',len(post)==27 and all(x['pre_sha256']==x['post_sha256']==sha(Path(x['path'])) and x['pre_bytes']==x['post_bytes'] for x in post))
ck('active sealed identical',sha(O/'active.log')==sha(O/'sealed.log'))
code=(R/'scripts/governance/MA_ID_TCR_B1_executor_v1.py').read_text(encoding='utf-8-sig')
old=(R/'scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py').read_text(encoding='utf-8-sig')
ck('writer2 reader1 mismatch','enumerate(reader,2)' in old.replace(' ','') and 'enumerate(rr,1)' in code.replace(' ',''))
ck('assert precedes value projection',code.index("ck('source key '")<code.index('p={k:row[j]'))
ck('traceback first source assertion','source key F_ATLO_contig_annotaions.csv:27' in (O/'error.log').read_text())
p={(x['archive_member'],int(x['member_row_number'])):x for x in rows(P/'permitted_contig_projection.csv')}
t=[x for x in rows(P/'technical_contig_cell_long.csv') if x['mapping_status']=='MAPPED_EXACT']
first=min(t,key=lambda x:(x['archive_member'],int(x['member_row_number'])))
key=(first['archive_member'],int(first['member_row_number']))
ck('first expected source record27',key==('F_ATLO_contig_annotaions.csv',27))
ck('prior projection27 matches locked target',p[key]['barcode']==first['source_barcode'] and p[key]['contig_id']==first['contig_id'])
bad=p[(key[0],key[1]+1)]
ck('wrong reader addresses next record',not(bad['barcode']==first['source_barcode'] and bad['contig_id']==first['contig_id']))
fixture='barcode,contig_id,note\r\nB1,C1,"two\nlines"\r\nB2,C2,ok\r\n'
rr=csv.reader(io.StringIO(fixture,newline=''));next(rr);correct=list(enumerate(rr,2))
ck('synthetic header-inclusive CSV record semantics',[(n,r[0]) for n,r in correct]==[(2,'B1'),(3,'B2')])
ck('no analytical outputs yet',not any((O/f).exists() for f in ['receptor_contig_qc.csv','receptor_cell_qc.csv','source_clonotype_group_summary.csv','Wang8_joint_cell_evidence.csv']))
ck('RNA prelock566 and8',len(rows(O/'rna_state_prelock.csv'))==566 and sum(x['joint_flag'].lower()=='true' for x in rows(O/'rna_state_prelock.csv'))==8)
ast.parse(code)
out={'task':'MA-ID-TCR-B1 run01','verdict':'RETURN / CONFIRMED EXECUTOR ROW-NUMBER IMPLEMENTATION ERROR','checks':checks,'biological_result':'NOT_EXECUTED / NOT_EVALUABLE','no_new_receptor_values_read_by_review':True,'synthetic_only':True}
with (R/'results/tables/MA-ID-TCR-B1_return_review_checks_v1.json').open('x',encoding='utf-8') as f:json.dump(out,f,indent=2)
print(json.dumps({'PASS_checks':len(checks),'verdict':out['verdict']}))
