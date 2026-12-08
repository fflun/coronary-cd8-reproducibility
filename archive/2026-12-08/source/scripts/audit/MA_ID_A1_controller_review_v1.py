"""Controller verification of existing A1 evidence; never fetches or analyzes TCR."""
from pathlib import Path
from collections import Counter
from xml.etree import ElementTree as ET
import csv,json,hashlib,ast

R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_A1_v1/run01';T=O/'tables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
checks=[]
def check(name,ok,note):
    checks.append(dict(check=name,status='PASS' if ok else 'FAIL',evidence=note))
    if not ok:raise AssertionError(name)
seal=json.loads((O/'execution_seal.json').read_text(encoding='utf-8'))
manifest=rows(T/'output_manifest.csv')
check('manifest_seal',sha(T/'output_manifest.csv')==seal['manifest_sha256'],'matches execution seal')
check('43_artifact_bytes_hash',len(manifest)==43 and all((R/x['path']).stat().st_size==int(x['bytes']) and sha(R/x['path'])==x['sha256'] for x in manifest),'43/43')
check('CSV_row_counts',all(x['rows']=='NA' or len(rows(R/x['path']))==int(x['rows']) for x in manifest),'All manifest CSV row-count records reconciled')
check('active_sealed_logs',sha(O/'logs/active.log')==sha(O/'logs/sealed.log')==seal['log_sha256'],'identical; terminal STOP recorded')
pre=rows(T/'input_pre_post.csv')
check('execution_pre_post_record',len(pre)==22 and all(x['pre_sha256']==x['post_sha256'] and x['pre_bytes']==x['post_bytes'] for x in pre),'22 recorded execution-period matches; not a new pre-run observation')
check('21_current_nonSTATUS_inputs',all(sha(R/x['path'])==x['post_sha256'] for x in pre if x['path']!='STATUS.md'),'21/21; STATUS subsequently updated by Controller')
check('taskbook_hash',sha(R/'reports/tasks/MA-ID-A1_executor_task_v1.md')=='f6c56d6d7039ab3989a4a6ad73a27bafe09488dadd3d9cee29f0da9e913b48c1','no design drift')
projection=rows(T/'permitted_CD8_key_projection.csv');keys={x['cell_key']:x for x in projection}
allow=list(projection[0])
with (R/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv').open(encoding='utf-8-sig',newline='') as f:
    source=[]
    for raw in csv.DictReader(f):
        row={k:raw[k] for k in allow}
        if row['CD8_status']=='KEEP':source.append(row)
check('exact_1757_projection',len(keys)==1757 and projection==source,'same ordered rows and permitted fields as frozen source; no score use')
counts=Counter(x['dataset'] for x in projection)
check('cohort_counts',dict(counts)=={'Wang2023':566,'Lavillegrand2024':444,'Slenders2022':163,'Cochain2018':110,'Winkels2018':474},str(dict(counts)))
u=Counter((x['dataset'],x['biological_unit']) for x in projection)
den=rows(T/'mapping_and_denominators.csv')
check('29_unit_denominators',len(u)==29 and all(u[(x['cohort'],x['unit'])]==int(x['frozen_CD8_n']) for x in den),'all units; no donor upgrade')
cross=rows(R/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')
crosskeys={x['cell_key']:x for x in cross};hit=set(keys)&set(crosskeys)
check('607_existing_ADT_keys',len(crosskeys)==len(cross) and len(hit)==607 and Counter(keys[k]['dataset'] for k in hit)=={'Lavillegrand2024':444,'Slenders2022':163},'existing mapping not new measurement/target validation')
check('crosswalk_key_semantics',all(all(keys[k][col]==crosskeys[k][col] for col in ['dataset','source_barcode','biological_unit']) for k in hit),'per-key source fields exact')
check('new_coverage_NA',all(x['n_with_new_modality_record']=='NA' and x['n_quality_qualified_measurement']=='NA' for x in den),'unread modality not fake zero/full coverage')
fig=json.loads((O/'source_cache/Wang_figshare_live.json').read_text(encoding='utf-8'))
contig=next(x for x in fig['files'] if x['id']==38847804)
check('contig_source_identity',fig['id']==21900735 and fig['version']==2 and contig['name']=='contig_annotations.zip' and contig['size']==443469 and contig['computed_md5']=='652a13ff813500da686c6cb4c66a6434','publisher/API-declared MD5, payload not downloaded')
root=ET.parse(O/'source_cache/Wang_methods_live.xml').getroot()
methods=[]
for sec in root.findall('.//sec'):
    title=sec.find('title');title=''.join(title.itertext()) if title is not None else ''
    if title in ['Data availability','Pairing the T cell antigen receptor with gene expression landscape analysis','Next-generation sequencing']:
        methods += [{'section':title,'text':''.join(p.itertext())} for p in sec.findall('p')]
data=next(x['text'] for x in methods if x['section']=='Data availability')
check('public_contig_not_guaranteed_paired_CDR3',('21900735' in data and 'reasonable request' in data),'primary article explicitly separates public contig from requested paired data')
panel=rows(T/'published_ADT_feature_evidence.csv')
check('published_ADT_context_exists',len(panel)==43 and {'CD279','CD62L','CD127','Sca1'} <= {x['published_marker'] for x in panel} and all(x['measurement_matrix_row_verified_in_A']=='False' for x in panel),'publication panel only; not new matrix confirmation')
sourcehashes=rows(T/'source_manifest.csv')
check('source_cache_hashes',all(not x['path'] or (Path(x['path']) if Path(x['path']).is_absolute() else R/x['path']).stat().st_size==int(x['bytes']) and sha(Path(x['path']) if Path(x['path']).is_absolute() else R/x['path'])==x['sha256'] for x in sourcehashes),'includes retained access failures and derivatives')
for name in ['MA_ID_A1_collect_v1.py','MA_ID_A1_inspect_sources_v1.py','MA_ID_A1_finish_v1.py','MA_ID_A1_seal_execution_v1.py']:
    ast.parse((R/'scripts/governance'/name).read_text(encoding='utf-8'))
check('scripts_parse',True,'Static parsing only, main scripts not rerun; collection, file reads, outputs reviewed by Controller')
check('executor_QC_numbers',Counter(x['status'] for x in rows(T/'qc_checks.csv'))=={'PASS':14,'WARN':3},'Several boundary checks are declarations; supported by static source/read-scope review, not independent scientific tests')
result=dict(task='MA-ID-A1',review_type='CONTROLLER_ACCEPTANCE_NOT_BLINDED_INDEPENDENT_REVIEW',checks=checks,
    proposed_verdict='PASS WITH LIMITATIONS / EVIDENCE AVAILABILITY GATE COMPLETE',
    scope_review='No evidence in inspected code/log/read-scope of TCR payload, RDS, human values, or new ADT values being read. Not a forensic guarantee for other processes.',
    limitations=['source inventory bounded','TCR payload/schema/mapping/quality not verified','new ADT rows/control adequacy unverified','registered units not individual mice'],
    no_analysis_executed=True,methods_anchors=methods)
out=R/'results/tables/MA-ID-A1_controller_checks_v1.json';assert not out.exists()
out.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'checks':len(checks),'PASS':sum(x['status']=='PASS' for x in checks),'output':str(out),'contig':{k:contig[k] for k in ['id','name','size','computed_md5']}},ensure_ascii=False))
