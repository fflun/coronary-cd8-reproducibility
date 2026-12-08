"""Existing CSV/source inventory for design only; no expression/object or scoring."""
from pathlib import Path
import csv, hashlib, json
from collections import Counter
R=Path(__file__).resolve().parents[2]
O=R/'results/tables/HUMAN-TPEX-PARALLEL-ANNOTATION-DESIGN-02_existing_input_facts_v1.json'
if O.exists(): raise SystemExit('STOP: facts snapshot already exists')
seen={}
def rec(p):
 p=Path(p);p=p if p.is_absolute() else R/p
 assert p.suffix.lower() not in {'.rds','.h5ad','.mtx','.h5'}
 b=p.read_bytes();return {'path':str(p),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest()}
def rows(p):
 a=rec(p);seen[a['path']]=a
 with Path(a['path']).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
T='results/tables/'
p=rows(T+'atlas_CD8_only_reviewed_partition_v1.csv');by={r['barcode']:r for r in p}
assert len(by)==len(p)==16323
m=rows(T+'atlas_CD8_only_provisional_v1_metadata.csv');mb={r['barcode']:r for r in m}
s=rows(T+'atlas_CD8_state01_cell_program_scores.csv');sb={r['barcode']:r for r in s}
f=rows(T+'atlas_CD8_only_reviewed_partition_v1_manifest.csv');fm={r['item']:r['value'] for r in f}
assert fm['frozen_cell_partition']==rec(T+'atlas_CD8_only_reviewed_partition_v1.csv')['md5']
assert fm['provisional_metadata']==rec(T+'atlas_CD8_only_provisional_v1_metadata.csv')['md5']
dec=rows(T+'atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv')
assert fm['frozen_cluster_decisions']==rec(T+'atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv')['md5']
markers=rows(T+'atlas_CD8_only_provisional_v1_cluster_markers.csv')
canonical=rows(T+'atlas_CD8_only_provisional_v1_cluster_x_marker.csv')
dictionary=rows(T+'atlas_CD8_state01_marker_program_dictionary.csv')
avail=rows(T+'atlas_CD8_state01_marker_availability.csv')
pg={}
for r in dictionary:pg.setdefault(r['program'],[]).append(r['marker'])
ca={r['marker'] for r in canonical}; da={r['marker'] for r in dictionary}
bpath='results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv'
b=rows(bpath)
adtbase='results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables/'
a=rows(adtbase+'exact_cell_crosswalk.csv'); ab={r['barcode']:r for r in a}
mapped={r['barcode'] for r in a if r['source_cell_hit']=='TRUE' and r['ADT_counts_cell_present']=='TRUE' and r['ADT_data_cell_present']=='TRUE'}
matched_ref_set={(r['cluster'],r['provisional_annotation']) for r in markers}
result={
 'scope':'DESIGN_ONLY_EXISTING_FILE_AND_KEY_INSPECTION_NO_NEW_SCIENTIFIC_COMPUTATION',
 'partition':{'rows':len(p),'unique_barcodes':len(by),'cluster_counts':dict(Counter(r['cd8_partition_reviewed_v1'] for r in p)),'manifest_MD5_verified':True},
 'existing_join_checks':{'metadata_rows':len(m),'metadata_unique':len(mb),'metadata_keys_equal':set(by)==set(mb),'metadata_cluster_mismatches':sum(r['cd8_partition_reviewed_v1']!=mb[r['barcode']]['cd8_only_cluster'] for r in p),'state_rows':len(s),'state_unique':len(sb),'state_keys_equal':set(by)==set(sb),'state_cluster_mismatches':sum(r['cd8_partition_reviewed_v1']!=sb[r['barcode']]['cluster'] for r in p)},
 'historical_marker_table':{'rows':len(markers),'unique_genes_returned':len({r['gene'] for r in markers}),'resolutions':sorted({r['provisional_resolution'] for r in markers}),'labels':sorted([list(x) for x in matched_ref_set]),'tested_universe_complete_list_available_in_this_table':False},
 'canonical_table':{'rows':len(canonical),'markers':sorted(ca),'unique_markers':len(ca),'not_available':sorted({r['marker'] for r in canonical if r['available_in_RNA']=='FALSE'}),'fields':list(canonical[0])},
 'state_dictionary':{'occurrences':len(dictionary),'unique_markers':len(da),'programs':pg,'absent_RNA_feature':sorted({r['marker'] for r in avail if r['available_in_RNA']=='FALSE'})},
 'prospective_canonical_readout_union':{'n_unique':len(ca|da),'genes':sorted(ca|da),'rule':'union of frozen07 canonical panel and frozen08 program dictionary; no outcome-based selection; not a new scoring signature'},
 'biology_values':{'rows':len(b),'unique_barcodes':len({r['barcode'] for r in b}),'keys_equal_partition':{r['barcode'] for r in b}==set(by),'fields':list(b[0]),'scale':'existing cohort rank/program; not raw single-gene expression'},
 'ADT_existing_query_scope':{'rows':len(a),'unique_barcodes':len(ab),'within_CD8_partition':set(ab)<=set(by),'outside_old_query_n':len(set(by)-set(ab)),'exact_counts_and_data_mapped_n':len(mapped),'within_old_query_without_exact_mapping_n':len(set(ab)-mapped),'mapping_status_counts':dict(Counter(r['mapping_status'] for r in a)),'new_whole_atlas_source_mapping_executed':False},
 'inputs':list(seen.values()),
 'unexecuted':['synthetic rule tests','real shadow routing','new canonical gene extraction','cluster/cell coexpression re-evaluation','reference RDS input','calibration','mapping','new ADT comparisons'],
}
for x in result['inputs']:
 assert rec(x['path'])==x
result['inventory_read_pre_post_unchanged']=True
with O.open('x',encoding='utf-8',newline='\n') as f:json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps({k:v for k,v in result.items() if k not in {'inputs','prospective_canonical_readout_union','state_dictionary','canonical_table','historical_marker_table'}},ensure_ascii=False))
print('panels',len(ca),len(da),len(ca|da),'marker_rows',len(markers))
