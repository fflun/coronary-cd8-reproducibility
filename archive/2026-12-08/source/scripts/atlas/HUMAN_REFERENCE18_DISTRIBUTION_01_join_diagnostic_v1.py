"""Read-only local diagnostic of exact metadata sample keys after worker exit1."""
import csv
import json
from collections import Counter
from HUMAN_REFERENCE18_DISTRIBUTION_01_executor_v1 import ROOT, RUN, PREFIX, PRED, readcsv, index, norm, table, savej, record, now

meta=readcsv(PREFIX+'cell_metadata.csv')
samples=readcsv(PREFIX+'sample_manifest.csv')
pred=readcsv(PRED)
si=index(samples,['dataset','sample_id'])
pi=index(pred,['barcode'])
diffs=[]
unclosed=[]
conflicts=[]
for m in meta:
    key=(m['dataset'],m['sample_id'])
    if key not in si:
        unclosed.append({'barcode':m['barcode'],'dataset':m['dataset'],'sample_id':m['sample_id']})
        continue
    s=si[key]
    for field in ['sample_batch','donor_id','donor_status','donor_evidence','condition_raw','condition_analysis','tissue_site','assay_type','enrichment_status']:
        if norm(m[field])!=norm(s[field]):
            row=dict(barcode=m['barcode'],dataset=m['dataset'],sample_id=m['sample_id'],field=field,reviewed_cell_value=m[field],sample_manifest_value=s[field],prediction_value=pi[(m['barcode'],)].get(field,''),sample_key_rule='Exact dataset+sample_id; no barcode parsing')
            (diffs if field=='sample_batch' else conflicts).append(row)
table('diagnostic_sample_batch_differences.csv',diffs,['barcode','dataset','sample_id','field','reviewed_cell_value','sample_manifest_value','prediction_value','sample_key_rule'])
summary=dict(time=now(),actual_failed_exit_code=1,actual_failed_tool_chunk='14f6e9',failed_phase='analyze before output overlay or distributions',n_cell_metadata=len(meta),n_unique_exact_sample_keys=len({(m['dataset'],m['sample_id']) for m in meta}),n_manifest_keys=len(si),n_unclosed_dataset_sample_id=len(unclosed),non_batch_clinical_conflicts=len(conflicts),n_sample_batch_differences=len(diffs),differences_by_dataset=dict(Counter(r['dataset'] for r in diffs)),no_source_modified=True,SSH=0,RDS_reads=0,proposed_minimal_implementation_change='Use exact dataset+sample_id as primary per task; audit sample_batch as separate source field, retaining both naming forms. If sample_batch matches another sample, STOP. No barcode suffix inference.',unclosed=unclosed,clinical_conflicts=conflicts)
savej('logs/join_diagnostic_v1.json',summary)
pre=json.loads((RUN/'logs/input_pre.json').read_text(encoding='utf-8'))
post=[record(r['relative_path']) for r in pre]
assert post==pre
savej('logs/diagnostic_input_post.json',post)
print(json.dumps(summary,ensure_ascii=False))
