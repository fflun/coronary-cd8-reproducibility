from pathlib import Path
import csv,json,collections,hashlib,shutil,datetime
from g314596_control import RUN,sha,put
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
with (RUN/'inputs/clinical_author.csv').open(encoding='utf-8-sig',newline='') as f:
 next(f);clinical={x['Seurat sampleID']:x for x in csv.DictReader(f)}
entry=[x for x in rows(RUN/'inputs/entry_metadata.csv') if x['dataset']=='GSE314596']
overlay=rows(RUN/'tables/cell_clinical_overlay.csv');bykey={x['cell_key']:x for x in overlay}
assert len(bykey)==len(entry)==13330
checks=[]
checks.append(dict(check='exact_cell_set',pass_check=set(bykey)=={x['barcode'] for x in entry}))
ok=True
for x in entry:
 y=bykey[x['barcode']];c=clinical[x['sampleID']]
 ok &= y['sampleID']==x['sampleID'] and y['patient_unit']==c['Label'] and all(y[k]==v for k,v in c.items())
checks.append(dict(check='all_35_clinical_fields_each_cell',pass_check=ok))
counts=collections.Counter(clinical[x['sampleID']]['HF etiology'] for x in entry)
actual={x['HF etiology']:int(x['n_frozen_CD8']) for x in rows(RUN/'tables/HF_group_CD8_counts.csv')}
checks.append(dict(check='group_counts_independent_csv',pass_check=dict(counts)==actual))
checks.append(dict(check='uncomputed_ABCU_all_NA',pass_check=all(x['new_ABCU_label']=='NA' and x['rule_transfer_status']=='NOT_RUN_EXPRESSION_UNAVAILABLE' for x in overlay)))
match=rows(RUN/'tables/sample_clinical_match.csv');d={x['Seurat sampleID']:x for x in match}
checks.append(dict(check='unmatched_45_49_preserved',pass_check=all(d[s]['Label']=='NA' and d[s]['n_frozen_CD8']=='0' for s in ['sample45','sample49'])))
checks.append(dict(check='sample31_raw_values_preserved',pass_check=d['sample31']['BMI']=='29/16' and d['sample31']['Date of Tx']=='21/19/3'))
checks.append(dict(check='sample26_overlay_only_HF_correction',pass_check=d['sample26']['legacy_object_HF']=='Donor' and d['sample26']['HF etiology']=='ICM'))
for x in json.loads((RUN/'receipts/input_manifest.json').read_text(encoding='utf-8')):
 checks.append(dict(check='unchanged_'+Path(x['source']).name,pass_check=sha(x['source'])==x['sha256']==sha(RUN/x['staged'])))
assert all(x['pass_check'] for x in checks)
put(RUN/'receipts/independent_mapping_QA.json',dict(status='PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checks=checks,method='Python csv scalar dictionary comparison independent of pandas merge'))
for n in ['g314596_control.py','g314596_map.py','g314596_verify_delivery.py']:
 shutil.copy2(Path(__file__).resolve().parent/n,RUN/'code'/n)
files=[dict(path=p.relative_to(RUN).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(RUN.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
put(RUN/'DELIVERY_MANIFEST.json',dict(status='PARTIAL_DELIVERY_BLOCKED',files=files))
print(json.dumps(dict(QA='PASS',checks=len(checks),files=len(files),cells=len(overlay),HF_counts=dict(counts)),ensure_ascii=False))
