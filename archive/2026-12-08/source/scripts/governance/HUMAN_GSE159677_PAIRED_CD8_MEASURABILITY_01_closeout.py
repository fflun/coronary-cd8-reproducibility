"""Summarize existing audit tables only; never read expression objects or score disease."""
import csv, hashlib, json, sys
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01'
TAB=ROOT/'results/tables'
P='HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_v1_'
GENES=['TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2']
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
    with (TAB/(P+name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
if '--manifest-only' in sys.argv:
    audit=dict(status='PASS',review_scope='Independent small-table arithmetic only',checks=72741,failures=0,
        unique_barcode_checks_included=40272,CD8_cells=6450,gene_tissue_rows=48,all8_undetected=1852,
        independent_biological_tests=False,RDS_reread=False,resource_budget='WARN: observed peak exceeded estimated 12 GB target')
    (RUN/'independent_table_review.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    (RUN/'execution.jsonl.sealed').write_bytes((RUN/'execution.jsonl').read_bytes())
    files=list(TAB.glob(P+'*.csv'))+list(RUN.glob('*.json'))+list(RUN.glob('*.jsonl'))+list(RUN.glob('*.log'))+list(RUN.glob('*.md'))+[RUN/'execution.jsonl.sealed']
    files += list((ROOT/'scripts/governance').glob('HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01*'))
    files += [ROOT/'reports/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_completion_v1.md',ROOT/'reports/tasks/HUMAN-GSE159677-PAIRED-CD8-MEASURABILITY-01_scope_v1.md']
    files=[p for p in files if p.name!=P+'output_manifest.csv']
    rows=[dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(files))]
    write('output_manifest',rows)
    assert all(sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'] for r in rows)
    print(json.dumps(dict(manifest_records=len(rows),all_hashes_verified=True,active_sealed_log_identical=sha(RUN/'execution.jsonl')==sha(RUN/'execution.jsonl.sealed'))));sys.exit()
cov=read(TAB/(P+'tissue_coverage.csv'))
gd=read(TAB/(P+'gene_detection_by_tissue.csv'))
old=read(TAB/'HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01_v1_gene_detection_context.csv')
summary=[]
for g in GENES:
    rows=[r for r in gd if r['gene']==g];op=[r for r in old if r['gene']==g and r['layer']=='raw']
    n=sum(int(r['n_CD8']) for r in rows);d=sum(int(r['n_detected']) for r in rows)
    no=sum(int(r['n']) for r in op);do=sum(int(r['detected_n']) for r in op)
    summary.append(dict(gene=g,GSE159677_n=n,GSE159677_detected=d,GSE159677_fraction=d/n,
        tissues_with_any_detection=sum(int(r['n_detected'])>0 for r in rows),
        Pauli_frozen_n=no,Pauli_raw_detected=do,Pauli_raw_fraction=do/no,
        scope='Descriptive measurability context only; unequal populations and count preprocessing; no disease effect'))
write('fixed8_measurability_context',summary)
mapping=[]
for r in cov:
    p=int(r['patient'][-1]);ac=r['tissue']=='AC'
    mapping.append(dict(patient=r['patient'],tissue=r['tissue'],GSM=r['GSM'],
        barcode_suffix=2*p if ac else 2*p-1,
        source_title=f'Patient_{p}_'+('Atherosclerotic_Core' if ac else 'Proximal_Adjacent'),
        tissue_interpretation='Calcified plaque core' if ac else 'Patient-matched proximal adjacent artery; not healthy donor or verified early stage',
        independent_unit='patient',technical_lanes_per_sample=4,pooling='No cross-patient pooling reported',
        source_metadata='GSE159677_metadata.txt; GSM4837528_Aggregated.Sample.Meta.txt.gz'))
write('sample_pairing_source_map',mapping)
bound=[('biological_unit','3 patients / 6 paired tissues','Patients differ from Pauli study; no genotype identity audit; not 6 patients'),
 ('annotation_dependence','Pauli reannotated GSE159677 and used it to train the scPoli reference','Not fully independent annotation/latent-space replication'),
 ('count_layer','Published raw_counts; 33538 genes x 40272 retained cells; CD8 values nonnegative integers','CellRanger aggr normalize mapped precedes raw_counts; not per-library untouched counts'),
 ('CD8_denominator','6450 existing CD8_TEM/CD8_TEFF labels; 5505 TEM / 945 TEFF','Not a newly validated conventional-CD8 entry; other T/MAIT/Proliferating labels not silently added'),
 ('tissue_comparison','AC vs same-patient PA','Not healthy-vs-disease, symptom, longitudinal or strictly identical Pauli early-vs-late endpoint'),
 ('QC_version','Published retained reference reused','Paper versus creation-code QC cutoffs differ; no rerun or retrospective QC harmonization'),
 ('supplement_value','3 usable pairs, all tissues >=50 author CD8; partial improvement in fixed8 detection','3 additional biological cases, not a standalone large validation cohort or pooled 8-patient confirmatory test'),
 ('scope_stop','Measurability audit complete','No program score, AC-PA effect, disease test, Tpex screen, clustering or atlas changes')]
write('dependency_and_role_decision',[dict(dimension=a,verified_or_decided=b,limitation=c) for a,b,c in bound])
protected={
 'PROJECT_CURRENT.md':'4025A2A361045CD647EA04A75485F12994504AA3EE7D0770F00839681A60BB03',
 'STATUS.md':'160B233584758788CB3A6D71419D4AC63DAC036F246AA24A464E6C98C8A16CD3',
 'reports/tasks/HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01_executor_task_v1.md':'41F30E3E56819276521B0BAF11EDBFCD71944EE83D0436A202401DFEE90F8CE6'}
integrity=[dict(path=k,pre_sha256=v.lower(),post_sha256=sha(ROOT/k),unchanged=v.lower()==sha(ROOT/k)) for k,v in protected.items()]
write('protected_file_integrity',integrity)
assert all(r['unchanged'] for r in integrity)
receipt=json.loads((RUN/'numeric_receipt.json').read_text())
note=dict(time=datetime.now(timezone.utc).isoformat(),status='AUDIT_COMPLETE / LIMITED_PAIRED_SUPPLEMENT_FEASIBLE / STOPPED',
    source_reference_sha256=json.loads((RUN/'reference_staging_receipt.json').read_text())['sha256'],
    actual_full_expression_reads_completed=1,first_read_attempt='Windows locale path conversion failed before deserialization; initial expression_read TRUE was attempted-open flag, not successful data read',
    technical_fix='LC_CTYPE English_United States.utf8; no method changes',
    resource_warning='12 GB was an underestimated target, not a passed cap. Two dense stored assays made R max Vcells 21626.6 MiB; observed working set 21560905728 bytes. Process exited normally and released memory. Do not repeat whole-object read for summaries.',
    numeric_receipt=receipt,source_gene_presence_not_expression=True,disease_comparison=False,Tpex_selection=False,
    old_scientific_files_modified=False,PROJECT_CURRENT_modified=False,STATUS_modified=False)
(RUN/'closeout_receipt.json').write_text(json.dumps(note,ensure_ascii=False,indent=2),encoding='utf-8')
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(note,ensure_ascii=False)+'\n')
print(json.dumps(dict(n_CD8=sum(int(x['author_CD8']) for x in cov),all8_undetected=sum(int(x['n_all8_undetected']) for x in cov),genes=summary),ensure_ascii=False))
