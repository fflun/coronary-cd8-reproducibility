"""Exact six-cell reuse of accepted RNA, clinical, mapping, and ADT sidecars."""
import csv,gzip,json,hashlib,os,sys,time,shutil
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
R=Path(__file__).resolve().parents[2];B=R/'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01'
D='results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/'
M='results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/'
IDS=['C01','C02','C11','C12','C13','C16'];SOURCES={};QC=[]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def use(s):
    p=Path(s);p=p if p.is_absolute() else R/p;k=p.relative_to(R).as_posix()
    SOURCES.setdefault(k,dict(path=k,bytes=p.stat().st_size,sha256=sha(p)));return p
def rows(s):
    p=use(s);op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def rd(s):return list(rows(s))
def obj(s):return json.loads(use(s).read_text(encoding='utf-8-sig'))
def wr(r,name):
    with (B/name).open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
def dump(x,name):
    with (B/name).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def log(s,**kw):
    r=dict(utc=datetime.now(timezone.utc).isoformat(),event=s,**kw)
    with (B/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(r,ensure_ascii=False)+'\n')
    print(json.dumps(r,ensure_ascii=False),flush=True)
def ck(n,a,b):
    QC.append(dict(check=n,actual=str(a),expected=str(b),status='PASS' if a==b else 'FAIL'));assert a==b,(n,a,b)
def select(s,keys,key='barcode'):
    data=[r for r in rows(s) if r[key] in keys];ck('exact selected keys '+s,set(r[key] for r in data),set(keys));return data
def extract():
    B.mkdir(parents=True,exist_ok=False);log('START',pid=os.getpid(),workers=1,threads=1,python=sys.version,RDS_reads=0,network=0)
    ck('task hash',sha(use('reports/tasks/HUMAN-REFERENCE6-DESCRIBE-01_executor_task_v1.md')),'8ad5ec21a95a02c79d60c3d14684f18dd923969926cf314ce3a01a7995b91b0f')
    for p in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:use(p)
    shutil.copy2(R/'PROJECT_CURRENT.md',B/'PROJECT_CURRENT_at_start.md')
    for title in ['HUMAN-REFERENCE18-DISTRIBUTION-01','HUMAN-CLINICAL-METADATA-TRACE-01','HUMAN-CD8-REFERENCE-MAP-01','HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1','HUMAN-REFERENCE18-ADT-COVERAGE-01']:
        use('reports/'+title+'_controller_acceptance_v1.md').read_text(encoding='utf-8-sig')
    dm=obj(D+'output_manifest_final.json');ck('distribution manifest',sha(R/D/'output_manifest_final.json'),'b2fc6878e5e8a071e77dc052c855db8d95acb267806995fc29dfad6937d11fcd')
    original=rd(D+'tables/reference18_provenance.csv');p=[r for r in original if r['cell_label'] in IDS]
    ck('exact six IDs',sorted(r['cell_label'] for r in p),IDS);ck('all18 retained upstream',len(original),18)
    keys={r['barcode'] for r in p};ck('six unique barcodes',len(keys),6)
    wr(p,'provenance_six_original.csv')
    inputs=[('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv','mapping_six_original.csv'),('results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/tables/reference18_clinical_provenance.csv','clinical_six_original.csv'),('results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/cell_coverage_trace.csv','ADT_six_original.csv'),('results/tables/atlas_CD8_state01_cell_program_scores.csv','existing_program_six_original.csv'),(M+'interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz','RNA_six_original.csv'),(M+'pairs/same_cell_pair_continuous_values.csv.gz','pairs_six_original.csv')]
    for path,name in inputs:
        a=select(path,keys);wr(a,name)
        if name=='RNA_six_original.csv':
            ck('canonical accepted hash',sha(R/path),'b33a58babc03ca2c2b43bc930ab6aa02254ee7a3a2d71a8f25590035ded08b8c');ck('93 genes per six',len(a),558)
            ck('gene barcode unique',len({(r['barcode'],r['gene']) for r in a}),558)
        elif name=='pairs_six_original.csv':ck('8 pairs per six',len(a),48)
        else:ck(name+' cardinality',len(a),6)
    samples=rd('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv')
    # Retain all samples for three GSE198750 patients and the two P4 conditions; do not repeat N per cell.
    sub=[s for s in samples if s['dataset']=='GSE198750' or (s['dataset']=='GSE317680' and s['donor_id']=='P4')]
    wr(sub,'sample_context_reused.csv')
    donors=[s for s in rd(D+'tables/donor_pool_distribution.csv') if s['dataset']=='GSE198750' or (s['dataset']=='GSE317680' and s['donor_id']=='P4')]
    wr(donors,'patient_context_reused.csv')
    # Verify selected accepted artifacts only, not large objects.
    manifests=[D+'output_manifest_final.json',M+'manifest.json','results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/output_manifest.json','results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01/output_manifest_v2.json','results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json','results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/shared/output_manifest.json']
    def nodes(x):
        if isinstance(x,dict):
            if 'sha256' in x:yield x
            for v in x.values():yield from nodes(v)
        elif isinstance(x,list):
            for v in x:yield from nodes(v)
    verified=set()
    for path in manifests:
        for a in nodes(obj(path)):
            for field in ['path','relative_path']:
                if field not in a:continue
                q=Path(str(a[field]));poss=[q] if q.is_absolute() else [R/q,(R/path).parent/q]
                for source in list(SOURCES):
                    if any(v.resolve()==(R/source).resolve() for v in poss):
                        ck('accepted artifact '+source,sha(R/source),a['sha256']);verified.add(source)
    dump({'inputs':list(SOURCES.values()),'authority_manifest_matched_paths':sorted(verified),'read_scope':'only existing sidecar CSV/gzip; source values unchanged; no scoring'},'input_pre.json')
    dump(QC,'extract_QC.json');log('EXTRACT_COMPLETE',pid=os.getpid(),six=6,RNA_rows=558,pair_rows=48,all_original_fields_preserved=True)
if __name__=='__main__':extract()
