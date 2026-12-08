"""Freeze existing DE tables and discovery-selected family, before external GSEA."""
import csv,json,hashlib,shutil,datetime,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
BASE=ROOT/'results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/remote_final/analysis'
TASK='HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01'
BRANCHES=['P8','U7','P8_depth','U7_depth']+[f'LOO_{i}' for i in [3,6,7,8,9,10,11,12]]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
    OUT.mkdir(exist_ok=False);inp=OUT/'inputs';inp.mkdir();snap=OUT/'administrative';snap.mkdir()
    for rel in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md',f'reports/tasks/{TASK}_plan_v1.md']:
        p=ROOT/rel
        if p.exists():shutil.copy2(p,snap/p.name)
    manifest=ROOT/'results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_output_manifest_v1a.csv'
    old={x['path'].replace('\\','/'):x for x in read(manifest)}
    protected=[]
    def add(p,name,prior=False):
        rel=p.relative_to(ROOT).as_posix();h=sha(p)
        if prior:
            x=old[rel];assert h==x['sha256'] and p.stat().st_size==int(x['bytes']),rel
        dest=inp/name;dest.parent.mkdir(exist_ok=True,parents=True);shutil.copy2(p,dest)
        protected.append(dict(path=rel,staged=name,bytes=p.stat().st_size,sha256=h))
    disc=ROOT/'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_fgsea41_complete_results_v1.csv'
    add(disc,'discovery.csv');dr=read(disc)
    core=[dict(pathway=x['pathway'],discovery_NES=x['NES'],discovery_FDR=x['FDR'],direction='UP' if float(x['NES'])>0 else 'DOWN') for x in dr if x['FDR'] not in ('NA','') and float(x['FDR'])<.05]
    assert len(dr)==41 and len(core)==17
    write(inp/'core17.csv',core)
    gs=ROOT/'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/inputs/gene_sets41.json'
    assert sha(gs)=='00e03d6278efe0d4f4744d45c3180fc0038947f47223129c94e893caaa254336'
    add(gs,'gene_sets41.json')
    cov=[];features=None
    for b in BRANCHES:
        for n in ['fixed853_effects.csv','library_QC.csv','fit_receipt.json']:
            add(BASE/b/n,f'{b}/{n}',True)
        d=read(BASE/b/'fixed853_effects.csv');lib=read(BASE/b/'library_QC.csv')
        assert len(d)==853 and len({x['source_symbol'] for x in d})==853
        if features is None:features=[(x['source_feature_id'],x['source_symbol']) for x in d]
        assert features==[(x['source_feature_id'],x['source_symbol']) for x in d]
        valid=[x for x in d if x['estimable'].upper()=='TRUE'];assert all(math.isfinite(float(x['logFC'])) and x['reason']=='EVALUABLE' for x in valid)
        assert json.loads((BASE/b/'fit_receipt.json').read_text())['status']=='FIT_COMPLETE'
        patients=sorted({x['patient_unit'] for x in lib});assert len(lib)==2*len(patients)
        cand=sum(int(x['n_cells']) for x in lib if x['arm']=='candidate');ref=sum(int(x['n_cells']) for x in lib if x['arm']=='reference')
        if b=='P8':assert len(valid)==827 and cand==1578 and ref==636 and [int(x.rsplit('_',1)[1]) for x in patients]==[3,6,7,8,9,10,11,12]
        cov.append(dict(branch=b,patients=';'.join(patients),n_patients=len(patients),candidate=cand,reference=ref,total_genes=853,estimable=len(valid),unavailable=853-len(valid)))
    write(inp/'branch_coverage.csv',cov)
    # logFC direction is verified against the already accepted design matrix and explicit coefficient code.
    add(ROOT/f'reports/tasks/{TASK}_executor_task_v1.md','taskbook.md')
    add(manifest,'parent_manifest.csv')
    cfg=dict(task=TASK,time=datetime.datetime.now(datetime.timezone.utc).isoformat(),authorization='User approved revised core17 primary and all41 secondary interpretation before external enrichment',branches=BRANCHES,fgsea_version='1.36.2',seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,workers=2,total_memory_GiB=4,rank='signed logFC; descending, source_feature_id tie-break',core17_fixed=len(core),core17_sha256=sha(inp/'core17.csv'),protected_inputs=protected,staged=[dict(path=p.relative_to(inp).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(inp.rglob('*')) if p.is_file()])
    (OUT/'design_freeze.json').write_text(json.dumps(cfg,indent=2,ensure_ascii=False),encoding='utf-8')
    (OUT/'preparation_receipt.json').write_text(json.dumps(dict(status='FROZEN_BEFORE_EXTERNAL_GSEA',parent_files_verified=36,branches=12,core17=17,expression_read=False,DE_refits=0),indent=2))
    print(json.dumps(dict(root=str(OUT),freeze_sha256=sha(OUT/'design_freeze.json'),coverage=cov),ensure_ascii=False))
if __name__=='__main__':main()
