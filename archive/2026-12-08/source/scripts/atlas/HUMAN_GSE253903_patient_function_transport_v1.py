"""Bounded paired pseudobulk execution; no modification of frozen objects."""
import base64, json, shutil, sys
from pathlib import Path
import pandas as pd
import HUMAN_GSE253903_function_input_transport_v1 as parent
import HUMAN_GSE253903_feasibility_transport as t

ROOT=t.ROOT
RUN=ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01'
parent.RUN=RUN; parent.REMOTE=REMOTE; t.RUN=RUN; t.REMOTE=REMOTE
P='HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01'
FREEZE=f'results/tables/{P}_design_freeze_v1.json'

def start():
    assert not RUN.exists(), 'Existing run: inspect, do not repeat'
    f=json.loads((ROOT/FREEZE).read_text(encoding='utf-8'))
    mf=ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_output_manifest_v1.json'
    assert t.sha(mf)=='5549962b93387225afad2c4740570f6d2fb15c985229fe1d328e519e792216a4'
    old=json.loads(mf.read_text(encoding='utf-8')); verified=[]
    for x in old['artifacts']:
        p=ROOT/x['path']; assert p.stat().st_size==x['bytes'] and t.sha(p)==x['sha256'],x['path']
        verified.append(dict(path=x['path'],status='PASS'))
    items=[f['taskbook']]+f['parent_scientific_inputs']+f['new_feasibility_inputs']
    items += [dict(path=FREEZE,bytes=(ROOT/FREEZE).stat().st_size,sha256=t.sha(ROOT/FREEZE))]
    # Preserve historical record while binding the latest explicit user authorization separately.
    for i,x in enumerate(items):
        p=ROOT/x['path']; assert p.stat().st_size==x['bytes'] and t.sha(p)==x['sha256'],x['path']
        x['staged_name']=f'{i:02d}__{p.name}'
    pre='results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_'
    m=pd.read_csv(ROOT/(pre+'analysis_metadata_sidecar_v1.csv'))
    c=pd.read_csv(ROOT/(pre+'candidate_reference_coverage_v1.csv'))
    assert len(m)==2698 and m.cell_key.is_unique
    assert (int(m.is_A.sum()),int(m.is_B.sum()),int(m.is_C6.sum()))==(90,222,20)
    primary=m[(m.cluster==1)&m.patient_unit_id.isin([x['patient_unit_id'] for x in f['primary_comparison']['expected_pairs']])]
    assert (primary.is_AB.sum(),(~primary.is_AB).sum())==(143,467)
    rows=[]
    for x in f['primary_comparison']['expected_pairs']:
        q=primary[primary.patient_unit_id==x['patient_unit_id']]
        assert (q.is_AB.sum(),(~q.is_AB).sum())==(x['candidate_n'],x['reference_n'])
        s=c[c.cell_key.isin(q[q.is_AB].cell_key)]
        rows.append(dict(**x,S1_candidate_n=int(s.within_both_marginal_ranges.sum())))
    assert [x['S1_candidate_n'] for x in rows]==[6,14,34,14,5,7,51]
    RUN.mkdir(parents=True)
    for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/(n+'.start_snapshot'))
    t.save(RUN/'parent_controller_acceptance.json',dict(time=t.now(),verdict='ACCEPT_WITH_REFERENCE_LIMITATIONS',manifest_verified=len(verified),checks=verified,primary_pairs=rows,limitations=['mixed C1 reference identity','low candidate yield','selection-conditioned same RNA evidence','marginal overlap is not matching balance'],next_task_authorized_by_latest_user=True))
    lock=dict(primary_cluster='1',primary_pairs=rows,formula='~ patient_unit_id + candidate_status',baseline='Reference',comparison='Candidate minus Reference',filter=dict(function='edgeR::filterByExpr',group_only=True,min_count=10,min_total_count=15,large_n=10,min_prop=.7),normalization='TMM after primary low-expression filtering; reset filtered library sizes; no cell normalization',fit=dict(dispersion=None,robust=True,legacy=False,abundance_trend=True,winsor_tail_p=[.05,.10],top_proportion='limma::chooseLowessSpan(n_filtered_genes * sqrt(residual_df), small.n=20, min.span=0.02)'),BH_family='all primary expression-pass estimable features excluding frozen 25-marker feature IDs',report_flag=dict(FDR=.05,abs_log2FC=.5),descriptive_logCPM_prior_count=2,seed=20260921,sensitivities=['S1 prior frozen within_both_marginal_ranges; 131/467','S2 original candidate>=10; five patients; descriptive only','S3 seven leave-one-patient-out; primary gene universe fixed'],gene_selection='up to ten primary nondefinition genes: FDR ascending, abs(logFC) descending, feature ID ascending',forbidden=['symptom comparison','pathway/enrichment','new module scores','candidate selection','cell QC','clustering','Mouse'])
    cfg=dict(task=P,authorization_time_utc=t.now(),user_authorization='Execute frozen C1 seven-patient paired pseudobulk, DE QC, patient consistency and fixed sensitivities; do not execute pathways or symptoms.',source=f['source_RDS'],scientific_inputs=items,resources=dict(workers=2,threads_per_worker=1,total_CPU=2,memory_GiB_budget=4),implementation_lock=lock)
    t.save(RUN/'inputs.json',cfg)
    t.log('PARENT_ACCEPTED_CURRENT_TASK_AUTHORIZED',verified_artifacts=len(verified),inputs=len(items),primary_candidates=143,primary_references=467)
    blobs=[dict(name=x['staged_name'],sha256=x['sha256'],data=base64.b64encode((ROOT/x['path']).read_bytes()).decode()) for x in items]
    payload='rootpath='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\nblobs='+repr(blobs)+'\n'+r'''
import os,json,base64,hashlib,subprocess,time
from pathlib import Path
root=Path(rootpath);assert not root.exists(),'Existing task run: inspect first'
procs=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,etime=,args='],text=True)
assert not any('R' in l and 'PATIENT_STATE_FUNCTION_01' in l for l in procs.splitlines()),'Existing analysis'
p=Path(cfg['source']['path']);assert p.stat().st_size==cfg['source']['bytes']
with p.open('rb') as q: sh=hashlib.file_digest(q,'sha256').hexdigest()
assert sh==cfg['source']['sha256'],'Source identity conflict'
mem=Path('/proc/meminfo').read_text();avail=int([l.split()[1] for l in mem.splitlines() if l.startswith('MemAvailable:')][0]);assert avail>4*1024*1024
root.mkdir(parents=True);(root/'inputs').mkdir()
for x in blobs:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(root/'inputs'/x['name']).write_bytes(b)
(root/'inputs.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2))
r=dict(host=os.uname().nodename,time=time.time(),load=os.getloadavg(),cpu_count=os.cpu_count(),memory=mem,source_sha256=sh,source_bytes=p.stat().st_size,processes=procs,inputs_staged=len(blobs),source_RDS_read=False)
(root/'probe.json').write_text(json.dumps(r,indent=2));print(json.dumps(r))
'''
    r=json.loads(t.request('ssh01_stage_probe',payload));t.save(RUN/'remote_probe.json',r)
    print(json.dumps({k:v for k,v in r.items() if k not in ['memory','processes']},indent=2))

if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='start':start()
    elif a[0]=='launch':
        assert a[1] in ['M0','analysis']
        if a[1]=='analysis':
            rec=json.loads((RUN/'remote/M0/receipt.json').read_text());assert rec['status']=='ACTUAL_ENVIRONMENT_PASS'
        script='scripts/atlas/HUMAN_GSE253903_patient_function_'+a[1]+'_v1.R'
        t.phase(a[1],script,'/usr/local/bin/Rscript',a[2])
    elif a[0]=='figure_repair':
        t.log('PRESENTATION_ONLY_REPAIR',reason='MA top label clipped; local optional matplotlib unavailable. Reuse verified server R graphics; no model or RDS read.')
        t.phase('figure_repair01','scripts/atlas/HUMAN_GSE253903_patient_function_figure_repair_v1.R','/usr/local/bin/Rscript',a[1])
    elif a[0]=='collect':parent.collect(a[1],a[2])
    elif a[0]=='seal':parent.seal()
