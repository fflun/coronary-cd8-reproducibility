"""Package and independently reconcile existing Phase B outputs; no scientific rerun."""
import csv,gzip,hashlib,json,math,shutil,statistics,sys
from collections import Counter,defaultdict
from pathlib import Path
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01'
A=RUN/'remote/analysis';P='HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_'
TAB=ROOT/'results/tables';FIG=ROOT/'results/figures';q=[]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with (gzip.open(p,'rt',encoding='utf-8-sig') if p.suffix=='.gz' else p.open(encoding='utf-8-sig',newline='')) as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def save(p,d):
    with p.open('x',encoding='utf-8') as f:json.dump(d,f,ensure_ascii=False,indent=2)
def ck(n,v,detail=''):
    q.append(dict(check=n,pass_=bool(v),detail=detail));assert v,n
def copy(src,dst):
    if dst.exists():assert sha(src)==sha(dst),'Different existing artifact'
    else:shutil.copy2(src,dst)

def deliver():
    remote=json.loads((RUN/'remote_output_manifest.json').read_text(encoding='utf-8'));cfg=json.loads((RUN/'inputs.json').read_text(encoding='utf-8'))
    for x in cfg['scientific_inputs']:
        p=ROOT/x['path'];ck('local_frozen_'+p.name,p.stat().st_size==x['bytes'] and sha(p)==x['sha256'])
    verified=0
    for x in remote['artifacts']:
        if x['role']=='SERVER_ONLY_WORKING_RDS':continue
        p=RUN/'remote'/x['path'];assert p.exists() and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path'];verified+=1
    ck('all_remote_small_artifacts_transport_verified',verified==102,f'{verified}/102; large RDS remains server-only')
    ck('all_task_processes_ended_exit0',all(x['exit']==0 and not x['task_process_running'] for x in remote['processes']))
    m=read(A/'core_cell_metadata_three_resolutions.csv.gz');e=read(A/'extended_membership_no_label_transfer.csv')
    keys=(ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/controller_review_v1/CD8_core_ordered_cell_keys.txt').read_text().splitlines()
    ck('core_exact_order_and_unique',len(m)==2698 and [r['cell_key'] for r in m]==keys and len(set(keys))==2698)
    ck('extended_no_forced_labels',len(e)==4088 and sum(r['core_cluster']=='NA_NOT_IN_CORE' for r in e)==1390)
    ck('patient_keys_remain_unknown',all(r['clinical_patient_id']=='NA_NOT_LINKED' for r in m))
    counts=Counter(r['core_cluster'] for r in m);ck('cluster_sizes_close',counts==Counter({'0':946,'1':708,'2':404,'3':303,'4':241,'5':76,'6':20}))
    cp=read(A/'core_cluster_by_source_counts.csv');by=Counter((r['core_cluster'],r['gsm']) for r in m);src=Counter(r['gsm'] for r in m)
    ck('84_cluster_source_cells_reconcile',len(cp)==84 and all(int(r['n'])==by[r['cluster'],r['gsm']] and abs(float(r['fraction_within_source_CD8_core'])-int(r['n'])/src[r['gsm']])<1e-12 for r in cp))
    for r in ['0.2','0.6']:
        trans=Counter((x['core_cluster'],x['phaseB_cluster_res'+r]) for x in m)
        ck('resolution_crosstab_'+r,all(int(x['Freq'])==trans[x['main_res0.4'],x['sensitivity']] for x in read(A/('resolution_transition_0.4_vs_'+r+'.csv'))))
    # Recompute all 665 canonical cluster summaries from exported per-cell raw/data evidence.
    cells={r['cell_key']:r for r in read(A/'extended_canonical_cell_evidence.csv.gz')};can=read(A/'canonical_by_core_cluster.csv')
    grouped=defaultdict(list)
    for r in m:grouped[r['core_cluster']].append(cells[r['cell_key']])
    maxerr=0
    for r in can:
        g=r['gene'];rows=grouped[r['group']];n=len(rows);det=sum(float(x['count_'+g])>0 for x in rows);avg=sum(float(x['existing_logdata_'+g]) for x in rows)/n
        assert int(r['n_cells'])==n and int(r['n_detected'])==det
        maxerr=max(maxerr,abs(float(r['mean_existing_logdata'])-avg),abs(float(r['pct_detected'])-100*det/n))
    ck('all_canonical_clusters_independent_recalculation',len(can)==665 and maxerr<1e-10,f'max error={maxerr}')
    ck('all_panel_features_exact',len(read(A/'marker_feature_resolution.csv'))==1140 and all(r['status']=='EXACT_UNIQUE' for r in read(A/'marker_feature_resolution.csv')))
    # Existing evidence only: proposed broad interpretation, never target membership.
    meanings={
      '0':('GZMK_memory_effector_like','No unique overlay established','Residual contamination not excluded','GZMK88.5%; CCL598.8%; NKG785.1%; GZMH65.4%; naive markers sparse','GSM8029968 42.3%; mitochondrial genes among positive descriptors'),
      '1':('IL7R_LTB_memory_Tcm_features_mixed','Immediate_early_activation_associated','Not pure naive/Tcm; cytotoxic/transition admixture','IL7R73.7%; LTB69.4%; LEF114.3%; CCR717.2%; SELL14.5%; GZMK58.1%; CD6980.1%; FOS79.4%','Not all cells share Tcm markers; activation can reflect ex vivo stress'),
      '2':('Mixed_IL7R_GZMK_cytotoxic_CD8','Activation_context','NK_associated_expression_not_NK_diagnosis','IL7R74.3%; GZMK67.1%; GZMB49.0%; PRF144.6%; KLRD152.0%; CD8A93.1%; CD3D93.3%','85.6% GSM8029970; source/depth/biology cannot be disentangled'),
      '3':('GZMK_memory_effector_like','HLAII_rich_context','Checkpoint expression is context, not exhaustion identity','GZMK97.0%; NKG790.8%; HLA-DRA40.9%; CD7467.7%; PDCD121.1%; TIGIT30.0%','66.0% GSM8029963; no independent target certification'),
      '4':('GZMK_memory_effector_like','Immediate_early_activation_associated','Residual contamination not excluded','GZMK88.8%; CCL599.2%; JUNB93.8%; FOS73.4%; terminal markers sparse','74.3% GSM8029965; source effect unresolved'),
      '5':('GZMK_cytotoxic_CD8_background','Cycling; HLAII_context','Cycling is a state, not a separate lineage','MKI6761.8%; TOP2A63.2%; STMN198.7%; GZMK85.5%; NKG798.7%; CD3D100%','n76; 12 sources but only6 with >=5 cells; higher depth'),
      '6':('Mixed_CD8_mural_RNA_unresolved','No target overlay assigned','Cross_lineage_mural_RNA_boundary_unresolved','CD3D85%; TRAC80%; CD8A90%; MGP85%; TAGLN85%; TPM290%; RGS570%; MYH1150%','n20; six sources; only two with >=5; ambient/doublet/other mixing unresolved; not removed')}
    stats={r['cluster']:r for r in read(A/'core_cluster_source_depth_flags.csv')}
    rows=[]
    for k in sorted(counts):
        b,o,l,s,lim=meanings[k];rows.append(dict(cluster=k,n=counts[k],base_working_state=b,overlay=o,boundary=l,evidence=s,limitation=lim,n_sources=stats[k]['n_sources'],max_source_fraction=stats[k]['max_source_fraction'],status='PROPOSED_AWAITING_CONTROLLER',membership_changed=False,Tpex_identity='NOT_EVALUATED_NOT_AUTHORIZED'))
    write(TAB/(P+'broad_state_proposals.csv'),rows)
    bystate={r['cluster']:r for r in rows}
    write(TAB/(P+'cell_broad_state_sidecar.csv'),[dict(cell_key=r['cell_key'],gsm=r['gsm'],core_cluster=r['core_cluster'],base_working_state=bystate[r['core_cluster']]['base_working_state'],overlay=bystate[r['core_cluster']]['overlay'],boundary=bystate[r['core_cluster']]['boundary'],annotation_status='PROPOSED_NOT_FROZEN') for r in m])
    # Report matched original-coarse x GSM descriptive entry sensitivity, not group inference.
    sen=read(A/'extended_old_coarse_source_marker_sensitivity.csv.gz');d={(r['gsm'],r['group'],r['gene'],r['role']):r for r in sen};summary=[]
    for gene in ['TCF7','LEF1','CCR7','SELL','IL7R','GZMK','GZMB','TRDC','TRGC1','TRGC2']:
        vals=[float(r['pct_detected'])-float(d[(r['gsm'],r['group'],gene,'core')]['pct_detected']) for r in sen if r['gene']==gene and r['role']=='extended_only' and (r['gsm'],r['group'],gene,'core') in d]
        summary.append(dict(gene=gene,n_observed_coarse_source_pairs=len(vals),median_extended_only_minus_core_percentage_points=statistics.median(vals),interpretation='Unweighted descriptive median; overlapping/selected sets; no inference or new state detection'))
    write(TAB/(P+'extended_descriptive_pair_summary.csv'),summary)
    for p in sorted(A.iterdir()):
        if p.name.endswith(('.csv','.csv.gz')):copy(p,TAB/(P+p.name))
    formalfig=[]
    for p in sorted((RUN/'remote/figures').glob('*')):
        if p.suffix in ['.png','.pdf'] and p.stem!='03a_source_composition':copy(p,FIG/(P+p.name));formalfig.append(FIG/(P+p.name))
    for p in sorted((RUN/'remote/figures_fix01').glob('03a_source_composition_v2.*')):copy(p,FIG/(P+p.name));formalfig.append(FIG/(P+p.name))
    ck('8_PNG_and_8_PDF_delivered',len(formalfig)==16)
    write(TAB/(P+'visual_QA.csv'),[dict(file=str(p.relative_to(ROOT)),mode='PNG_VIEWED_AT_READABLE_RESOLUTION' if p.suffix=='.png' else 'SAME_GGPLOT_PDF_EXPORT_NOT_SEPARATELY_RASTER_REVIEWED',status='PASS' if p.suffix=='.png' else 'EXPORT_VERIFIED',notes='Cluster/source axes, readable gene labels and scope legends checked; composition v2 retains all84 finite segments') for p in formalfig])
    write(TAB/(P+'delivery_QC.csv'),q)
    stages=['M0','analysis','finalize'];nchecks={s:len(read(RUN/'remote'/s/'qc_checks.csv')) for s in stages}
    receipt=dict(status='PHASE_B_EXECUTION_COMPLETE / WORKING_PARTITION_AND_BROAD_ANNOTATION_PROPOSED / AWAITING_CONTROLLER',input_counts=dict(core=2698,extended=4088,extended_only=1390,boundary=617),main_resolution=.4,clusters=dict(res02=4,res04=7,res06=8),stage_checks=nchecks,local_delivery_checks=len(q),all_checks_pass=True,remote_small_artifacts_verified=verified,remote_RDS=json.loads((A/'receipt.json').read_text())['new_object'],all_processes_stopped=True,scientific_results_frozen=False,entry_changed=False,new_target_call=False,clinical_comparison=False,Mouse=False,figure_fix='Plot-only scale censoring fixed in03a v2; numbers and old figures preserved')
    save(TAB/(P+'actual_execution_receipt.json'),receipt)
    parts=[]
    for stage in ['M0','analysis','figures','figures_fix01','finalize']:
        w=RUN/'remote'/stage
        parts.append('\n# '+stage+'\n'+(w/'start.json').read_text()+'\n'+(w/'run.stdout').read_text()+'\nSTDERR\n'+(w/'run.stderr').read_text()+'\nEXIT\n'+(w/'exit.json').read_text())
    parts.append('\nFigure warning disposition: original03a scale limits censored3 stacked rows due floating point; figures_fix01 retained84/84 finite rows. No scientific rerun.\nAll processes exit0; return to Controller.\n')
    (ROOT/'logs'/(P+'execution.log')).write_text('\n'.join(parts),encoding='utf-8')
    print(json.dumps(receipt,ensure_ascii=False,indent=2))

def seal():
    paths=list(RUN.rglob('*'))+list(TAB.glob(P+'*'))+list(FIG.glob(P+'*'))+list((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_phaseB_*'))
    paths += [ROOT/'reports/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_executor_evidence.md',ROOT/'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_authorization_v1.md',ROOT/'logs'/(P+'execution.log'),ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']
    entries=[]
    for p in sorted(set(paths)):
        if p.is_file() and '__pycache__' not in str(p) and p.name!=P+'output_manifest.json':entries.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),role='ADMINISTRATIVE_POINT_IN_TIME' if p.name in ['PROJECT_CURRENT.md','STATUS.md'] else 'EXECUTION_EVIDENCE_OR_DERIVED_OUTPUT'))
    path=TAB/(P+'output_manifest.json');save(path,dict(status='EXECUTION_PACKAGE_SEALED_NOT_SCIENTIFIC_FREEZE',artifacts=entries,remote_manifest=str((RUN/'remote_output_manifest.json').relative_to(ROOT)),source_RDS_not_copied=True))
    for x in entries:assert sha(ROOT/x['path'])==x['sha256']
    print(json.dumps(dict(artifacts=len(entries),manifest=str(path),sha256=sha(path)),ensure_ascii=False,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='deliver':deliver()
    elif sys.argv[1]=='seal':seal()
