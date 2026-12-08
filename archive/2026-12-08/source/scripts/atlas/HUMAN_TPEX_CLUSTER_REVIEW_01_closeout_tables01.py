"""Complete only missing descriptive delivery; no SSH/RDS/ranking/scoring or M0-M4 rerun."""
import os, json, hashlib, datetime, time, ctypes
from pathlib import Path
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
T=RUN/'tables'
GAP='NOT_EVALUABLE: single authorized readRDS used; GetAssayData slot defunct before extraction; second read not authorized'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def js(p,obj):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(obj,f,ensure_ascii=False,indent=2)
def rd(p):return pd.read_csv(p,float_precision='round_trip',low_memory=False)
def out(name,rows):
    df=rows if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
    with (T/(name+'.csv')).open('x',encoding='utf-8',newline='') as f:df.to_csv(f,index=False,na_rep='NA')
def info(p):return dict(path=Path(p).relative_to(ROOT).as_posix(),bytes=Path(p).stat().st_size,sha256=sha(p))
def main():
    started=now();wall=time.monotonic()
    frozen=json.loads((ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json').read_text(encoding='utf-8'))
    inherited=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8'))['inputs']
    pre={}
    for x in frozen['inputs']+inherited:
        rel=x.get('relative_path',x['path']);p=ROOT/rel
        assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],rel
        pre[p.resolve()]=info(p)
    # Preserve all completed checkpoints, scripts, and path-adoption history; hashes do not inspect membership values.
    extras=list(RUN.rglob('*'))+list((ROOT/'scripts/atlas').glob('HUMAN_TPEX_CLUSTER_REVIEW_01*.py'))+list((ROOT/'scripts/atlas').glob('HUMAN_TPEX_CLUSTER_REVIEW_01*.R'))
    extras+=list((ROOT/'reports/tasks').glob('HUMAN-TPEX-CLUSTER-REVIEW-01*'))
    extras+=list((ROOT/'results/tables').glob('HUMAN-TPEX-CLUSTER-REVIEW-01*'))
    for p in extras:
        if p.is_file() and '__pycache__' not in p.parts:pre[p.resolve()]=info(p)
    js(RUN/'logs/closeout_inputs_pre.json',dict(time=started,inputs=list(pre.values())))
    js(RUN/'logs/closeout_tables01_start.json',dict(time=started,pid=os.getpid(),script=info(__file__),new_RDS_reads=0,new_SSH=0,worker_count=1,internal_threads=1,reason='Small deterministic delivery tables; serial prevents output collision; no numerical rerun'))
    anchor=rd(T/'descriptive_anchor.csv');assert len(anchor)==16323 and anchor.barcode.is_unique
    counts=anchor.groupby('cluster').size().to_dict();assert len(counts)==11
    genes=frozen['fixed_genes'];assert len(genes)==93 and len(set(genes))==93
    old=rd(ROOT/'results/tables/atlas_CD8_only_provisional_v1_cluster_markers.csv')
    assert len(old)==3307 and not old.duplicated(['cluster','gene']).any()
    old['applicability']='HISTORICAL_POSITIVE_ONLY_HVG_DE; not complete test universe; no new DE; non-return != not expressed'
    old['historical_source']='results/tables/atlas_CD8_only_provisional_v1_cluster_markers.csv'
    out('historical_positive_HVG_markers',old)
    pos=set(zip(old.cluster.astype(int),old.gene))
    hist=rd(ROOT/'results/tables/atlas_CD8_only_provisional_v1_cluster_x_marker.csv')
    assert len(hist)==627 and hist.marker.nunique()==57
    hist['provenance']='HISTORICAL_57_GENE_SUMMARY_NOT_CURRENT_EXTRACTION'
    hist['current_representative_recheck']='NOT_EVALUABLE'
    out('historical_57_gene_cluster_summary',hist)
    ledger=[]
    for cl in range(11):
        for gene in genes:
            ledger.append(dict(cluster=cl,gene=gene,n_total=counts[cl],current_feature_presence='NOT_EVALUABLE',counts_status='NOT_EXTRACTED',data_status='NOT_EXTRACTED',complete_HVG_membership='TEST_UNIVERSE_UNKNOWN',historical_positive_return='RETURNED_POSITIVE_MARKER' if (cl,gene) in pos else 'NOT_RETURNED_REASON_UNRESOLVED',historical_57_summary_present=gene in set(hist.marker),reason=GAP))
    out('canonical_feature_test_ledger',ledger)
    nanstats=dict(n_measured=None,n_detected=None,detection_fraction=None,mean=None,median=None,q25=None,q75=None)
    def summary_rows(groups):
        for ids,n in groups:
            for gene in genes:
                for layer in ('counts','data'):
                    yield dict(**ids,gene=gene,layer=layer,n_total=int(n),n_extracted=0,**nanstats,status='NOT_EVALUABLE',reason=GAP)
    out('canonical_cluster_summary',list(summary_rows([({'cluster':cl},n) for cl,n in counts.items()])))
    ug=anchor.loc[anchor.working_unit_id.notna()].groupby(['dataset','working_unit_id','cluster']).size()
    groups=[(dict(dataset=k[0],working_unit_id=k[1],cluster=int(k[2])),n) for k,n in ug.items()]
    out('canonical_unit_cluster_summary',list(summary_rows(groups)))
    out('canonical_unknown_unit_coverage',anchor.loc[anchor.working_unit_id.isna()].groupby(['dataset','cluster']).size().rename('n_cells').reset_index().assign(status='NOT_EVALUABLE_UNKNOWN_WORKING_UNIT',reason='Not assigned fake donor or sample fallback'))
    pairs=[('TCF7','PDCD1'),('TCF7','TOX'),('TCF7','TIGIT'),('LEF1','TOX'),('SLAMF6','PDCD1'),('IL7R','CCR7'),('IL7R','GZMK'),('TCF7','GZMB')]
    def pair_rows(groups):
        for ids,n in groups:
            for a,b in pairs:
                yield dict(**ids,gene_a=a,gene_b=b,n_total=int(n),n_pair_measured=None,n_both_detected=None,n_a_only=None,n_b_only=None,n_neither_detected=None,joint_fraction=None,continuous_values_status='NOT_EXTRACTED',status='NOT_EVALUABLE',reason=GAP)
    out('same_cell_pair_descriptions',list(pair_rows([({'cluster':cl},n) for cl,n in counts.items()])))
    out('same_cell_pair_unit_descriptions',list(pair_rows(groups)))
    dictionary=rd(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
    reps=[]
    for program,g in dictionary.groupby('program'):
        selected=sorted(set(g.marker)&set(hist.marker))
        for cl in (0,6,8,10):
            reps.append(dict(program=program,gene=selected[0] if selected else None,cluster=cl,selection_rule='Lexicographic first original program marker among historical 57; fixed clusters 0/6/8/10',tolerance=1e-8,observed_delta=None,status='NOT_EVALUABLE',reason=GAP))
    out('readout_QC',reps)
    js(RUN/'canonical/canonical_readout_status.json',dict(status='NOT_EVALUABLE',reason=GAP,canonical_cell_values='NOT_GENERATED',complete_HVG_list='NOT_GENERATED',commands_and_assay_metadata='NOT_GENERATED',historical_positive_rows=3307,historical_marker_summary_rows=627,authorized_readRDS_count=1,additional_readRDS=0,canonical_readout_manifest='canonical_readout_manifest.json contains 12 collected provenance/error files, NOT expression values'))
    dist=rd(T/'existing_program_cluster_distributions.csv');conc=rd(T/'source_concentration.csv').set_index('cluster')
    decisions=rd(ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv').set_index('cluster')
    # Explicit qualitative review, not a classifier. No membership or shadow table is opened before proposal seal.
    interpretations={
      0:('SUPPORTING_DESCRIPTION','GZMK记忆/效应背景可保留；不足以支持特异目标身份。',['GZMK_transitional','memory_preserving_candidate']),
      1:('MIXED_OR_CONFLICTING','GZMK与细胞毒/NK相关边界并存；保留reviewed过渡解释，不等于NK污染。',['cytotoxic_terminal','NK_like_boundary']),
      2:('MIXED_OR_CONFLICTING','activation/HLA-II、GZMK及细胞毒背景混合；群内共现未取得，维持unresolved。',['activation_dysfunction_context','activation_HLAII','GZMK_transitional']),
      3:('SUPPORTING_DESCRIPTION','保留reviewed GZMK/HLA-II背景；程序分布并非每个细胞均呈该表型。',['GZMK_transitional','activation_HLAII']),
      4:('MIXED_OR_CONFLICTING','activation/metabolic的reviewed背景未解决；数据集及缺失单位集中，不能升级谱系/目标判断。',['T_CD8_identity','activation_dysfunction_context','immediate_early_stress']),
      5:('COMPETING_DESCRIPTION','即刻早期/stress是重要竞争解释；不将activation信号当特异目标证据。',['immediate_early_stress','GZMK_transitional']),
      6:('COMPETING_DESCRIPTION','普通naive/Tcm是实质竞争解释；memory程序与之重叠，不能据此称Tpex。',['naive_Tcm','memory_preserving_candidate','cytotoxic_terminal']),
      7:('COMPETING_DESCRIPTION','细胞毒/NK相关程序是主要竞争背景；reviewed为CD8，不重标NK污染。',['cytotoxic_terminal','NK_like_boundary']),
      8:('MIXED_OR_CONFLICTING','cycling覆盖必须保留；下层CD8背景与context同细胞关系仍未知。',['cycling','activation_dysfunction_context']),
      9:('COMPETING_DESCRIPTION','保留GZMK及activation/stress解释，不能把状态反应作为特异身份。',['immediate_early_stress','GZMK_transitional']),
      10:('MIXED_OR_CONFLICTING','IFN-high覆盖必须保留；下层身份未解，不因context分数升级。',['IFN_response','activation_dysfunction_context'])}
    proposed=[];deps=[]
    for cl in range(11):
        status,note,features=interpretations[cl]
        evidence=[]
        for feature in features:
            x=dist.loc[(dist.cluster==cl)&(dist.feature=='score_'+feature)].iloc[0]
            evidence.append(f"{feature}: median={x['median']:.6f}; IQR={x.q25:.6f}..{x.q75:.6f}; n={int(x.n_measured)}; existing rank-based program")
        c=conc.loc[cl]
        dimensions=[('reviewed_background_and_competing_programs',status,note,'; '.join(evidence)),
          ('source_and_unit_scope','MIXED_OR_CONFLICTING','来源集中只限制外推，不是生物学差异或污染证明。',f"largest dataset={c.largest_dataset} {int(c.largest_dataset_n)}/{int(c.n_cells)}; known units={int(c.known_units)}; unknown-unit cells={int(c.unknown_unit_cells)}"),
          ('canonical_gene_and_same_cell_pairs','NOT_EVALUABLE','原值及共现缺失不能由程序或rank替代。',GAP),
          ('new_cluster_protein_identity','NOT_EVALUABLE','仅盘19蛋白覆盖；旧P99/full101不能作为本次全群蛋白效应证据。','Existing coverage only; no new ADT effects'),
          ('target_specific_identity','NOT_EVALUABLE','未建立独立目标特异身份；不作阳性/阴性裁决，不更改reviewed名称。','No canonical coexpression; independent reference NOT_EVALUATED')]
        for dim,st,nt,ev in dimensions:
            pid=f'C{cl}:{dim}'
            proposed.append(dict(proposal_id=pid,cluster=cl,n_cells=counts[cl],reviewed_broad=decisions.loc[cl,'broad_annotation_reviewed_v1'],reviewed_state=decisions.loc[cl,'state_reviewed_v1'],dimension=dim,proposed_status=st,working_interpretation=nt,evidence=ev,method='Explicit descriptive review; no classifier, threshold, vote, shadow or candidate selection',final_authority='CONTROLLER_REVIEW_REQUIRED'))
            for kind,scope,independence in [
              ('definition_associated_RNA','12 STATE programs and hits; reused selection/competition features','NOT_INDEPENDENT_IDENTITY_CONFIRMATION'),
              ('same_RNA_supplementary','4 existing axes and 7 ranks; historical 57 summary separate; canonical unavailable','SAME_SOURCE_RNA_NOT_EXTERNAL_REPLICATION'),
              ('existing_same_source_ADT','19-protein coverage only; old P99/full101 effects limited to original scope','ORTHOGONAL_ASSAY_SAME_SOURCE_NOT_NEW_CLUSTER_COMPARISON'),
              ('external_reference','NOT_EVALUATED; no download or mapping','NOT_EVALUATED')]:
                deps.append(dict(proposal_id=pid,cluster=cl,evidence_type=kind,scope=scope,independence=independence,limitation='No target identity upgrade; supporting descriptions are not independent cell-level replication'))
    out('cluster_interpretation_proposed',proposed);out('definition_and_independence_ledger',deps)
    seal=dict(time_utc=now(),proposal=info(T/'cluster_interpretation_proposed.csv'),dependency_ledger=info(T/'definition_and_independence_ledger.csv'),script=info(__file__),proposal_cell_scope=16323,proposal_cluster_scope=11,membership_values_read_before_seal=False,shadow_used_for_interpretation=False,inputs=[info(p) for p in [T/'existing_program_cluster_distributions.csv',T/'source_concentration.csv',ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1_cluster_decisions.csv']])
    js(RUN/'logs/M2_interpretation_proposal_seal.json',seal)
    # Only now open preservation membership, after the files and seal have been closed.
    opened=now();membership=rd(RUN/'isolation/legacy_membership_preservation_only.csv')
    assert membership.barcode.is_unique and len(membership)==16323
    cross=anchor[['barcode','cluster']].merge(membership,on='barcode',validate='one_to_one',how='left')
    assert cross.legacy_membership.notna().all()
    cross['sealed_proposal_sha256']=seal['proposal']['sha256'];cross['use']='LEGACY_CROSSWALK_ONLY_NO_NEW_MEMBERSHIP'
    out('legacy_membership_crosswalk',cross)
    out('legacy_membership_cluster_counts',cross.groupby(['cluster','legacy_membership']).size().rename('n_cells').reset_index())
    js(RUN/'logs/legacy_crosswalk_receipt.json',dict(membership_values_opened_utc=opened,proposal_sealed_utc=seal['time_utc'],membership_counts=cross.legacy_membership.value_counts().to_dict(),proposal_sha256_unchanged=sha(T/'cluster_interpretation_proposed.csv')==seal['proposal']['sha256'],new_membership_created=False))
    class PMC(ctypes.Structure):
        _fields_=[('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)]+[(n,ctypes.c_size_t) for n in ('PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage')]
    pm=PMC();pm.cb=ctypes.sizeof(pm)
    ctypes.windll.kernel32.GetCurrentProcess.restype=ctypes.c_void_p
    ok=ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(ctypes.windll.kernel32.GetCurrentProcess()),ctypes.byref(pm),pm.cb)
    js(RUN/'logs/closeout_tables01_receipt.json',dict(pid=os.getpid(),start=started,end=now(),elapsed=time.monotonic()-wall,os_peak_working_set_bytes=pm.PeakWorkingSetSize if ok else None,resource_cap_enforced=False,exit_state='FUNCTION_RETURNED_SUCCESS',new_RDS_reads=0,new_SSH=0))
    print('Closeout missing-branch ledger, proposed interpretations/seal, and legacy-only crosswalk complete.')
if __name__=='__main__':main()
