"""Seal Controller decisions as new sidecars only; no expression operations."""
from pathlib import Path
import json, hashlib
from datetime import datetime, timezone
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
P='HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_'
T=ROOT/'results/tables'
O=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_controller_review_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def record(p): return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def write_json(p,v):
    if p.exists(): raise FileExistsError(p)
    p.write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')

r=json.loads((O/'review_receipt.json').read_text(encoding='utf-8'))
assert r['checks_passed']==r['checks_total']==19
d=pd.read_csv(T/(P+'cluster_decisions_reviewed_v1.csv'),keep_default_na=False)
m=pd.read_csv(T/(P+'core_cell_metadata_three_resolutions.csv.gz'),keep_default_na=False)
m=m[['cell_key','gsm','core_cluster','clinical_patient_id']].rename(columns={'core_cluster':'cluster'})
v=m.merge(d,on='cluster',how='left',validate='many_to_one',sort=False)
assert len(v)==2698 and v.cell_key.tolist()==m.cell_key.tolist()
assert v.base_working_state.notna().all() and (v.groupby('cluster').size().sort_index().to_numpy()==d.sort_values('cluster').n.to_numpy()).all()
assert (v.decision=='HOLD_BIOLOGICAL_INTERPRETATION').sum()==20
assert not v.entry_changed.astype(str).str.lower().eq('true').any()
v['review_version']='GSE253903_CD8_PhaseB_working_reviewed_v1'
v['partition_status']='ACCEPTED_WORKING_NOT_BIOLOGICAL_PURITY'
cp=T/(P+'cell_annotations_reviewed_v1.csv')
assert not cp.exists(); v.to_csv(cp,index=False,encoding='utf-8')

# Evidence coverage index: scope components, not counts of generic PASS checks.
categories=[
 ('usefulness','问题覆盖/完整性',3,'工作分区、来源、C6已裁决；病因/混合机制不在已解决范围。'),
 ('clarity','分析清晰度',3,'基础状态、overlay、边界分列，来源不当donor。'),
 ('visual','图形/交互一致性',8,'8 PNG本轮实际目视；PDF未另行渲染。'),
 ('authority','来源权威与可追溯性',6,'计划、入口、方法回执、分区、来源、C6；远端对象使用封存回执。'),
 ('values','数值准确性',5,'集合、来源分母、canonical、分区对应、C6小表复算。'),
 ('within','图内一致性',8,'轴/legend/分母与表一致，组成v2保留全部段。'),
 ('sources','来源说明完整性',8,'图注有单位及边界，C6新增解释在报告中。'),
 ('cross','跨制品一致性',4,'入口与metadata、表与图、代码与回执、提案与reviewed分开。'),
 ('quality','数据质量控制',4,'键/集合/原值/缺失语义；Scrublet不保证绝对纯度。'),
 ('conclusions','结论支持',3,'工作分区、来源限制及C6未决解释；未升级身份。')]
labels={
 'usefulness':['working_partition','source_concentration','C6_boundary'],
 'clarity':['base_annotation','overlay','boundary'],
 'authority':['frozen_plan','entry','method_receipt','partition','source_table','C6_evidence'],
 'values':['membership','source_denominators','canonical','resolutions','C6'],
 'cross':['entry_metadata','table_figure','script_receipt','proposed_reviewed'],
 'quality':['keys','sets','original_values','missingness'],
 'conclusions':['partition','source','C6']}
figs=['01a_core_partition_UMAP','01b_source_UMAP','01c_entry_flag_UMAP','02_lineage_DotPlot','02_broad_state_DotPlot','02_overlays_DotPlot','03a_source_composition_v2','03b_source_counts']
units=[]
for cid,lab,n,assessment in categories:
    names=figs if cid in ['visual','within','sources'] else labels[cid]
    assert len(names)==n
    for name in names:
        units.append(dict(id=cid+'-'+name,label=name,kind='component',revision=r['executor_manifest_sha256'],
          categories={cid:dict(checks=[dict(id='scoped-evidence',state='passed',evidence=['controller_acceptance_v1.md sections2-6','controller_qc_checks.csv','visual inspection 2026-09-20'])],findings=[])}))
write_json(O/'coverage_record.json',dict(version=1,artifact=dict(identity=P,revision=r['executor_manifest_sha256'],view='Phase B only'),
 categories=[dict(id=a,label=b,applicable=True,assessment=e) for a,b,_,e in categories],units=units))

report=ROOT/'reports'/(P+'controller_acceptance_v1.md')
receipt=json.loads((T/(P+'actual_execution_receipt.json')).read_text(encoding='utf-8'))
freeze=dict(version='GSE253903_CD8_PhaseB_working_reviewed_v1',frozen_at_utc=datetime.now(timezone.utc).isoformat(),
 controller_verdict='PASS_WITH_RESTRICTIONS',stage_status='CLOSED_FOR_AUTHORIZED_SCOPE',
 scope='WORKING_PARTITION_AND_BROAD_RNA_ANNOTATION_NOT_TARGET_IDENTITY',
 entry=dict(core=2698,extended=4088,extended_only=1390,boundary=617,changed=False),
 working_partition=dict(column='phaseB_cluster_res0.4',resolution=0.4,n_clusters=7,cluster_counts=d.set_index('cluster').n.to_dict(),
   graph='gse253903_cd8_core_snn_v1',type='JACCARD_SNN_SAME_NN',k=20,prune_SNN=1/15,
   dimensions=list(range(1,31)),algorithm=1,seed=20260920,partition_changed_during_review=False),
 source_limitation_clusters=[2,3,4],C2_refinement='Mixed_memory_cytotoxic_CD8; IL7R/GZMK source-associated, not cross-source uniform',
 C6=dict(n=20,state='Mixed_CD8_mural_RNA_unresolved',identity_status='HOLD_BIOLOGICAL_INTERPRETATION',membership_retained=True,
   moved_to_entry_boundary=False,pure_CD8_reference_authorized=False,mechanism='UNRESOLVED',mural_cellwise_export='NOT_AVAILABLE_IN_EXISTING_95_GENE_EXPORT'),
 remote_RDS=receipt['remote_RDS'],remote_RDS_verification_basis='SEALED_EXECUTION_AND_SAVED_OBJECT_RECEIPTS_NOT_A_NEW_LIVE_READ',
 no_new_stage_authorized=True,no_target_screening=True,no_Mouse=True,no_disease_comparison=True,
 authoritative_sidecars=[record(T/(P+'cluster_decisions_reviewed_v1.csv')),record(cp),record(report)],
 frozen_parent_inputs=json.loads((O/'review_receipt.json').read_text(encoding='utf-8'))['executor_manifest_sha256'])
fp=T/(P+'reviewed_v1_freeze.json'); write_json(fp,freeze)

administrative=[]
for n in ['PROJECT_CURRENT.md','STATUS.md']:
    old=O/(n+'.before_review'); new=ROOT/n
    administrative.append(dict(path=n,before_sha256=sha(old),after_sha256=sha(new),changed=sha(old)!=sha(new),
                               reason='CONTROLLER_AUTHORIZED_ACCEPTANCE_NAVIGATION_APPEND; NOT_SCIENTIFIC_INPUT_DRIFT'))
write_json(O/'administrative_transition.json',administrative)

# Check preservation against original sealed package (administrative snapshots are deliberately versioned).
orig=json.loads((T/(P+'output_manifest.json')).read_text(encoding='utf-8'))
pres=[]
for a in orig['artifacts']:
    f=ROOT/a['path'] if a['role']!='ADMINISTRATIVE_POINT_IN_TIME' else O/(Path(a['path']).name+'.before_review')
    pres.append(dict(path=a['path'],role=a['role'],unchanged=sha(f)==a['sha256'] and f.stat().st_size==a['bytes']))
assert all(x['unchanged'] for x in pres)
write_json(O/'protected_package_post_review.json',pres)

# Concise Desktop evidence receipt; no local absolute paths or patient identifiers.
source_rows=pd.read_csv(O/'source_concentration_audit.csv')
source_rows=source_rows[source_rows.cluster.isin([2,3,4])][['cluster','n','max_source','n_max_source','max_fraction','other_sources_n']]
payload=dict(schemaVersion=1,items=[
 dict(id='phase-b-decision',title='Phase B：带限制接受工作分区',queries=[dict(id='partition',source=dict(label='GSE253903 Phase B frozen plan and Controller review',
   files=[P+'controller_acceptance_v1.md',P+'reviewed_v1_freeze.json'],caveats=['接受的是七群工作分区和宽RNA描述，不是七种纯亚型或Tpex身份。']),
   summary='Core 2698、extended 4088、boundary 617保持不变；SNN res0.4工作分区接受。')]),
 dict(id='source-concentration',title='C2/C3/C4来源集中限制',queries=[dict(id='source-counts',source=dict(label='Existing core cell metadata and source audit',
   files=['source_concentration_audit.csv','source_marker_split_audit.csv'],filters=['GSE253903 frozen core only'],
   caveats=['GSM不是已核实的独立患者；其余来源合并描述不构成独立复现。']),columns=list(source_rows.columns),rows=source_rows.to_dict(orient='records'),
   preview=dict(kind='aggregate',note='三个重点cluster的现有逐细胞导出复算。',totalRows=3))]),
 dict(id='c6-mixed-rna',title='C6：保留20细胞，生物学解释HOLD',queries=[dict(id='c6',source=dict(label='C6 existing canonical and descriptive marker evidence',
   files=['C6_existing_cell_evidence.csv','C6_existing_top_marker_evidence.csv'],
   caveats=['未补读逐细胞mural表达；原因不能确定为doublet、ambient RNA或其他机制。']),
   summary='20细胞/6来源有T/CD8与多基因mural RNA证据；保留原入口，不作纯CD8参考或Tpex依据。')])])
write_json(O/'sources_receipt.json',payload)

files=[p for p in O.rglob('*') if p.is_file()]
files += [fp,cp,T/(P+'cluster_decisions_reviewed_v1.csv'),report,ROOT/'scripts/atlas/HUMAN_GSE253903_phaseB_controller_review_v1.py',Path(__file__)]
write_json(O/'controller_output_manifest.json',dict(status='CONTROLLER_ACCEPTANCE_SEALED',artifacts=[record(p) for p in sorted(set(files))]))
print(json.dumps(dict(status=freeze['controller_verdict'],freeze=record(fp),cluster_sidecar=record(cp),protected_artifacts=len(pres)),ensure_ascii=False,indent=2))
