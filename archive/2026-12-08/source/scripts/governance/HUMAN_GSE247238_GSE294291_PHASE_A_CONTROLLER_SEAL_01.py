"""Freeze controller evidence references only; never edit original Phase A outputs."""
from pathlib import Path
from datetime import datetime,timezone
import json,hashlib
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
T='HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
TABLE=ROOT/'results/tables'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01'
OUT=RUN.parent/'controller_review01'
REPORT=ROOT/'reports'/(T+'_PhaseA_controller_adjudication_v1.md')
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rec(p):return dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
def save(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
original=pd.read_csv(TABLE/(T+'_PhaseA_v1_output_manifest.csv'))
assert all(sha(r.path)==r.sha256 for _,r in original.iterrows())
baseline=json.loads((RUN/'input_baseline.json').read_text(encoding='utf-8'))
assert all(sha(r['path'])==r['actual_pre_sha256'] for r in baseline)
decision=TABLE/(T+'_PhaseA_controller_decision_v1.json')
assert not decision.exists(), 'Do not overwrite an existing controller decision'
save(decision,dict(task=T,date_utc=datetime.now(timezone.utc).isoformat(),M0='PASS',
    Phase_A='ACCEPT_WITH_LIMITATIONS_CLOSED_FOR_AUTHORIZED_SCOPE',
    entry_layer_acceptance='REVIEWED_RULE_BASED_RNA_EVIDENCE_LAYERS_ONLY',
    final_representative_CD8_universe_certified=False,
    paired_primary_readiness='HOLD_NO_ELIGIBLE_PRIMARY_PAIRS_UNDER_FROZEN_CORE_RULES',
    core=473,extended_including_core=658,boundary_audit=3746,
    original_membership_changed=False,author_annotation_changed=False,thresholds_changed=False,
    reviewed_layers=[rec(TABLE/(T+'_PhaseA_v1_'+n+'_proposal.csv')) for n in ['core','extended','boundary']],
    original_manifest=rec(TABLE/(T+'_PhaseA_v1_output_manifest.csv')),report=rec(REPORT),
    Phase_B_authorized=False,Phase_C_authorized=False,Tpex_screening_authorized=False,
    next_suggested_action='DESIGN_ONLY_ENTRY_METHOD_ADAPTATION_NO_EXECUTION_AUTHORIZED',
    reason='Existing thresholds yield no eligible primary pairs; label discordance and detection-depth selection remain. No evidence justifies relabeling all HOLD cells as non-CD8.',
    administrative_files_preserved=['PROJECT_CURRENT.md','STATUS.md']))
groups=[
('usefulness','用途与完成度',['M0','entry evidence','patient pairs'],'授权三项交付完成；B/C未启动。'),
('clarity','分析表述清晰度',['author labels','RNA evidence layer','paired readiness'],'三层含义分别裁决。'),
('visual','视觉与交互一致性',['entry coverage PNG','lineage PNG'],'两图目视复核，无交互要求。'),
('source','来源权威与限制',['locked H5AD','frozen rules','versioned patient metadata'],'只接受限定对象来源；原始GSM/发布版本限制保留。'),
('values','数值准确性',['entry counts','boundary counts','patient coverage','raw route diagnostic'],'现成表复算，未重跑表达。'),
('within-chart','图内一致性',['entry coverage PNG','lineage PNG'],'数量、标签、NA与表一致。'),
('source-details','来源明细',['entry coverage PNG','lineage PNG'],'图注注明对象和尺度，表格可追溯。'),
('cross-artifact','跨产物一致性',['report to lists','lists to coverage','manifest to files'],'同版本原包一致。'),
('data-controls','数据质量控制',['composite keys','set algebra','NA semantics'],'键、集合包含/互斥及缺失组织保持；非生物学纯度认证。'),
('conclusions','结论支持',['rules implemented','no eligible pairs','identity limits'],'支持有限结论，不支持生物学阴性。')]
cats=[];units=[]
for cid,label,names,assessment in groups:
    cats.append(dict(id=cid,label=label,applicable=True,assessment=assessment))
    for i,name in enumerate(names):
        units.append(dict(id=f'{cid}-{i}',label=name,kind='component',revision=sha(REPORT),categories={cid:dict(
            checks=[dict(id=f'{cid}-{i}-evidence',state='passed',evidence=['review_calculation_receipt.json','checks.csv',REPORT.name])],findings=[])}))
save(OUT/'coverage_record.json',dict(version=1,artifact=dict(identity=T+' Phase A acceptance',revision=sha(REPORT),view='Authorized M0 + Phase A only'),categories=cats,units=units))
paths=[p for p in OUT.iterdir() if p.is_file()]+[REPORT,decision,Path(__file__),ROOT/'scripts/governance/HUMAN_GSE247238_GSE294291_PHASE_A_CONTROLLER_REVIEW_01.py']
manifest=TABLE/(T+'_PhaseA_controller_review_manifest_v1.csv')
pd.DataFrame([rec(p) for p in paths]).to_csv(manifest,index=False,encoding='utf-8-sig')
save(OUT/'controller_completion.json',dict(utc=datetime.now(timezone.utc).isoformat(),verdict='ACCEPT_WITH_LIMITATIONS',
    manifest=rec(manifest),decision=rec(decision),original_artifacts_verified=len(original),protected_inputs_unchanged=len(baseline),
    original_files_modified=False,Phase_B=False,Phase_C=False,Tpex=False,stopped=True))
print(json.dumps(dict(decision=str(decision),manifest=str(manifest),artifacts=len(paths)),ensure_ascii=False))
