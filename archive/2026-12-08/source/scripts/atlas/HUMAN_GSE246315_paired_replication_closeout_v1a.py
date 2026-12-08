"""Seal completed evidence only; no connection, expression computation, or model."""
import HUMAN_GSE246315_paired_replication_control_v1a as c
import numpy as np,pandas as pd,json,shutil
R=c.RUN;T=c.TAB;P=c.TASK
summary=c.rd(T/f'{P}_fixed19_evidence_summary_v1a.csv');valid=summary.P8_logFC.notna()
assert valid.sum()==17 and (summary.loc[valid,'P8_logFC'].abs()<summary.loc[valid,'original_logFC'].abs()).all()
for m in ['P8_depth','LOO_11','U7','U7_depth']:assert (np.sign(summary.loc[valid,m+'_logFC'])==np.sign(summary.loc[valid,'original_logFC'])).all()
assert set(summary.loc[~valid,'gene'])=={'XCL1','XCL2'} and summary.loc[~valid,'reason'].eq('LOW_EXPRESSION').all()
assert c.rd(T/f'{P}_numeric_QA_v1a.csv')['pass_'].all()
assert len(c.check_inputs())==64
f=c.load(R/'v1a_authorization_and_freeze.json')
assert all(c.sha(c.ROOT/x['path'])==x['sha256'] for x in f['amendment'])
old=(c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1a.R').read_text(encoding='utf-8')
new=(c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R').read_text(encoding='utf-8')
assert new==old.replace("gzfile(file.path(inp,'all_counts.csv.gz'))","gzfile(file.path(inp,'all_counts.csv.gz'),open='rt')")
ret=c.load(R/'numeric_return_v1a.json');assert ret['exit']['exit']==0 and ret['complete'] and ret['active']==[] and ret['stderr']==''
assert len(list((R/'remote_final/analysis').glob('*/fit_receipt.json')))==12
for x in ret['files']:p=R/'remote_final'/x['path'];assert p.stat().st_size==x['bytes'] and c.sha(p)==x['sha256']
checks=dict(status='VISUAL_QA_PASS',figures=3,review='All final PNGs inspected; full19 and NA visible; shared scatter axes; patient and branch labels legible; figure1 FDR moved out of plot, draft retained; no data changed')
c.put(R/'visual_QA_v1a.json',checks)
for name in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(c.ROOT/name,R/(name+'.execution_complete_snapshot'))
scientific=[c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_v1b.R',c.ROOT/'scripts/atlas/HUMAN_GSE246315_paired_replication_io_repair_v1b.py']
c.put(R/'technical_code_provenance_v1b.json',dict(scientific_design='v1 + authorized v1a QL-order erratum',engineering_only='v1b differs from v1a solely explicit rt gzip opening; verified exact text substitution',files=[dict(path=str(p.relative_to(c.ROOT)),bytes=p.stat().st_size,sha256=c.sha(p)) for p in scientific]))
c.put(R/'completion_receipt_v1a.json',dict(at=c.now(),status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',fits=12,synthetic_M0_checks=12,numeric_QA=209,input_integrity=64,amendment_integrity=4,remote_artifacts=122,figures=3,scientific_scope_unchanged_except_authorized_QL_order=True,new_analysis_authorized=False,manifest=str(T/f'{P}_output_manifest_v1a.csv')))
c.t.log('EXECUTION_COMPLETE_STOPPED',fits=12,frozen_inputs=64,awaiting_controller_review=True)
shutil.copy2(R/'execution.jsonl',R/'execution.complete_v1a.sealed.jsonl')
paths=list(R.rglob('*'))+list(T.glob(P+'_*_v1a.csv'))+list((c.ROOT/'results/figures').glob(P+'_*_v1a.*'))+list((c.ROOT/'scripts/atlas').glob('HUMAN_GSE246315_paired_replication*'))+[c.ROOT/f'reports/{P}_executor_evidence_v1a.md',c.ROOT/f'reports/tasks/{P}_QL_order_erratum_v1a.md']
paths=sorted(set(p for p in paths if p.is_file() and '__pycache__' not in p.parts))
manifest=T/f'{P}_output_manifest_v1a.csv';assert not manifest.exists()
rows=[dict(path=p.relative_to(c.ROOT).as_posix(),bytes=p.stat().st_size,sha256=c.sha(p),role='FORMAL_TABLE' if p.parent==T else 'FIGURE' if p.parent.name=='figures' else 'EVIDENCE_OR_CODE') for p in paths]
pd.DataFrame(rows).to_csv(manifest,index=False)
for x in c.rd(manifest).to_dict('records'):p=c.ROOT/x['path'];assert p.stat().st_size==x['bytes'] and c.sha(p)==x['sha256']
c.put(R/'final_manifest_verification_v1a.json',dict(at=c.now(),status='ALL_PASS',records=len(rows),manifest_sha256=c.sha(manifest),manifest_bytes=manifest.stat().st_size,policy='Manifest and this verifier excluded from self-reference; prior failures retained and distinguished from successful final numeric run',sealed_log_equal=c.sha(R/'execution.jsonl')==c.sha(R/'execution.complete_v1a.sealed.jsonl')))
print(json.dumps(dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',records=len(rows),manifest_sha256=c.sha(manifest)),indent=2))
# Sanitized inline provenance. No local absolute paths or unrelated records.
source=dict(schemaVersion=1,items=[dict(id='paired-replication',title='GSE246315：固定19基因的患者内复现结果',queries=[dict(id='fixed19-evidence',source=dict(label='GSE246315配对复现v1a',files=[f'{P}_fixed19_evidence_summary_v1a.csv',f'{P}_executor_evidence_v1a.md'],filters=['8位患者主比较','同患者、适配IL7R背景','固定19报告基因；BH校正家族853'],caveats=['17个可评价基因同向，不等于每位患者均同向；2个低表达基因不可评价。','效应普遍减弱，深度和状态迁移限制仍在；不是Tpex身份确证。']),columns=['gene','P8_logFC','P8_FDR_fixed853','evidence_grade'],rows=json.loads(summary[['gene','P8_logFC','P8_FDR_fixed853','evidence_grade']].to_json(orient='records')),methods=[dict(language='calculation',code='17/19 evaluable; 17/17 same direction; 4/17 same direction and FDR_fixed853 < 0.05. Eight patients are independent units; genes are not independent patient replicates.')])])])
c.put(R/'inline_sources_v1a.json',source)
