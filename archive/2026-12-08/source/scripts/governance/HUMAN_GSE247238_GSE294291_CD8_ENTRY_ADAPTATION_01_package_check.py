"""Bounded QA of already-produced adaptation tables and written report; no rerouting."""
import hashlib
import json
from pathlib import Path
import sys
import re
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import pandas as pd
import numpy as np
TASK='HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01'
RUN=ROOT/'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_ADAPTATION_01_v1/run01'
PRE=TASK+'_v1_'
def read(n): return pd.read_csv(ROOT/'results/tables'/(PRE+n+'.csv'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
d=read('cell_evidence_overlay'); pairs=read('patient_bilateral_coverage')
dec=read('entry_proposal_decision')
assert d.columns.is_unique
assert int(dec.loc[dec.proposal.eq('R1'),'n_cells'].iloc[0])==d.cb_R1.sum()==419
assert int(dec.loc[dec.proposal.eq('R2'),'n_cells'].iloc[0])==d.cb_R2.sum()==647
assert int(dec.loc[dec.proposal.eq('AUTHOR_CONTEXT_ONLY_ENVELOPE'),'n_cells'].iloc[0])==d.cb_author_context_only_envelope.sum()==1742
assert (d.extended_proposal & d.cb_R2).sum()==601
assert (d.extended_proposal & ~d.cb_R2).sum()==57
assert (~d.extended_proposal & d.cb_R2).sum()==46
assert d.loc[d.cb_R2,'patient'].nunique()==17 and d.loc[d.cb_R2,'original_sample'].nunique()==31
report=(ROOT/'reports'/(TASK+'_executor_evidence_v1.md')).read_text(encoding='utf-8')
checks=[]
for line in report.splitlines():
    if not re.match(r'^\|CAR\d+\|',line): continue
    v=line.strip('|').split('|')
    r=pairs[pairs.patient.eq(v[0])].iloc[0]
    for text,col in zip(v[1:],['early_R1','plaque_R1','early_R2','plaque_R2']):
        assert (pd.isna(r[col]) and text=='NA') or (pd.notna(r[col]) and float(text)==r[col]),(v[0],col)
        checks.append(v[0]+'_'+col)
# Independent log-depth summary arithmetic from exported depth columns.
author=d[d.author_CD8]
for r in read('depth_association_summary').to_dict('records'):
    col=r['layer']+'_v1_core_calculated' if r['selection']=='v1_core' else r['layer']+'_R2'
    a=np.log1p(author.loc[author[col],r['variable']]);b=np.log1p(author.loc[~author[col],r['variable']])
    numerator=float(a.mean()-b.mean());denominator=np.sqrt((float(a.var(ddof=1))+float(b.var(ddof=1)))/2)
    assert abs(numerator/denominator-r['SMD'])<1e-12
    checks.append('SMD_'+r['layer']+'_'+r['variable']+'_'+r['selection'])
# Preserve failed attempt file hashes separately, without making them scientific outputs.
arch=[]
for p in sorted((RUN/'failed_diagnosis_attempt01').iterdir()):
    assert p.is_file()
    arch.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),role='FAILED_UNSEALED_ATTEMPT_NOT_FORMAL_RESULT'))
(RUN/'failed_attempt_archive_manifest.json').write_text(json.dumps(arch,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
payload=dict(utc=datetime.now(timezone.utc).isoformat(),status='PASS',patient_table_cells_checked=68,
             SMD_rechecks=8,counts_and_nested_sets='PASS',report_scope='Existing results only',
             report_sha256=sha(ROOT/'reports'/(TASK+'_executor_evidence_v1.md')),
             implementation_sha256=sha(Path(__file__)),rules_changed=False,Phase_B=False,Phase_C=False)
(RUN/'report_and_summary_QA.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps(payload))
