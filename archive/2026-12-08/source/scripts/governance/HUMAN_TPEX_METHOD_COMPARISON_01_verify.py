"""Read-only reconciliation of existing rule flags; no expression reads or rescoring."""
from pathlib import Path
import csv, json, hashlib
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/sources/HUMAN-TPEX-METHOD-COMPARISON-01_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,x):
    b=json.dumps(x,ensure_ascii=False,indent=2).encode()
    if p.exists(): raise RuntimeError('Refuse overwrite '+str(p))
    p.write_bytes(b)
ip=ROOT/'results/tables/atlas_CD8_identity01_candidate_cell_working_classes.csv'
sp=ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv'
pre={str(p):sha(p) for p in [ip,sp]}
rows=load(ip); state=load(sp); idx={r['barcode']:r for r in state}
assert len(idx)==len(state)==16323
assert len({r['barcode'] for r in rows})==len(rows)
max_delta=0; mismatch=0
for r in rows:
    s=idx[r['barcode']]
    max_delta=max(max_delta,abs(float(r['score_activation_dysfunction_context'])-float(s['score_activation_dysfunction_context'])))
    flag=float(s['score_activation_dysfunction_context'])>=.70 and float(s['hits_activation_dysfunction_context'])>=3
    mismatch+=flag!=(r['flag_dysfunction_context']=='TRUE')
assert max_delta<1e-12 and mismatch==0
marked=[r for r in rows if r['candidate_main']=='TRUE' and r['flag_dysfunction_context']=='TRUE']
allowed={'activated_CD8_overlap','memory_preserving_candidate_context_sparse'}
rec={'scope':'EXISTING_CSV_FLAG_JOIN_ONLY_NO_RESCORING','state_rows':len(state),'identity_rows':len(rows),'max_context_score_delta':max_delta,'flag_disagreements':mismatch,'main_dysfunction_flag_n':len(marked),'existing_classes':dict(Counter(r['working_class'] for r in marked)),'allowed_class_among_flagged':sum(r['working_class'] in allowed for r in marked),'max_context_in_allowed_classes':max(float(r['score_activation_dysfunction_context']) for r in rows if r['working_class'] in allowed),'interpretation':'HIGH_CONFIDENCE_BRANCH_UNREACHABLE_UNDER_UNCHANGED_09_10_RULE_CHAIN','counterfactual_membership_recomputed':False,'RDS_reads':0,'STATUS_modified':False,'pre_post':[{ 'path':p,'sha256_pre':h,'sha256_post':sha(Path(p)),'same':h==sha(Path(p))} for p,h in pre.items()]}
assert len(marked)==12 and rec['allowed_class_among_flagged']==0
save(OUT/'rule_chain_verification.json',rec)
inputs=json.loads((OUT/'source_manifest.json').read_text(encoding='utf-8'))
preserve=[]
for r in inputs:
    if r.get('mode')=='read_only_input':
        p=Path(r['file']); preserve.append({'path':str(p),'before':r['sha256'],'after':sha(p),'same':r['sha256']==sha(p)})
assert all(r['same'] for r in preserve)
artifacts=[*OUT.iterdir(),ROOT/'reports/HUMAN-TPEX-METHOD-COMPARISON-01_controller_review_v1.md',ROOT/'reports/HUMAN-TPEX-METHOD-COMPARISON-01_method_evidence_v1.md',Path(__file__).resolve(),ROOT/'scripts/governance/HUMAN_TPEX_METHOD_COMPARISON_01_source_review.py']
pdf=Path(r'C:/Users/CYZ20/Desktop/project/参考文献PDF_汇总/2023 Liu Progenitor-like exhausted SPRY1+CD8+ T cells potentiate responsiveness to neoadjuvant PD-1 blockade in esophageal squamous cell carcinoma.pdf')
manifest={'status':'READ_ONLY_REVIEW_COMPLETE','date':'2026-09-11','preserved_control_files':preserve,'existing_csv_pre_post':rec['pre_post'],'source_pdf':{'path':str(pdf),'sha256':sha(pdf),'pages_read':'25-27'},'artifacts':[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in artifacts if p.is_file()],'limitations':['Cai supplementary methods PDF unavailable; detailed supplementary parameters not certified','Xue publisher full text unavailable; reference suitability not certified','Liu SC_geneSets notebook retrieval timed out; clustering code was read','Initial source fetch failed on network timeout; cached completed files reused; no scientific execution']}
save(ROOT/'results/tables/HUMAN-TPEX-METHOD-COMPARISON-01_review_manifest_v1.json',manifest)
print(json.dumps({'status':manifest['status'],'artifacts':len(manifest['artifacts']),'controls_preserved':len(preserve),'rule_chain':rec},ensure_ascii=False))
