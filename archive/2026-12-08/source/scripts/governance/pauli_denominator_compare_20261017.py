"""Read existing membership CSVs; summarize entry provenance without expression or A/B computation."""
from pathlib import Path
import csv,json,hashlib
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_PAULI_CLINICAL_01_v1'
def read(s):return list(csv.DictReader((ROOT/s).open(encoding='utf-8-sig')))
corepath='results/tables/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_PhaseA_v1_core_proposal.csv'
overlaypath='results/tables/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1_cell_evidence_overlay.csv'
ledgerpath='results/tables/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv'
core=read(corepath);overlay=read(overlaypath);ledger=read(ledgerpath)
layers=[('473 v1 core',core,corepath,473),('419 R1',[r for r in overlay if r['cb_R1']=='True'],overlaypath,419),('647 R2',[r for r in overlay if r['cb_R2']=='True'],overlaypath,647),('752 broad Plaque',[r for r in ledger if r['condition']=='Plaque' and r['broad_entry_accepted']=='True'],ledgerpath,752),('798 author Plaque',[r for r in ledger if r['condition']=='Plaque'],ledgerpath,798)]
stable={'CAR1','CAR3','CAR5','CAR6','CAR11','CAR13','CAR17'}
rules=[
 '作者high-level T域；CD3D/E/G至少1 + TRAC/TRBC1/2至少1 + CD8B检出；原多基因反谱系冲突全阴性。作者低层CD8不是必需；不含记忆/前体评分筛选。',
 '适配P1同多家族T+CD8B；既有冲突和新增NK影子警示均不触发；作者CD8或未指定亚型增殖T语境一致。',
 'R1并入作者CD8上下文P2：不满足P1、6个T基因至少2个不同基因检出且CD8A或B检出；无旧/影子冲突。',
 '作者high-level T且low-level CD8_TEM/TEFF；必要字段可评价且无旧/影子多基因冲突。包括正向谱系证据不足P3；从1742全组织宽入口取Plaque。',
 '仅作者high-level T且low-level CD8_TEM/TEFF，取Plaque；未隔离46个冲突警示细胞。']
purposes=['已验收的v1 RNA规则证据层，保留原core；旧配对主终点HOLD，非全部真实CD8认证。','适配直接支持提案；原core未被替换，未认证为新正式入口。','适配分层受限描述/敏感性提案；非新正式core。','2026-10-13批准作者语境宽状态描述；其固定5人799细胞配对记忆分析已完成，不能外推为此全集已有A/B。','发布对象作者注释背景与原始计数；不是项目冻结多marker合格集。']
decisions=['reports/HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_PhaseA_controller_adjudication_v1.md','reports/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_executor_evidence_v1.md','reports/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_executor_evidence_v1.md','reports/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_controller_decision_v1.md','reports/planning/PAULI_CODE_REUSE_20261017_v1/README.md']
summary=[];coverage=[]
for i,(label,r,path,n) in enumerate(layers):
 assert len(r)==n and len({x['cell_key'] for x in r})==n
 pl=[x for x in r if x['condition']=='Plaque']; pts={x['patient'] for x in pl}
 summary.append(dict(layer=label,count=len(r),scope='Plaque+Control' if i<3 else 'Plaque only',all_tissue_patients_nonzero=len({x['patient'] for x in r}),all_tissue_records_nonzero=len({x['original_sample'] for x in r}),Plaque_cells=len(pl),Plaque_patients_nonzero=len(pts),stable_nonzero=len(pts&stable),unstable_nonzero=len(pts-stable),rule=rules[i],category='谱系身份/证据入口，不是记忆或前体候选预筛' if i<3 else '作者注释语境入口，不是A/B候选预筛',AB_already_defined_on_this_full_set='NO；本轮仅有基因覆盖，未分配A/B',original_approved_use=purposes[i],source=path,source_sha256=hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),decision_source=decisions[i]))
 for j in range(1,18):
  p='CAR'+str(j);coverage.append({'layer':label,'patient':p,'stability':'stable' if p in stable else 'unstable','Plaque_count':sum(x['patient']==p for x in pl),'meaning':'existing membership context count; not adopted clinical denominator'})
for name,data in [('denominator_comparison.csv',summary),('denominator_patient_coverage.csv',coverage)]:
 with (OUT/'tables'/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
sources=[corepath,overlaypath,ledgerpath,*decisions,'reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_specification_v1.json']
(OUT/'receipts/denominator_sources.json').write_text(json.dumps([{'path':s,'sha256':hashlib.sha256((ROOT/s).read_bytes()).hexdigest()} for s in dict.fromkeys(sources)],ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps([{k:r[k] for k in ['layer','count','scope','all_tissue_patients_nonzero','all_tissue_records_nonzero','Plaque_cells','Plaque_patients_nonzero','stable_nonzero','unstable_nonzero']} for r in summary],ensure_ascii=False))
