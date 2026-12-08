"""Copy the sealed independent task into a new project result directory only."""
from pathlib import Path
import json,hashlib,shutil
from datetime import datetime,timezone
import pandas as pd
from g314596_paga_control import W,ROOT,sha
manifest=pd.read_csv(W/'DELIVERY_MANIFEST.csv');seal=json.loads((W/'receipts/final_seal.json').read_text());assert seal['status']=='GSE314596_EXECUTION_COMPLETE_QC_PASS'
dest=ROOT/'results/HUMAN_GSE314596_PAGA_DPT_01_v1';dest.mkdir(exist_ok=True)
expected=set(manifest.file)|{'DELIVERY_MANIFEST.csv'}
unexpected=[str(p.relative_to(dest)).replace('\\','/') for p in dest.rglob('*') if p.is_file() and str(p.relative_to(dest)).replace('\\','/') not in expected]
assert not unexpected,unexpected
free=shutil.disk_usage(dest).free;required=sum(int(x.bytes) for x in manifest.itertuples() if not (dest/x.file).exists());assert free>required+1000000000
for x in manifest.itertuples():
    source=W/x.file;target=dest/x.file;assert sha(source)==x.sha256
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.exists():assert sha(target)==x.sha256
    else:shutil.copy2(source,target)
    assert sha(target)==x.sha256
target=dest/'DELIVERY_MANIFEST.csv'
if target.exists():assert sha(target)==sha(W/'DELIVERY_MANIFEST.csv')
else:shutil.copy2(W/'DELIVERY_MANIFEST.csv',target)
formal=[]
def copy(source,target):
    target.parent.mkdir(parents=True,exist_ok=True)
    if target.exists():assert sha(target)==sha(source),str(target)
    else:shutil.copy2(source,target)
    formal.append(dict(path=str(target),sha256=sha(target)))
scriptdir=ROOT/'scripts/atlas/HUMAN_GSE314596_PAGA_DPT_01_v1'
for p in (W/'code').rglob('*'):
    if p.is_file() and '__pycache__' not in p.parts:copy(p,scriptdir/p.relative_to(W/'code'))
for name in ['independent_candidate_DPT_summary.csv','independent_six_combination_concordance.csv','window_information_summary.csv','path_DPT_order_diagnostics.csv','selected_path_edge_patient_support.csv']:
    copy(W/'tables'/name,ROOT/'results/tables'/('HUMAN-GSE314596-PAGA-DPT-01_'+name))
for name in ['global_paga_layout_v2.png','root_selection_layout_v2.png','DPT_distribution_and_sensitivity.png']:
    copy(W/'figures'/name,ROOT/'results/figures'/('HUMAN-GSE314596-PAGA-DPT-01_'+name))
report=ROOT/'reports/HUMAN-GSE314596-PAGA-DPT-01_executor_evidence_v1.md'
text='''# GSE314596 PAGA/DPT 执行完成

13,330 CD8、26 样本/患者单位、11 冻结状态，A1,295/B1,624；k15/30×三根六组合已完成，原冻结输入不变。

两图全部连通，路径一致；六组合秩相关0.910–0.990。主组合 A/B 中位DPT为0.0322/0.0289，但 C8 长尾、C4 未解析枢纽及九条路径最大DPT仍在C6，限制生物方向解释。全部六组合、原始数值、窗口分母、RNA/蛋白图和核验表保留；没有通过改根/删状态获得理想路线。

- [完整实证报告](../results/HUMAN_GSE314596_PAGA_DPT_01_v1/reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md)
- [交付索引](../results/HUMAN_GSE314596_PAGA_DPT_01_v1/README.md)
- [24页主组合读图册](../results/HUMAN_GSE314596_PAGA_DPT_01_v1/figures/GSE314596_PRIMARY_READOUT_v2.pdf)
- [逐文件校验清单](../results/HUMAN_GSE314596_PAGA_DPT_01_v1/DELIVERY_MANIFEST.csv)

状态 EXECUTION COMPLETE / QC PASS / AWAITING CONTROLLER REVIEW。任务止于结构与表达描述，未开展临床、DE、velocity、TCR/ATAC 或下一阶段。
'''
data=text.encode('utf8')
if report.exists():assert report.read_bytes()==data
else:report.write_bytes(data)
formal.append(dict(path=str(report),sha256=sha(report)))
status=ROOT/'STATUS.md';old=status.read_bytes();marker='## 2026-10-17 HUMAN-GSE314596-PAGA-DPT-01 执行完成'
if marker.encode('utf8') not in old:
    addition=('\n\n'+marker+'\n\n冻结13330 CD8/26样本患者单位/11状态/A1295/B1624；六组合完成、独立核验通过。完整报告：reports/HUMAN-GSE314596-PAGA-DPT-01_executor_evidence_v1.md。PAGA两k连通且路径一致；DPT存在C8长尾、C4未解析枢纽及路径端点不等于最大DPT状态的限制，仅描述结构/表达，不声称分化方向。结果、代码、全图册和SHA清单另存results/HUMAN_GSE314596_PAGA_DPT_01_v1；冻结输入未改。任务停止，待统筹审阅。\n').encode('utf8')
    with status.open('ab') as h:h.write(addition)
    assert status.read_bytes().startswith(old)
receipt=dict(utc=datetime.now(timezone.utc).isoformat(),status='DELIVERED_AND_VERIFIED',task='HUMAN-GSE314596-PAGA-DPT-01',dataset='GSE314596',n_cells=13330,n_patients=26,n_states=11,A=1295,B=1624,result_directory=str(dest),manifest_files=len(manifest),manifest_bytes=int(manifest.bytes.sum()),manifest_sha256=sha(target),formal_artifacts=formal,STATUS_old_sha256=hashlib.sha256(old).hexdigest(),STATUS_after_sha256=sha(status),STATUS_history_preserved=True,PROJECT_CURRENT_modified=False,blockers=[])
out=Path(__file__).parent/'HUMAN_GSE314596_PAGA_DPT_01_delivery_receipt.json';assert not out.exists();out.write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps({k:v for k,v in receipt.items() if k!='formal_artifacts'},ensure_ascii=False,indent=2))
