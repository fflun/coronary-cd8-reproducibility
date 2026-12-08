from pathlib import Path
import json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2];TAG='LUO_AUTHOR_CODE_RUN_v1';RUN=ROOT/'results'/TAG/'run01';D=RUN/'remote'
REPORT=ROOT/'reports/作者代码参数独立重跑_20261025_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert json.loads((D/'science_exit.json').read_text(encoding='utf-8'))['exit_code']==0
qa=json.loads((RUN/'validation_receipt.json').read_text(encoding='utf-8'));assert qa['status']=='NUMERIC_AND_FILE_QA_PASS'
assert json.loads((RUN/'visual_review.json').read_text(encoding='utf-8'))['status']=='VISUAL_REVIEW_PASS'
assert json.loads((RUN/'report_receipt.json').read_text(encoding='utf-8'))['status']=='REPORT_LINKS_PASS'
check_old=[]
prior=ROOT/'results/LUO_CODE_ARCHIVE_REVIEW_v1/run01/preserved_inputs.json'
for x in json.loads(prior.read_text(encoding='utf-8')):
 if x['path'] in ['PROJECT_CURRENT.md','STATUS.md']:continue
 assert sha(ROOT/x['path'])==x['sha256'];check_old.append(x)
admin=RUN/'administrative_closeout_before';admin.mkdir(exist_ok=False)
for name in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(ROOT/name,admin/name)
msg='''## 当前交付：2026-10-25 用户提供罗论文代码参数独立重跑完成

LUO_AUTHOR_CODE_RUN_v1/run01完成：600合成细胞预检通过后，固定16,323个既有CD8细胞/13,777基因，从RNA counts重算3000HVG、全基因ScaleData、PCA50、Harmony50（sample_batch）、前25维邻居图。resolution1.2/7.5分别19/69簇；umap-learn的15邻居/0.2/200轮和30邻居/0.3/200轮均完成，正式exit0。未按作者小鼠簇号或UMAP坐标删细胞，未手工合并或更新正式注释。

已验证：布局改变但主体仍连接，没有整体变成分离孤岛。固定旧标签二维轮廓系数0.2582→0.1199/0.1099；同旧簇k20近邻79.73%→65.12%/61.85%。反用新19簇标签，新布局对新分群支持提高，不能因此断定新流程全面更差。高维邻居重叠39.70%；旧C7有1007/1108（90.9%）进入新A6（1105细胞），五个记忆归巢marker仍一致支持；旧C9有304/377进入A10但仅占该群36.5%。不构成功能身份认证。

版本/边界：Seurat5.6.0/Harmony2.0.5/umap-learn0.5.12；当前Harmony默认自动lambda、max_iter10，科学日志4轮后收敛。源代码未固定的历史默认不冒称一致；小鼠T/NK入口与现有人源CD8不同，作者删簇、手工合并和坐标筛选未执行。4CPU/24GiB，双UMAP worker各单线程。

交付：5PNG+5PDF、两套新坐标、19/69簇标签、45-marker样本批次描述效应、交叉映射和参数回执；57项远端导出SHA、5414项数值/文件检查通过，5PNG目视及5PDF结构可读性通过，HTML27链接检查通过（未声称浏览器实测）。父RDS/counts及8项父导出保全，旧正式科学文件不变；行政状态更新前快照已保留。

[新旧UMAP与全部图件](reports/作者代码参数独立重跑_20261025_v1/00_新旧UMAP对照.html) · [结果与参数说明](reports/作者代码参数独立重跑_20261025_v1/结果与参数说明.md)。

待验证：作者历史版本/最终父对象及过滤名单，新状态生物身份、独立供体支持，以及连续结构的生物与技术贡献。建议先以稳定多marker/样本证据整理状态，不为分离外观继续删细胞或调参；无新阶段自动启动。本轮完成，旧结果及正式注释保留。

'''
p=ROOT/'PROJECT_CURRENT.md';p.write_text(msg+p.read_text(encoding='utf-8'),encoding='utf-8')
p=ROOT/'STATUS.md';p.write_text(p.read_text(encoding='utf-8')+'\n\n'+msg,encoding='utf-8')
up=json.loads((D/'upstream_complete.json').read_text(encoding='utf-8'))
objects=dict(remote_RDS='/home/data/t130627/coronary_Tcell/atlas/results/LUO_AUTHOR_CODE_RUN_v1/run01/author_code_comparison.rds',sha256=up['object_sha256'],contents='Upstream Seurat object with author_r12/author_r75 labels; final UMAP coordinates exported separately as CSV',local_UMAPs=[str(p.relative_to(ROOT)) for p in (D/'embeddings').glob('*.csv')])
(RUN/'scientific_object_locations.json').write_text(json.dumps(objects,ensure_ascii=False,indent=2),encoding='utf-8')
paths=list(REPORT.rglob('*'))+list((ROOT/'results/figures'/TAG).glob('*'))+list((ROOT/'results/tables'/TAG).glob('*'))
manifest=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths if p.is_file()]
(RUN/'delivery_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'delivery_complete.json').write_text(json.dumps(dict(status='COMPLETE',date='2026-10-25',scientific_execution='PASS',numeric_checks=qa['checks'],marker_rows=qa['markers_compared'],figures_png=5,figures_pdf=5,visual_review='PASS',old_scientific_files_rechecked=check_old,administrative_updates_snapshotted=True,formal_annotation_changed=False,coordinate_filter=False,delivery_files=len(manifest),new_stage_started=False),ensure_ascii=False,indent=2),encoding='utf-8')
print('Delivery COMPLETE; old scientific files preserved; administrative update snapshotted.')
