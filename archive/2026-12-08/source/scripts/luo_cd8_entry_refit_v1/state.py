from pathlib import Path
import sys,json,datetime
root=Path(__file__).resolve().parents[2];run=root/'results/LUO_CD8_ENTRY_REFIT_v1/run01'
stage=sys.argv[1]
if stage=='compute':
 text='## 2026-11-07 获批15,687细胞独立H30对照：预检通过、正式计算进行中\n\n用户明确同意15,681比较基线＋6个具体候选。LUO_CD8_ENTRY_REFIT_v1/run01：240合成细胞完整H30/UMAP及成员选择、样本聚合适配预检均exit0；未读真实对象进行预检。正式从55,719个TNK父对象取得已批准名单，13,777基因，共同15,681计数与原对象逐项相同；新聚类13簇，后续UMAP和marker核查进行中。4CPU/24GiB，UMAP单线程，继承冻结H30函数；A/B旧版复用，不更改正式名单、注释或旧结果。历史入口预览及批准前行政快照保留。\n\n'
elif stage=='complete':
 s=json.loads((root/'results/tables/LUO_CD8_ENTRY_REFIT_v1/summary.json').read_text())
 text=f"## 2026-11-07 获批15,687细胞独立H30对照：complete\n\nLUO_CD8_ENTRY_REFIT_v1/run01：15,681比较基线＋6个获批候选，从TNK父对象原始计数独立重算HVG/PCA/Harmony/邻居图/聚类/UMAP，共13簇。合成预检和真实计算exit0；共同计数逐项一致、旧输入前后哈希相同。B/C共同细胞ARI={s['B_C_ARI']:.4f}，k20邻居重叠={s['B_C_k20_overlap']:.2%}。已交付三版图、高维边界、样本marker/来源/QC、细胞流转和6候选定位；正式名单、正式注释及旧结果未改。这是H30方法适配与入口敏感性对照，非完整作者原数据复现。\n\n[报告与图](reports/CD8入口15687独立对照_20261107_v1/00_独立对照.html)。本轮授权已完成；细分状态整合与正式入口变更尚未授权。\n\n"
else:raise ValueError(stage)
marker=run/('state_'+stage+'.json');assert not marker.exists()
p=root/'PROJECT_CURRENT.md';p.write_text(text+p.read_text(encoding='utf-8-sig'),encoding='utf-8')
with (root/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n'+text)
marker.write_text(json.dumps(dict(stage=stage,time=datetime.datetime.now().isoformat()),indent=2))
