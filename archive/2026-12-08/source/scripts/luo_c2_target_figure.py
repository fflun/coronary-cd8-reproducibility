"""Display the human Luo Fig 3.11 cluster criteria on the frozen coronary branch."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import pandas as pd

root = Path(__file__).resolve().parents[1]
tables = root / "results/tables"
clusters = pd.read_csv(tables / "LUO_PURE_ENTRY_v1/LUO_CD8AB_cluster_summary.csv").sort_values("TCF7_pct")
panel = pd.read_csv(tables / "LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv").set_index("definition")
c2 = clusters.iloc[-1]
assert len(clusters) == 11 and c2.short_id == "C2" and c2.cells == 2440
assert clusters.cells.sum() == 16657 and c2.samples_any == 26 and c2.samples_ge10 == 25
qc = panel.loc["Def1_Luo_Cluster_C2_Pure"]
assert qc.cells == 2153
for face in ["msyh.ttc", "msyhbd.ttc"]:
    font_manager.fontManager.addfont(str(Path("C:/Windows/Fonts") / face))
plt.rcParams.update({"font.family":"Microsoft YaHei","pdf.fonttype":42,"font.size":12})
fig = plt.figure(figsize=(12.6,7.2))
def label(x,y,txt,size=12,color="#263c46",bold=False):
    fig.text(x,y,txt,va="center",fontsize=size,color=color,weight="bold" if bold else "normal")
label(.055,.935,"参照罗论文的人源转录特征，冠脉 C2 是 stem-like CD8 T 目标群",22,bold=True)
label(.055,.865,"罗图 3.11 的依据为 CD8 亚群重聚类后，某簇 TCF7 检出比例最高，同时表达 CCR7、SELL 和 CD44。",12)
label(.055,.755,"同层 11 个 CD8 簇的 TCF7 检出率",14,bold=True)
ax=fig.add_axes([.095,.21,.35,.49])
ax.barh(clusters.short_id,clusters.TCF7_pct,color=["#bacbd1"]*10+["#137c73"],height=.62)
ax.set(xlim=(0,75),xticks=[0,20,40,60],xlabel="簇内检出细胞（%）")
for side in ax.spines.values(): side.set_visible(False)
ax.tick_params(length=0)
ax.text(c2.TCF7_pct+1,10,f"{c2.TCF7_pct:.1f}%",va="center",color="#11665e",size=11)
label(.52,.755,"C2 的群体 marker 与样本支持",14,bold=True)
for j,gene in enumerate(["TCF7","CCR7","SELL","CD44"]):
    x=.52+j*.105
    label(x,.655,gene,13)
    label(x,.595,f"{c2[gene+'_pct']:.1f}%",17,"#137c73",True)
label(.52,.485,"2,440 / 16,657 个 CD8 细胞属于 C2（14.65%）。",13,bold=True)
label(.52,.419,"26 个样本批次均可见，25 个批次各有至少 10 个。")
label(.52,.327,"增加项目蛋白质控后，目标群为 2,153 / 15,973。")
label(.52,.26,"其中 704 个 CD69/CD95 双高细胞用于群内细分。")
label(.055,.106,"定义来自罗论文人颈动脉图 3.11；本图数据来自人冠脉 GSE314596。左图与四个百分比均取自蛋白质控前同一 RNA 聚类。",10)
label(.055,.055,"来源：罗仁飞学位论文印刷页 32–34；LUO_PURE_ENTRY_v1 与 LUO_DISCOVERY_REFINEMENT_v1 冻结表。2026-11-24",9)
dest=root/"results/figures/LUO_C2_TARGET_20261124_v1"
dest.mkdir(parents=True,exist_ok=True)
for ext in ["pdf","png"]:
    fig.savefig(dest/("罗定义的冠脉C2目标群."+ext),dpi=300)
plt.close(fig)
