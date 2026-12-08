"""Render the teacher-facing C2 figure from the frozen November 18 tables."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1"
OUT = ROOT / "results/figures/LUO_C2_PAIRED_EVIDENCE_20261124_v1"
OUT.mkdir(parents=True, exist_ok=True)
for face in ["msyh.ttc", "msyhbd.ttc"]:
    font_manager.fontManager.addfont(str(Path("C:/Windows/Fonts") / face))
plt.rcParams.update({"font.family": "Microsoft YaHei", "pdf.fonttype": 42,
                     "axes.unicode_minus": False, "font.size": 11})
ink, mute, teal, rust = "#172f3c", "#4b606e", "#087e78", "#a14a29"
bench = pd.read_csv(SOURCE / "M1_four_definitions_and_substate_benchmark.csv").set_index("definition")
adt = pd.read_csv(SOURCE / "M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv")
adt = adt.loc[adt.contrast.eq("C2b_TrStem_vs_C2a_Naive")].set_index("adt_feature")
cells = pd.read_csv(SOURCE / "M1_pure_cells_6state_DPT_and_FACS.csv.gz")
genes = ["TCF7", "CCR7", "SELL", "CD44"]
features = ["CD45RO", "CD45RA", "DPP4.1", "ITGA6.1", "IL7R.1", "SELL.1"]
protein_labels = ["CD45RO", "CD45RA", "CD26", "CD49f", "CD127", "CD62L"]
groups = ["Def1_Luo_Cluster_C2_Pure", "Def2_C2b_DualModality_TrStem", "Def2a_C2a_Resting_Naive_Control"]
assert bench.loc[groups, "cells"].tolist() == [2153, 704, 1449]
members = cells.loc[cells.refined_6state.str.startswith(("C2a:", "C2b:"))].copy()
members["arm"] = members.refined_6state.str[:3]
counts = members.groupby(["sample_batch", "arm"]).size().unstack(fill_value=0)
pairs = counts.index[counts.min(axis=1).ge(6)]
assert len(pairs) == 21 and len(counts) == 26
panel = members.loc[members.sample_batch.isin(pairs)].groupby(["sample_batch","arm"])[["ADT_" + f for f in features]].mean()
delta = panel.xs("C2b",level="arm") - panel.xs("C2a",level="arm")
pb = pd.read_csv(SOURCE / "M1_PairedPB_C2b_dissection_all.csv.gz")
pb = pb.loc[pb.comparison.eq("PairedPB_C2b_TrStem_vs_C2a_Naive")].set_index("gene")
assert (pb.loc[["TCF7","CCR7","SELL"],"logFC"] < 0).all()
assert (pb.loc[["TCF7","CCR7","SELL"],"FDR"] < .001).all()

fig = plt.figure(figsize=(14,8.1), facecolor="white")
def note(x,y,s,size=11,color=ink,bold=False):
    fig.text(x,y,s,color=color,fontsize=size,weight="bold" if bold else "normal",va="center")
note(.055,.94,"冠脉 TCF7hi CD8 T 细胞中的 CD69 / CD95 双高亚群",25,bold=True)
note(.055,.88,"人冠脉 GSE314596   ·   26 个样本批次   ·   C2 共 2,153 个细胞，其中双高组 C2b 为 704 个，其余 C2a 为 1,449 个",12,mute)
note(.055,.79,"A   罗论文人颈动脉图 3.11 的四个核心基因",15,bold=True)
note(.055,.745,"本队列 RNA 检出率，分母为各列全部细胞",11,mute)
note(.493,.79,"B   同一样本内，双高组还有哪些蛋白差异？",15,bold=True)
note(.493,.745,"每点代表一个样本的平均 CLR 差（C2b − C2a），黑线为 21 个样本的均值",10.5,mute)
ax=fig.add_axes([.055,.34,.37,.35])
ax.set(xlim=(0,4),ylim=(-.6,4.6)); ax.axis("off")
for j,label in enumerate(["C2 整群","C2b 双高","C2a 其余"]):
    ax.text(1.5+j,4,label,ha="center",fontsize=11,color=ink,weight="bold")
for i,gene in enumerate(genes):
    y=3-i
    ax.text(.03,y,gene,va="center",fontsize=14,color=ink,weight="bold")
    for j,group in enumerate(groups):
        v=bench.loc[group,"RNA_"+gene+"_pct"]
        ax.add_patch(plt.Rectangle((1.06+j,y-.37),.88,.74,facecolor=plt.cm.BuGn((v-45)/50),edgecolor="none"))
        ax.text(1.5+j,y,f"{v:.1f}%",ha="center",va="center",color=ink,fontsize=13)
ax=fig.add_axes([.55,.34,.282,.35])
limit=np.ceil((np.abs(delta.to_numpy()).max()+.05)*2)/2
ax.set(xlim=(-limit,limit),ylim=(-.65,5.65),yticks=range(6),yticklabels=protein_labels[::-1])
ax.axvline(0,color="#89969b",lw=1)
ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f"{x:g}"))
for i,feature in enumerate(features):
    y=5-i
    d=delta["ADT_"+feature].to_numpy()
    row=adt.loc[feature]
    assert abs(d.mean()-row.mean_paired_diff_CLR)<.001 and (d>0).sum()==row.pos_donors
    offs=np.linspace(-.185,.185,len(d))[np.random.default_rng(90+i).permutation(len(d))]
    ax.scatter(d,y+offs,color=np.where(d>=0,teal,rust),s=21,alpha=.78,edgecolors="none")
    ax.plot([d.mean()]*2,[y-.25,y+.25],color=ink,lw=2.2)
    ax.text(1.04,y,f"{int((d>0).sum())}/21",transform=ax.get_yaxis_transform(),ha="left",va="center",color=ink)
    ax.text(1.24,y,f"{row.wilcox_FDR:.3f}",transform=ax.get_yaxis_transform(),ha="left",va="center",color=ink)
ax.text(1.04,5.7,"C2b 更高",transform=ax.get_yaxis_transform(),size=10,color=mute)
ax.text(1.24,5.7,"FDR",transform=ax.get_yaxis_transform(),size=10,color=mute)
for side in ["top","right","left"]: ax.spines[side].set_visible(False)
ax.spines["bottom"].set_color("#a5b1b3"); ax.tick_params(length=0,labelcolor=mute,pad=5)
ax.set_xlabel("蛋白表达差（CLR）",color=mute,labelpad=2)
note(.055,.24,"双高组的 CD45RO 在 20/21 个样本中更高；TCF7、CCR7、SELL 的样本配对 RNA 表达反而更低。",15,teal,True)
note(.055,.178,"定义来源    罗以簇内 TCF7 相对高检出并结合 CCR7、SELL、CD44 命名。本文把颈动脉定义迁移到冠脉；CD69 / CD95 双高为项目追加的蛋白分组。",10.3)
note(.055,.126,"配对方法    每组各至少 6 个细胞，26 个样本中 21 个可配对。右图六种蛋白均未用于 C2b 分组；FDR 为对该比较的全蛋白面板进行 BH 校正后的 Wilcoxon 检验结果。",9.7,mute)
note(.055,.081,"RNA 核验    三个基因的方向另由配对样本汇总的 edgeR 分析支持（均 FDR < 0.001）。表型支持记忆相关差异，功能性干性仍待验证。",10,mute)
note(.055,.034,"来源    罗仁飞学位论文图 3.11（印刷页 32–34）及项目 2026-11-18 冻结表    ·    2026-11-24 制图 v1",9,mute)
for ext in ["png","pdf"]:
    fig.savefig(OUT/("冠脉C2样本配对证据图."+ext),dpi=300)
plt.close(fig)
