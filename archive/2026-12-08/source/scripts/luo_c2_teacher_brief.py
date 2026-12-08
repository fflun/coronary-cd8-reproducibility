"""Three-page figure brief compiled from existing GSE314596 result tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib import font_manager

root = Path(__file__).resolve().parents[1]
table = root / 'results/tables'
out = root / 'reports/导师图解与AntiGravity复核_20261124_v1'
out.mkdir(exist_ok=True, parents=True)
for f in ['msyh.ttc', 'msyhbd.ttc']:
    font_manager.fontManager.addfont(str(Path('C:/Windows/Fonts') / f))
plt.rcParams.update({'font.family':'Microsoft YaHei','pdf.fonttype':42,'font.size':13,'axes.unicode_minus':False})
ink,muted,green,blue,grey='#19333c','#51646a','#007d71','#476c91','#c6d1d6'
def label(fig,x,y,s,size=13,c=ink,bold=False):
    fig.text(x,y,s,va='center',fontsize=size,color=c,fontweight='bold' if bold else 'normal')
def page(title,sub,source):
    f=plt.figure(figsize=(12.7,7.15),facecolor='white')
    label(f,.06,.913,title,25,bold=True)
    label(f,.06,.835,sub,13,muted)
    label(f,.06,.053,'GSE314596  人冠脉   /   '+source+'   /   2026-11-24',9,muted)
    return f
def clean(ax):
    ax.spines[['top','right','left']].set_visible(False)
    ax.spines['bottom'].set_color(grey)
    ax.tick_params(length=0,pad=6,labelcolor=muted)
    ax.set_axisbelow(True)

entry=table/'LUO_PURE_ENTRY_v1'
ref=table/'LUO_DISCOVERY_REFINEMENT_v1'
cell=pd.read_csv(entry/'LUO_CD8AB_16657_cell_annotations.csv.gz')
summary=pd.read_csv(entry/'LUO_CD8AB_cluster_summary.csv').sort_values('TCF7_pct',ascending=False)
c2=cell.new_cluster.eq('LUO_V1_C2')
row=summary.iloc[0]
assert len(cell)==16657 and c2.sum()==2440 and row.short_id=='C2'
with PdfPages(out/'导师汇报_冠脉C2三张图.pdf') as pdf:
    f=page('参照罗论文，冠脉 C2 符合 stem-like CD8 T 转录特征','先从 T/NK 细胞中筛出 16,657 个 CD8 T，再重聚类为 11 簇。入口为项目适配，命名参照罗图 3.11。','LUO_PURE_ENTRY_v1，RNA 聚类与簇内检出率')
    ax=f.add_axes([.055,.20,.44,.52])
    for mask,col,sz in [(~c2,grey,2),(c2,green,3)]:
        ax.scatter(cell.loc[mask,'LUOUMAP_1'],cell.loc[mask,'LUOUMAP_2'],s=sz,c=col,rasterized=True,linewidths=0)
    ax.set_aspect('equal',adjustable='datalim');ax.axis('off')
    label(f,.065,.744,'原始 UMAP 坐标，绿色为 C2',14,bold=True)
    label(f,.54,.744,'C2 内 RNA 检出率',14,bold=True)
    ax=f.add_axes([.61,.275,.29,.385])
    gs=['TCF7','CCR7','SELL','CD44'];vals=[row[g+'_pct'] for g in gs]
    ax.barh(gs,vals,color=[green,'#70a69b','#70a69b','#70a69b'],height=.58);ax.invert_yaxis()
    ax.set_xlim(0,90);ax.set_xticks([0,25,50,75]);clean(ax)
    for i,v in enumerate(vals): ax.text(v+1,i,f'{v:.1f}%',va='center',color=ink)
    label(f,.54,.206,'TCF7 在 11 簇中检出率最高。',14,green,True)
    label(f,.06,.12,'C2 共 2,440 个细胞（14.65%），26 个样本批次均可见。部分区域在图上相连，多 marker 仍支持群体注释。',13)
    pdf.savefig(f,dpi=230);plt.close(f)

    f=page('整个 C2 是目标群，C2b 是其中的蛋白双高亚群','经项目蛋白质控，保留 2,153 个 C2。下图使用未参与 CD69 / CD95 分组的蛋白核对两组差异。','LUO_DISCOVERY_REFINEMENT_v1，同一样本内配对，两组各至少 6 个细胞')
    ax=f.add_axes([.06,.39,.32,.20]);ax.set_xlim(0,2153);ax.set_ylim(-1,1);ax.axis('off')
    ax.barh(0,704,color=green,height=.95);ax.barh(0,1449,left=704,color='#d6e1e4',height=.95)
    ax.text(352,0,'704',ha='center',va='center',color='white',fontsize=19,weight='bold')
    ax.text(1428,0,'1,449',ha='center',va='center',color=ink,fontsize=19,weight='bold')
    label(f,.06,.69,'按本项目新增的蛋白条件细分',14,bold=True)
    label(f,.06,.337,'绿色   C2b，CD69 和 CD95 均高',13,green,True)
    label(f,.06,.263,'灰色   C2a，其余 C2 细胞',13)
    label(f,.49,.69,'21 个可配对样本中，多少个在 C2b 更高？',14,bold=True)
    d=pd.read_csv(ref/'M1_ADT279_paired_C2b_vs_C2a_and_Effector.csv')
    d=d[d.contrast.eq('C2b_TrStem_vs_C2a_Naive')].set_index('adt_feature')
    ax=f.add_axes([.58,.235,.36,.40]);ax.set(xlim=(-.6,20.6),ylim=(-.6,4.6));ax.axis('off')
    for i,(key,name) in enumerate([('CD45RO','CD45RO'),('DPP4.1','CD26'),('ITGA6.1','CD49f'),('IL7R.1','CD127'),('CD45RA','CD45RA')]):
        n=int(d.loc[key,'pos_donors']);assert d.loc[key,'n_paired_donors']==21
        ax.scatter(np.arange(21),[4-i]*21,s=36,c=[green]*n+['#d6e1e4']*(21-n))
        ax.text(-1,4-i,name,ha='right',va='center',color=ink);ax.text(21,4-i,str(n)+'/21',ha='left',va='center',color=ink,fontsize=12)
    label(f,.06,.12,'CD45RO 在 20/21 个样本中更高，支持 C2 内部存在可重复的记忆相关表型差异。功能性自我更新仍待验证。',13)
    pdf.savefig(f,dpi=230);plt.close(f)

    f=page('三组样本的 C2 比例未见明确差异','每个点代表一个冠脉样本。比例按该样本 RNA 入口中的全部 CD8 T 细胞计算，横线为组内中位数。','LUO_PURE_ENTRY_v1 与 LUO_NICHE_REGULON_CLOSURE_v1，临床关联为探索性结果')
    d=pd.read_csv(entry/'donor26_TCF7hi_proportions_and_clinical.csv')
    ax=f.add_axes([.11,.23,.42,.45]);clean(ax)
    for i,(group,color) in enumerate([('Donor',blue),('NICM','#689a99'),('ICM','#a86444')]):
        dd=d.loc[d.HF_group.eq(group),'LUO_CD8AB_TCF7hi_pct'].sort_values().to_numpy()
        offs=np.random.default_rng(21+i).uniform(-.12,.12,len(dd))
        ax.scatter(i+offs,dd,s=35,color=color,alpha=.85)
        med=np.median(dd);ax.hlines(med,i-.23,i+.23,lw=2.5,color=ink)
        ax.text(i+.25,med,f'{med:.1f}%',va='center',fontsize=10,color=ink)
    ax.set(xlim=(-.48,2.73),xticks=[0,1,2],xticklabels=['供者对照\n5 个样本','非缺血性心肌病\n9 个样本','缺血性心肌病\n12 个样本'],ylabel='C2 占 CD8 T（%）')
    label(f,.60,.64,'三组比例比较',15,bold=True)
    label(f,.60,.545,'P = 0.921',24,green,True)
    label(f,.60,.474,'Kruskal–Wallis 检验，26 个样本',11,muted)
    label(f,.60,.36,'值得复核的临床线索',15,bold=True)
    label(f,.60,.265,'既往心梗与 C2 氧化磷酸化转录评分较低相关。\n心衰样本内调整后，n = 20，P = 0.0135。',12)
    label(f,.06,.12,'下一步先核实样本与临床资料的对应，再检查这条关联能否在其他样本中重复。',14)
    pdf.savefig(f,dpi=230);plt.close(f)
