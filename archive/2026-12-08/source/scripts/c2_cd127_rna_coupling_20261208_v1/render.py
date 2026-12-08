from common import *
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
font=FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':font.get_name(),'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white'})
d=pd.read_csv(TAB/'T06_patient_joint_table_primary25.csv');a=pd.read_csv(TAB/'T07_continuous_association_primary_and_companion.csv');models=pd.read_csv(TAB/'T08_explanatory_HC3_models.csv')
ep=['score_STAT5','score_Apoptosis','score_Activation_AP1'];names=['STAT5 相关转录程序','凋亡相关转录程序','激活 / AP1 相关程序']
cols={0:'#3274a1',1:'#c7654e'}
def save(fig,name):
 for ext in ['png','svg','pdf']:fig.savefig(FIG/(name+'.'+ext),dpi=300,bbox_inches='tight')
 plt.close(fig)
def points(ax,y):
 for g,label in [(0,'供体（5人）'),(1,'心衰（20人）')]:
  q=d[d.HF==g];ax.scatter(q.C2_CD127_mean,q[y],s=48,c=cols[g],edgecolors='white',linewidth=.6,label=label,zorder=3)
 ax.set_xlabel('C2 实测 CD127 蛋白（患者均值，CLR）',fontsize=10)
 ax.set_ylabel('C2 RNA 程序分数（患者均值）',fontsize=10);ax.grid(alpha=.15,zorder=0)
 ax.margins(x=.10,y=.15)
fig,axs=plt.subplots(1,3,figsize=(15.5,5.1))
for ax,e,title,letter in zip(axs,ep,names,'ABC'):
 points(ax,e);r=a[(a.predictor=='C2_CD127_mean')&(a.endpoint==e)].iloc[0]
 ax.set_title(f'{letter}  {title}',loc='left',fontweight='bold',fontsize=13,pad=38)
 ax.text(0,1.025,f'Spearman ρ={r.rho:.2f}   P={r.p_spearman:.3f}   q={r.BH_q:.3f}',transform=ax.transAxes,fontsize=10)
axs[0].legend(loc='upper left',frameon=False,fontsize=9)
fig.suptitle('连续 CD127 与 RNA 程序：目前未检出明确的患者级对应关系',x=.06,ha='left',fontsize=17,fontweight='bold',y=1.02)
fig.subplots_adjust(wspace=.33,bottom=.20,top=.80,left=.06,right=.99)
fig.text(.06,.035,'GSE314596｜冻结 C2：2,153 个；本图 25 位患者（5 供体 / 20 心衰）｜每点一位患者\n3 个程序先排除细胞定义相关基因；双侧 Spearman，q 为这 3 项的 BH 校正。版本：20261208_v1',fontsize=9,color='#505050')
save(fig,'Fig01_patient_continuous_CD127_RNA_primary')

fig,axs=plt.subplots(1,2,figsize=(13,7.5));ys=np.array([2,1,0])
for k,(pred,label,color) in enumerate([('C2_CD127_mean','C2 自身 CD127','#3274a1'),('D_mean','同人 C2−GZMK 的 CD127 差','#bd6d3c')]):
 rr=a[a.predictor==pred].set_index('endpoint').loc[ep];off=(k-.5)*.18
 axs[0].errorbar(rr.rho,ys+off,xerr=np.vstack([rr.rho-rr.ci_low,rr.ci_high-rr.rho]),fmt='o',capsize=3,color=color,label=label)
axs[0].set_yticks(ys,names);axs[0].axvline(0,color='#999999',lw=1);axs[0].set_xlim(-.45,1);axs[0].set_xlabel('Spearman ρ 与 95% 患者重抽样区间');axs[0].set_title('A  主分析与同人内部参照',loc='left',fontweight='bold',pad=20)
axs[0].set_ylim(-1.15,2.25);axs[0].legend(loc='lower right',frameon=False,fontsize=10);axs[0].grid(axis='x',alpha=.15)
cl=['#3274a1','#c7654e','#548a68','#80719c'];lab=['未调整','加入心衰分组','再加入 C2b 比例','再加入 RNA 深度']
for k,(model,label,color) in enumerate(zip(['unadjusted','HF_adjusted','HF_plus_composition','HF_plus_RNA_depth'],lab,cl)):
 rr=models[(models.predictor=='C2_CD127_mean')&(models.model==model)].set_index('endpoint').loc[ep];off=(k-1.5)*.13
 axs[1].errorbar(rr.standardized_beta,ys+off,xerr=np.vstack([rr.standardized_beta-rr.ci_low,rr.ci_high-rr.standardized_beta]),fmt='o',capsize=2,color=color,label=label,markersize=5)
axs[1].set_yticks(ys,names);axs[1].axvline(0,color='#999999',lw=1);axs[1].set_xlim(-.7,1.35);axs[1].set_xlabel('连续 C2 CD127 的标准化系数与 95% CI（HC3）');axs[1].set_title('B  解释性模型：并未形成稳定对应',loc='left',fontweight='bold',pad=20)
axs[1].set_ylim(-1.15,2.25);axs[1].legend(loc='lower right',frameon=False,fontsize=9);axs[1].grid(axis='x',alpha=.15)
fig.subplots_adjust(left=.18,right=.98,bottom=.24,top=.85,wspace=.6)
fig.suptitle('辅助分析用于解释组成与分组，不作为否决既有蛋白结果的门槛',fontsize=16,y=.99)
fig.text(.08,.06,'GSE314596｜25 位患者｜A：10,000 次患者配对重抽样，保持 5/20 分组数量；B：OLS，HC3 标准误及 t 区间。\n心衰分组后的两个附加协变量分别加入，不将小队列全部协变量堆入一个模型。版本：20261208_v1',fontsize=9,color='#505050')
save(fig,'Fig02_association_intervals_and_explanatory_models')

old=pd.read_csv(ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv').set_index('endpoint')
g=pd.read_csv(TAB/'T13_program_disease_context_not_replication.csv').set_index('endpoint')
fig,axs=plt.subplots(1,2,figsize=(11,5.7));rng=np.random.default_rng(20261208)
for ax,y,title,ylab in [(axs[0],'D_mean','A  已有主结果：CD127 的相对优势缩小','同人 C2−GZMK 的 CD127 差（CLR）'),(axs[1],'score_STAT5','B  新补充：STAT5 相关程序组间较低','C2 STAT5 程序分数')]:
 for group in [0,1]:
  values=d.loc[d.HF==group,y];x=group+rng.uniform(-.10,.10,len(values));ax.scatter(x,values,color=cols[group],s=48,edgecolors='white',lw=.6,zorder=3)
  ax.plot([group-.17,group+.17],[values.mean()]*2,color='#263442',lw=2.4,zorder=4)
 ax.set_xticks([0,1],['供体（n=5）','心衰（n=20）']);ax.set_xlim(-.5,1.5);ax.set_ylabel(ylab,fontsize=11);ax.set_title(title,fontsize=13,loc='left',fontweight='bold',pad=35);ax.grid(axis='y',alpha=.15);ax.margins(y=.15)
r=old.loc['D_mean'];axs[0].text(0,1.02,f'原 Welch P={r.p_welch:.3f}；原患者置换 P={r.p_studentized_permutation:.3f}',transform=axs[0].transAxes,fontsize=10)
r=g.loc['score_STAT5'];axs[1].text(0,1.02,f'Welch P={r.p_welch:.5f}；3 项组间检验 q={r.BH_q:.4f}',transform=axs[1].transAxes,fontsize=10)
fig.suptitle('同一队列可见两项组间变化，但尚未建立蛋白与 RNA 的连续对应',fontsize=16,y=1)
fig.subplots_adjust(left=.09,right=.98,bottom=.23,top=.79,wspace=.35)
fig.text(.06,.04,'GSE314596｜每点一位患者；横线为组均值。A 复用既有统计，B 为本次同队列辅助比较。\nB 的程序分数来自清理定义基因后的平均归一化 RNA；不是 IL-7 特异信号或 pSTAT5 实测，也不是独立验证。\nRNA 深度与状态组成的影响仍需解释；本图不能证明 CD127 下降导致功能下降。版本：20261208_v1',fontsize=9,color='#505050')
save(fig,'Fig03_existing_protein_and_auxiliary_RNA_group_context')
dump(RUN/'render_done.json',{'status':'PASS','figures':3,'formats':['png','svg','pdf'],'source_tables':'T06,T07,T08,T13 and existing CD127 T05','scientific_computation_repeated':False})
print('Three figure sets rendered')
