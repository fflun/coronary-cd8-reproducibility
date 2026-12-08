from common import *
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
font_manager.fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
pat=pd.read_csv(TAB/'T13_patient_scores_and_protein.csv')
gg=pd.read_csv(TAB/'T15_patient_HF_score_comparison.csv').set_index('cytokine')
aa=pd.read_csv(TAB/'T14_patient_CD127_stimulus_associations.csv');aa=aa[aa.predictor=='C2_CD127_mean'].set_index('cytokine')
gs=pd.read_csv(TAB/'T10_GSEA_patient_rank_primary.csv');hf=gs[gs.contrast=='HF_vs_Donor'].copy();hf['cytokine']=hf.Term.str.split('|').str[1];hf=hf.set_index('cytokine')
supp=pd.read_csv(TAB/'T11_GSEA_reference_subtype_full_down_supplement.csv').set_index('Term')
old=pd.read_csv(ROOT/'results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv').set_index('endpoint')
colors={0:'#30789D',1:'#C76C46'};rng=np.random.default_rng(20261208)
def save(fig,name,footer):
 fig.text(.055,.025,footer,fontsize=8,color='#555555',va='bottom')
 for ext in ['png','svg','pdf']:fig.savefig(FIG/(name+'.'+ext),dpi=300,facecolor='white')
 plt.close(fig)
def dots(ax,col):
 for g in [0,1]:
  v=pat.loc[pat.HF==g,col].to_numpy();ax.scatter(g+rng.uniform(-.105,.105,len(v)),v,s=35,color=colors[g],alpha=.86,edgecolor='white',linewidth=.5,zorder=3)
  ax.plot([g-.14,g+.14],[v.mean()]*2,c='black',lw=1.7)
 ax.set_xticks([0,1],['供体对照\nn = 5','心衰\nn = 20']);ax.set_xlim(-.45,1.45)
 ax.grid(axis='y',alpha=.13)
order=['IL-7','IL-2','IL-15','IFN-gamma','IFN-beta'];labs=['IL-7','IL-2','IL-15','IFN-γ','IFN-β']
fig,axs=plt.subplots(1,3,figsize=(13.2,5.1));fig.subplots_adjust(left=.07,right=.98,top=.77,bottom=.20,wspace=.38)
fig.suptitle('C2的CD127蛋白关联保留；IL-7转录反应尚未直接衔接',fontsize=16,y=.96)
d=old.loc['D_mean'];dots(axs[0],'D_mean');axs[0].set_title('A  已有蛋白主结果（复用）',loc='left',fontsize=11,pad=28)
axs[0].text(0,1.03,f'心衰−对照 = {d.delta_HF_minus_Donor:.3f} CLR；P = {d.p_welch:.3f}',transform=axs[0].transAxes,fontsize=9)
axs[0].set_ylabel('C2 − 同患者GZMK群的CD127均值（CLR）')
d=gg.loc['IL-7'];dots(axs[1],'z_IL-7');axs[1].set_title('B  本轮：IL-7诱导基因分数',loc='left',fontsize=11,pad=28)
axs[1].text(0,1.03,f'差 = {d.delta_SD:.2f} SD；P = {d.p:.3f}',transform=axs[1].transAxes,fontsize=9)
axs[1].set_ylabel('患者C2的ssGSEA分数（标准化）')
for g,label in [(0,'供体对照'),(1,'心衰')]:
 p=pat[pat.HF==g];axs[2].scatter(p.C2_CD127_mean,p['z_IL-7'],s=38,c=colors[g],label=label,edgecolor='white',linewidth=.5)
d=aa.loc['IL-7'];axs[2].set_title('C  本轮：蛋白与RNA连续关系',loc='left',fontsize=11,pad=28)
axs[2].text(0,1.03,f'Spearman ρ = {d.rho:.2f}；P = {d.p:.3f}',transform=axs[2].transAxes,fontsize=9)
axs[2].set_xlabel('C2实测CD127蛋白均值（CLR）');axs[2].set_ylabel('IL-7诱导基因ssGSEA分数（标准化）');axs[2].legend(frameon=False,fontsize=8,loc='best');axs[2].grid(alpha=.13)
save(fig,'Fig01_CD127_and_IL7_patient_evidence','来源：GSE314596冻结C2；每点=1位患者，25人/2,148个C2；A/B：Welch；C：Spearman。\nA沿用旧主结果；B/C为本轮77个实测非定义性IL-7诱导基因。C2_STIMULUS_REFERENCE_20261208_v1')

fig,axs=plt.subplots(1,2,figsize=(13.2,5.6));fig.subplots_adjust(left=.095,right=.97,top=.77,bottom=.24,wspace=.62)
fig.suptitle('刺激参考富集：存在局部阳性线索，尚不能归为IL-7特异改变',fontsize=15,y=.96)
for i,cy in enumerate(order):
 d=hf.loc[cy];axs[0].scatter(d.NES,i,c='#30789D' if d.NES<0 else '#C76C46',s=70)
 axs[0].text(2.03,i,f'{d["FDR q-val"]:.3f}',va='center',fontsize=9)
axs[0].set_yticks(range(5),labs);axs[0].invert_yaxis();axs[0].set_xlim(-2.1,2.6);axs[0].set_xticks([-2,-1,0,1,2]);axs[0].axvline(0,c='#888888',lw=1)
axs[0].set_title('A  五类刺激的诱导基因（主参考）',loc='left',fontsize=11,pad=20);axs[0].text(2.03,-.6,'GSEA q',fontsize=9)
axs[0].set_xlabel('NES：负值=基因相对偏向心衰下调端');axs[0].grid(axis='x',alpha=.13)
rlabs=[];rows=[]
for cell,lab in [('CD8_T_cell','总CD8'),('CD8_Memory_T_cell','记忆CD8'),('CD8_Naive_T_cell','初始CD8')]:
 for dr,dl in [('upregulated','刺激诱导'),('downregulated','刺激抑制')]:
  r=supp.loc[f'{cell}|IL-7|{dr}|clean'];rows.append(r);rlabs.append(lab+' · '+dl)
for i,d in enumerate(rows):
 axs[1].scatter(d.NES,i,c='#30789D' if d.NES<0 else '#C76C46',s=65)
 axs[1].text(2.04,i,f'{d["FDR q-val"]:.3f}',va='center',fontsize=9)
axs[1].set_yticks(range(6),rlabs);axs[1].invert_yaxis();axs[1].set_xlim(-2.1,2.6);axs[1].set_xticks([-2,-1,0,1,2]);axs[1].axvline(0,c='#888888',lw=1)
axs[1].set_title('B  IL-7上/下调与参考亚型（补充）',loc='left',fontsize=11,pad=20);axs[1].text(2.04,-.65,'GSEA q',fontsize=9)
axs[1].set_xlabel('NES：正值=基因相对偏向心衰上调端');axs[1].grid(axis='x',alpha=.13)
save(fig,'Fig02_cytokine_GSEA_and_IL7_context','来源：25位患者C2原始计数→edgeR QL排名；Human Cytokine Dictionary独立刺激参考；GSEApy 1,000次基因集置换。\nA原生FDR基于5套签名；B原生FDR基于54套补充签名，不能将两种q直接互换。刺激抑制基因在HF正富集，是与刺激相反的部分线索。\n富集P不是患者标签置换；参考为外周血24小时刺激，不是患者IL-7功能测量。C2_STIMULUS_REFERENCE_20261208_v1')

fig,axs=plt.subplots(1,3,figsize=(13.6,5.2));fig.subplots_adjust(left=.065,right=.96,top=.77,bottom=.23,wspace=.48)
fig.suptitle('患者效应与参考重叠：不能把共有反应都归因于IL-7',fontsize=16,y=.96)
for i,cy in enumerate(order):
 d=gg.loc[cy];axs[0].errorbar(d.delta_SD,i,xerr=[[d.delta_SD-d.ci_low],[d.ci_high-d.delta_SD]],fmt='o',color='#30789D',capsize=3)
 d=aa.loc[cy];axs[2].errorbar(d.rho,i,xerr=[[d.rho-d.ci_low],[d.ci_high-d.rho]],fmt='o',color='#30789D',capsize=3)
for a in [axs[0],axs[2]]:
 a.set_yticks(range(5),labs);a.invert_yaxis();a.axvline(0,c='#888888',lw=1);a.grid(axis='x',alpha=.13)
axs[0].set_title('A  患者分数：心衰−供体对照',loc='left',fontsize=11,pad=20);axs[0].set_xlabel('均值差及95%CI（SD单位）')
ov=pd.read_csv(TAB/'T19_signature_overlap_and_score_correlation.csv');mat=ov.pivot(index='a',columns='b',values='jaccard').loc[order,order]
im=axs[1].imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='equal');axs[1].set_xticks(range(5),labs,rotation=45,ha='right',fontsize=9);axs[1].set_yticks(range(5),labs,fontsize=9)
for i in range(5):
 for j in range(5):axs[1].text(j,i,f'{mat.iloc[i,j]:.2f}',ha='center',va='center',color='white' if mat.iloc[i,j]>.6 else '#222222',fontsize=9)
axs[1].set_title('B  实测签名共享（Jaccard）',loc='left',fontsize=11,pad=20)
axs[2].set_title('C  实测CD127与患者RNA分数',loc='left',fontsize=11,pad=20);axs[2].set_xlabel('Spearman ρ及95%CI');axs[2].set_xlim(-.75,.75)
save(fig,'Fig03_patient_effects_and_reference_overlap','来源：GSE314596冻结C2，5供体对照/20心衰；A：Welch区间；C：按疾病组分层患者bootstrap 10,000次区间。\n五类比较完整保留；IL-7的77个实测诱导基因中，51个与IL-2共享、67个与IL-15共享。C2_STIMULUS_REFERENCE_20261208_v1')
dump(RUN/'render_receipt.json',{'status':'RENDERED_PENDING_VISUAL_REVIEW','figures':3,'formats':['png','svg','pdf'],'matplotlib':matplotlib.__version__})
print('Rendered 3 figures in PNG/SVG/PDF')
