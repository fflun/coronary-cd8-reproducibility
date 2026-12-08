from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
font=Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():font_manager.fontManager.addfont(str(font));plt.rcParams['font.family']=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
BLUE='#326b9f';RED='#c56b4b';GRAY='#65717b';COL={0:BLUE,1:RED}
p=pd.read_csv(TAB/'T02_patient_comparison_and_eligibility.csv');p=p[p.primary_eligible].copy()
pr=pd.read_csv(TAB/'T05_primary_effects_and_direct_interaction.csv').set_index('endpoint')
models=pd.read_csv(TAB/'T07_prespecified_HC3_covariate_models.csv')
sens=pd.read_csv(TAB/'T09_fixed_sensitivity_analyses.csv')
loo=pd.read_csv(TAB/'T08_leave_one_patient_out.csv')
comp=pd.read_csv(TAB/'T11_common_patient_C2_composition_standardization.csv')
cs=pd.read_csv(TAB/'T12_composition_sensitivity_effects.csv').set_index('endpoint')
saved=[]
def save(fig,name,title,foot):
 fig.suptitle(title,fontsize=18,fontweight='bold',x=.04,ha='left',y=.98)
 fig.text(.04,.025,foot,fontsize=9,color='#4f5961',va='bottom')
 fig.subplots_adjust(top=.87,bottom=.16,wspace=.36,hspace=.48)
 if name.startswith('Fig02'):fig.subplots_adjust(left=.22,right=.96,bottom=.20,wspace=.42)
 if name.startswith('Fig04'):fig.subplots_adjust(left=.17,right=.96,wspace=.42)
 for ext in ['png','svg','pdf']:
  path=FIG/(name+'.'+ext);fig.savefig(path,dpi=300,facecolor='white');saved.append(str(path))
 plt.close(fig)
def dots(ax,df,col,title,ylabel):
 for group in [0,1]:
  v=df.loc[df.HF==group,col].dropna().to_numpy();rng=np.random.default_rng(SEED+group)
  ax.scatter(group+rng.uniform(-.09,.09,len(v)),v,color=COL[group],s=31,alpha=.8,edgecolors='white',linewidths=.4,zorder=3)
  ax.plot([group-.18,group+.18],[v.mean(),v.mean()],color=COL[group],lw=2.8)
 ax.set_xticks([0,1],[f'供体 (n={(df.HF==0).sum()})',f'心衰 (n={(df.HF==1).sum()})']);ax.set_xlim(-.45,1.45);ax.set_ylabel(ylabel);ax.set_title(title,loc='left',fontsize=12,pad=12)
 ax.grid(axis='y',alpha=.12)
 vals=df[col].dropna();span=max(float(vals.max()-vals.min()),.1)
 ax.set_ylim(vals.min()-.08*span,vals.max()+.35*span)
def forest(ax,rows,labels,title,xlabel):
 for i,row in enumerate(rows):
  if pd.notna(row.get('ci_low',np.nan)):
   val=row.get('delta_HF_minus_Donor',row.get('beta_HF'));ax.errorbar(val,i,xerr=[[val-row['ci_low']],[row['ci_high']-val]],fmt='o',color=BLUE,capsize=3,ms=5)
 ax.axvline(0,color=GRAY,lw=1,ls='--');ax.set_yticks(range(len(rows)),labels);ax.invert_yaxis();ax.set_title(title,loc='left',fontsize=12,pad=12);ax.set_xlabel(xlabel);ax.grid(axis='x',alpha=.12)
 ax.set_ylim(len(rows)-.5,-.5)
fig,axes=plt.subplots(2,2,figsize=(14,10))
dots(axes[0,0],p,'C2_CD127_mean','A  完整 C2：蛋白较低的方向仍在','患者内平均 CD127 (CLR)')
axes[0,0].text(.02,.98,'Welch P=0.095；旧精确秩和 P=0.042',transform=axes[0,0].transAxes,va='top',fontsize=10)
dots(axes[0,1],p,'GZMK_CD127_mean','B  同患者 GZMK 状态作为参照','患者内平均 CD127 (CLR)')
axes[0,1].text(.02,.98,'Welch P=0.616',transform=axes[0,1].transAxes,va='top',fontsize=10)
dots(axes[1,0],p,'D_mean','C  主检验：每人先算 C2 减 GZMK','患者内 CD127 差值 (CLR)')
axes[1,0].text(.02,.98,'组间差 -0.435；Welch P=0.023\n穷举置换 P=0.032',transform=axes[1,0].transAxes,va='top',fontsize=10)
forest(axes[1,1],[pr.loc[x] for x in ['C2_CD127_mean','GZMK_CD127_mean','D_mean']],['C2 本身','GZMK 本身','C2 相对 GZMK'],'D  变化幅度及 95% Welch 区间','心衰减供体；负值表示心衰较低 (CLR)')
save(fig,'Fig01_C2_CD127_patient_and_state_contrast','C2 相对 GZMK 状态的 CD127 差距在心衰冠脉中缩小','来源：GSE314596；5 名供体、20 名心衰；每个点是一名供者。固定 C2=2,153 / CD8=15,973。\n主检验为患者级差值的 Welch 检验；不是比较两个 P 值。探索性关联，未证明 IL-7 功能受损。版本：20261206_v1。')
fig,axes=plt.subplots(1,2,figsize=(16,10))
rows=[];labels=[]
mapping={'HF only':'未调整','Age and sex':'年龄 + 性别','Source proxy':'来源代理字段','Age sex source':'年龄 + 性别 + 来源','Age sex diabetes':'年龄 + 性别 + 糖尿病','ADT depth contrast':'ADT 深度差','CLR denominator contrast':'CLR 分母差','Mitochondrial contrast':'线粒体比例差'}
for _,r in models[models.endpoint=='D_mean'].iterrows():rows.append(r);labels.append(mapping[r.model]+f'  P={r.p_HC3:.3f}')
for key,lab in [('patient-state medians','改用患者内中位数'),('unambiguous clinical mapping','临床唯一匹配子集'),('exclude WashU named','排除 WashU 命名样本')]:
 r=sens[sens.analysis==key].iloc[0];rows.append(r);labels.append(lab+f'  P={r.p_welch:.3f}')
forest(axes[0],rows,labels,'A  预先固定的校正与敏感性分析','C2 减 GZMK 的组间变化 (CLR)')
q=loo[loo.endpoint=='D_mean'].sort_values(['removed_group','removed_sample']).reset_index(drop=True)
for i,r in q.iterrows():axes[1].scatter(r.delta_HF_minus_Donor,i,color=BLUE if r.removed_group=='Donor' else RED,s=35)
axes[1].axvline(pr.loc['D_mean','delta_HF_minus_Donor'],color=GRAY,ls='--',lw=1)
axes[1].axvline(0,color=GRAY,lw=1)
axes[1].set_yticks(range(len(q)),[x.replace('GSE314596_','') for x in q.removed_sample],fontsize=8);axes[1].invert_yaxis();axes[1].set_title('B  每次去掉一人：25/25 方向仍为负',loc='left',fontsize=12,pad=12);axes[1].set_xlabel('移除该供者后的组间变化 (CLR)')
axes[1].text(.02,-.16,'蓝：去掉供体；橙：去掉心衰。\n其中 2 次去掉供体后 P>0.05。',transform=axes[1].transAxes,fontsize=9)
save(fig,'Fig02_robustness_and_leave_one_patient_out','主要方向在常规检查中保留，但供体数量仍有限','来源：GSE314596；患者为统计单位。模型为 OLS-HC3（t 区间），敏感性子集为 Welch 区间。\n来源仅是文件命名代理，并非已确认染色板号；不能据此声称批次效应完全排除。版本：20261206_v1。')
fig,axes=plt.subplots(2,2,figsize=(14,10))
dots(axes[0,0],comp,'C2b_fraction','A  原有 C2b 在完整 C2 中的比例','C2b / C2')
axes[0,0].set_ylim(-.05,1.15)
for j,(col,lab) in enumerate([('C2a_remaining_mean','C2a：其余 C2'),('C2b_mean','C2b：CD69/CD95 双阳')]):
 for hf in [0,1]:
  vals=comp.loc[comp.HF==hf,col].to_numpy();x=j+(hf-.5)*.26
  axes[0,1].scatter(x+np.random.default_rng(SEED+hf+j).uniform(-.06,.06,len(vals)),vals,s=24,color=COL[hf],alpha=.8)
  axes[0,1].plot([x-.10,x+.10],[vals.mean(),vals.mean()],color=COL[hf],lw=2)
axes[0,1].set_xticks([0,1],['C2a：其余 C2','C2b：双阳']);axes[0,1].set_ylabel('患者内平均 CD127 (CLR)');axes[0,1].set_title('B  同一批 4 名供体、19 名心衰',loc='left',fontsize=12,pad=12)
forest(axes[1,0],[cs.loc[x] for x in ['C2_CD127_mean','C2_standardized']],['原组成','统一 A/B 组成'],'C  完整 C2 的蛋白差异仍为负','心衰减供体 (CLR)')
forest(axes[1,1],[cs.loc[x] for x in ['D_mean','D_standardized']],['原组成：P=0.028','统一组成：P=0.167'],'D  相对 GZMK 的变化减弱','C2 减 GZMK 的组间变化 (CLR)')
save(fig,'Fig03_composition_sensitivity','组成解释不能跳过：有相对变化，但尚不能称为纯粹的 C2 特异效应','来源：GSE314596；两种组成计算严格使用同一批 23 人（4 供体、19 心衰）。\n固定 C2b 权重=37.93%（不使用疾病标签计算）；A/B 标签完全沿用。均为描述性敏感性分析；版本：20261206_v1。')
fig,axes=plt.subplots(2,2,figsize=(14,10))
for hf in [0,1]:
 q=p[p.HF==hf];axes[0,0].scatter(q.D_log10_ADT_UMI,q.D_mean,color=COL[hf],label='供体' if hf==0 else '心衰',s=35)
axes[0,0].set(xlabel='C2 减 GZMK 的平均 log10(ADT UMI+1)',ylabel='C2 减 GZMK 的 CD127 (CLR)');axes[0,0].set_title('A  已检查状态间测量深度差',loc='left',fontsize=12,pad=12);axes[0,0].legend(frameon=False)
q=pd.read_csv(TAB/'T19_archived_CLR270_comparison.csv')
for hf in [0,1]:
 d=q[q.HF==hf];axes[0,1].scatter(d.D_mean,d.D_270,color=COL[hf],s=32)
lim=[min(q.D_mean.min(),q.D_270.min())-.05,max(q.D_mean.max(),q.D_270.max())+.05];axes[0,1].plot(lim,lim,color=GRAY,ls='--');axes[0,1].set(xlabel='原 279 项 CLR 的患者差值',ylabel='旧归档 270 项 CLR 的患者差值');axes[0,1].set_title('B  更换已有 CLR 分母后方向接近',loc='left',fontsize=12,pad=12)
bg=pd.read_csv(TAB/'T22_archived_normalization_and_background_checks.csv')
r=bg[bg.model.notna() & bg.beta_HF.notna()]
forest(axes[1,0],[pr.loc['D_mean'],*list(row for _,row in r.iterrows())],['原主结果','全组织同型对照\n中位数调整','旧 CD8 同型对照\nq95 调整'],'C  阴性背景摘要只能部分检查','组间变化及 95% 区间 (CLR)')
axes[1,1].axis('off');axes[1,1].text(0,.98,'技术核查已完成的范围',fontsize=13,fontweight='bold',va='top')
axes[1,1].text(0,.83,'• 全部 15,973 个细胞精确对应旧蛋白记录\n\n• 原 ADT 数值与冻结统计一致\n\n• 270/279 项 CLR 对比、测量深度、\n  线粒体比例、同型对照摘要已检查\n\n• 仍缺完整染色板号及当前 C2 的\n  逐细胞阴性背景，不能完全排除技术影响',va='top',fontsize=11,linespacing=1.4)
save(fig,'Fig04_technical_and_background_checks','技术敏感性：归一化影响小，背景校正仍有不确定性','来源：GSE314596 冻结表及旧归档；同型对照摘要不是当前 C2 专属读数。\nC：全组织背景调整 P=0.098，旧 CD8 q95 调整 P=0.021；不能只保留显著模型。版本：20261206_v1。')
dump(RUN/'figure_manifest.json',{'files':saved,'figures':4,'formats':['PNG 300dpi','SVG','PDF'],'source_tables':str(TAB)})
print('FIGURES_COMPLETE',len(saved),flush=True)
