from common import *
import numpy as np,pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
assert CONDITIONAL
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','pdf.fonttype':42})
counts=pd.read_csv(TAB/'T09_per_patient_C2_correspondence.csv');order=['carotid_5','carotid_7','carotid_8','carotid_10','carotid_11','carotid_12'];counts=counts.set_index('patient').loc[order]
pts=pd.read_csv(TAB/'T15_per_patient_CD127_comparison.csv');pts=pts[pts.arm.eq('primary_score50_min5')].set_index('patient');patients=[p for p in order if pts.loc[p,'eligible']]
stats=json.loads((RUN/'protein_done.json').read_text())['primary'];markers=pd.read_csv(TAB/'T12_patient_marker_C2_minus_GZMK.csv')
colors=['#265C8A','#B64C44','#3F806C','#9B6E35'];short=lambda p:'患者'+p.split('_')[-1]
fig,axes=plt.subplots(2,2,figsize=(14,10.2),gridspec_kw={'width_ratios':[1,1.16]})
fig.suptitle('独立颈动脉队列：C2 对应群的 CD127 蛋白更高',fontsize=21,y=.97,fontweight='bold')
fig.text(.5,.925,'GSE253902｜6位患者，1,326个冻结CD8｜RNA参考映射后比较实测蛋白',ha='center',fontsize=12,color='#475569')
ax=axes[0,0];x=np.arange(6);bars=ax.bar(x,counts.primary_C2,color=['#8CA2B5' if p not in patients else '#265C8A' for p in order],width=.6)
for i,n in enumerate(counts.primary_C2):ax.text(i,n+.8,str(n),ha='center',fontsize=12)
ax.set(xticks=x,xticklabels=[short(p) for p in order],ylim=(0,31),ylabel='C2 对应细胞数',title='A  81个对应细胞；4人可作配对比较')
ax.text(.01,-.22,'患者5：未预测到；患者12：仅1个，保留描述\n分析门槛：每个状态≥5个细胞；改为≥8结果相同',transform=ax.transAxes,fontsize=10,color='#475569',va='top')
ax=axes[0,1];genes=['TCF7','CCR7','SELL','CD44','IL7R','GZMK','GZMB','PRF1'];pv=markers.pivot(index='patient',columns='gene',values='delta_logRNA').reindex(index=patients,columns=genes)
norm=TwoSlopeNorm(vmin=-2.2,vcenter=0,vmax=2.2);im=ax.imshow(pv.to_numpy(),cmap='RdBu_r',norm=norm,aspect='auto')
ax.set(xticks=range(len(genes)),xticklabels=genes,yticks=range(len(patients)),yticklabels=[short(p) for p in patients],title='B  多marker支持，按患者核对')
ax.tick_params(axis='x',labelrotation=40)
for i in range(len(patients)):
 for j in range(len(genes)):
  v=pv.iloc[i,j];ax.text(j,i,f'{v:+.2f}',ha='center',va='center',fontsize=9,color='white' if abs(v)>1.4 else '#17212b')
cb=fig.colorbar(im,ax=ax,fraction=.045,pad=.03);cb.set_label('C2 − GZMK：平均 log RNA 差',fontsize=10)
ax.text(.0,-.30,'红：C2较高；蓝：C2较低。CD44并非每人均更高。\n定义基因用于身份一致性，不另算独立验证。',transform=ax.transAxes,fontsize=10,color='#475569',va='top')
ax=axes[1,0]
for p,col in zip(patients,colors):
 z=pts.loc[p];ax.plot([0,1],[z.GZMK_CD127,z.C2_CD127],marker='o',markersize=7,lw=2,color=col,label=f'{short(p)}（C2 n={int(z.n_C2)}）')
ax.set(xticks=[0,1],xticklabels=['GZMK 对应状态','C2 对应群'],xlim=(-.2,1.2),ylim=(0,2.9),ylabel='每位患者平均 CD127（CLR）',title='C  4位可比较患者，方向全部一致');ax.legend(loc='upper left',fontsize=9,frameon=False)
ax.text(.0,-.19,'每个点代表一位患者的状态均值；患者等权。',transform=ax.transAxes,fontsize=10,color='#475569')
ax=axes[1,1];yy=np.arange(4)
for i,(p,col) in enumerate(zip(patients,colors)):ax.scatter(pts.loc[p,'delta'],i,color=col,s=70,zorder=3)
ax.errorbar(stats['mean_delta'],5,xerr=[[stats['mean_delta']-stats['ci_low']],[stats['ci_high']-stats['mean_delta']]],fmt='D',color='#152C42',capsize=5,lw=2,markersize=8)
ax.axvline(0,color='#9AA5B1',ls='--',lw=1);ax.set(yticks=[0,1,2,3,5],yticklabels=[short(p) for p in patients]+['患者均值及95% CI'],ylim=(-.7,5.8),xlim=(-.15,2.1),xlabel='CD127差值：C2 − GZMK（CLR）',title='D  阳性探索性表型一致性')
ax.invert_yaxis();ax.text(.02,.23,f"配对 t：P={stats['p_paired_t']:.3f}；精确符号翻转：P={stats['p_exact_signflip']:.3f}\n效应 {stats['mean_delta']:.2f}，95% CI [{stats['ci_low']:.2f}, {stats['ci_high']:.2f}]",transform=ax.transAxes,fontsize=10,color='#475569',va='center')
fig.subplots_adjust(top=.86,bottom=.17,left=.07,right=.94,hspace=.63,wspace=.40)
fig.text(.07,.045,'解释：支持RNA定义C2对应群的外部蛋白表型；不等于已复现冠脉心衰相关下降。\n留一人：4/4效应方向仍为正，3/4名义P<0.05。参考内留出供者回测约98%精确率、88%召回率，不是外部细胞真值。',fontsize=10,color='#475569')
fig.text(.94,.018,'方法：Seurat PCA-anchor｜版本：20261208_v1｜统计单位：患者',ha='right',fontsize=9,color='#64748b')
for ext in ['png','svg','pdf']:fig.savefig(FIG/f'Fig01_C2_identity_and_patient_CD127.{ext}',dpi=300,facecolor='white')
fig.savefig(RUN/'figure_preview.png',dpi=130,facecolor='white');plt.close(fig)
# Comparison figure keeps original method and non-identical old target visible.
orig=pd.read_csv(ROOT/'results/tables/GSE253902_C2_CD127_20261208_v1/T09_per_patient_C2_correspondence.csv').set_index('patient').loc[order]
f,a=plt.subplots(1,2,figsize=(13,4.8));xx=np.arange(6)
for off,c,lab,v in [(-.26,'#adb7bf','旧逐细胞RNA规则',counts.old_rule),(0,'#7296B3','全T/NK映射 ≥0.5',orig.primary_C2),(.26,'#265C8A','CD8内部映射 ≥0.5',counts.primary_C2)]:a[0].bar(xx+off,v,.25,label=lab,color=c)
a[0].set(xticks=xx,xticklabels=[short(p) for p in order],ylabel='候选/对应细胞数',title='不同定义保留各自结果，不能只改名字');a[0].legend(fontsize=9,frameon=False)
ct=pd.crosstab(pd.Series(np.where(pd.read_csv(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz').old_RNA_rule,'旧规则阳性','旧规则阴性')),pd.Series(np.where(pd.read_csv(TAB/'T08_cell_RNA_identity_and_old_rule.csv.gz').primary_C2,'新C2对应','新非C2/待定')))
a[1].imshow(ct,cmap='Blues');a[1].set(xticks=range(2),xticklabels=ct.columns,yticks=range(2),yticklabels=ct.index,title='旧规则与新RNA对应的逐细胞关系')
for i in range(2):
 for j in range(2):a[1].text(j,i,str(ct.iloc[i,j]),ha='center',va='center',color='white' if ct.iloc[i,j]>ct.to_numpy().max()/2 else '#17212b',fontsize=15)
f.subplots_adjust(bottom=.22,wspace=.38);f.text(.06,.055,'共同细胞37个；新对应81个、旧规则98个。旧规则要求杀伤基因零检出，不能等同罗论文的簇级状态。\n8/81个新对应保留全T/NK非CD8竞争标签警示；未据此擅自删除，见逐细胞RNA与蛋白证据表。',fontsize=10,color='#475569')
for ext in ['png','svg','pdf']:f.savefig(FIG/f'Fig02_old_rule_and_reference_comparison.{ext}',dpi=300,facecolor='white')
f.savefig(RUN/'comparison_preview.png',dpi=130,facecolor='white');plt.close(f)
print('FIGURES_READY',FIG)
