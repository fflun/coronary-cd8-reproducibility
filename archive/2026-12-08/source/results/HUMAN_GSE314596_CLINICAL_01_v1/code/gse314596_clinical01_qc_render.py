"""Independent read-back checks, complete plots, and descriptive report. No model re-fit."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import sys, json, csv, math, hashlib, datetime, shutil, html
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
from scipy import stats
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
B=ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1'; T=B/'tables'
PROPS=['A_pct','B_pct'];PROGS=['D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_MYC','D_central_memory','D_Tpex'];METRICS=PROPS+PROGS
LABELS=dict(zip(METRICS,['A / frozen CD8 (%)','B / frozen CD8 (%)','Memory / progenitor','Cytotoxic','Exhaustion-associated','MYC','Central memory','Tpex']))
CN=dict(zip(METRICS,['A/CD8','B/CD8','记忆/祖细胞程序','细胞毒程序','耗竭相关程序','MYC程序','中央记忆程序','Tpex程序']))
GROUPS=['ICM','NICM','Donor'];COLORS={'ICM':'#CF7137','NICM':'#446E9D','Donor':'#60967C'}
FILES=['HF_proportion_pairwise','HF_program_pairwise','EF_disease21','EF_all26','MI_ICM12']
checks=[]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check(name,ok,error=0):
    checks.append(dict(check=name,passed=bool(ok),absolute_error=float(error)))
    if not ok:
        pd.DataFrame(checks).to_csv(T/'independent_checks_failure.csv',index=False)
        raise AssertionError(name)
def near(name,a,b,tol=2e-12):
    err=float(np.max(np.abs(np.asarray(a,float)-np.asarray(b,float))))
    check(name,np.isfinite(err) and err<=tol,err)
def bh_independent(p):
    # Direct definition: min over all sorted tail positions, no production helper.
    n=len(p);ordered=sorted(enumerate(p),key=lambda v:v[1]);result=[None]*n
    for i,(original,_) in enumerate(ordered):result[original]=min(1.,min(n*ordered[j][1]/(j+1) for j in range(i,n)))
    return result
def verify():
    config=json.loads((B/'inputs/config.json').read_text(encoding='utf-8'))
    d=pd.read_csv(T/'donor_analysis_input.csv');clinical=pd.read_csv(B/'inputs/clinical.csv',keep_default_na=False)
    clinical=clinical[clinical.in_frozen_CD8.astype(str).str.lower().eq('true')].set_index('Label')
    cells=pd.read_csv(ROOT/config['source']['cells'],usecols=['cell_key','patient','layer']+PROGS)
    check('frozen_cells_13330_unique',len(cells)==13330 and cells.cell_key.nunique()==13330)
    check('labels_26_unique',len(d)==26 and d.patient.nunique()==26 and set(d.patient)==set(clinical.index)==set(cells.patient))
    check('HF_12_9_5',d.HF.value_counts().to_dict()=={'ICM':12,'NICM':9,'Donor':5})
    check('MI_ICM_8_4',d[d.HF.eq('ICM')].MI.value_counts().to_dict()=={1:8,0:4})
    for _,r in d.iterrows():
        p=r.patient;c=cells[cells.patient.eq(p)];cr=clinical.loc[p]
        check(p+'_HF_exact_author',r.HF==cr['HF etiology'])
        near(p+'_MI',r.MI,int(cr.MI));near(p+'_EF',r.EF_percent,float(cr.EF.replace('%','').strip()))
        near(p+'_N',r.N_CD8,len(c))
        for layer in 'ABCU':near(p+'_'+layer,r[layer],sum(c.layer.eq(layer)))
        for layer in 'AB':near(p+'_'+layer+'_pct',r[layer+'_pct'],100*sum(c.layer.eq(layer))/len(c))
        ab=c[c.layer.isin(['A','B'])];near(p+'_N_AB',r.N_AB,len(ab))
        for m in PROGS:
            check(p+'_'+m+'_all_valid',ab[m].notna().all())
            near(p+'_'+m+'_cell_score_mean',r[m],math.fsum(ab[m])/len(ab))
    for name in ['HF_proportion_KW','HF_program_KW']:
        table=pd.read_csv(T/(name+'.csv'))
        for _,r in table.iterrows():
            k=stats.kruskal(*[d.loc[d.HF.eq(g),r.metric].to_numpy() for g in GROUPS])
            near(name+'_'+r.metric+'_H',r.H,k.statistic);near(name+'_'+r.metric+'_P',r.p,k.pvalue)
        check(name+'_no_KW_q', 'q' not in table.columns)
    for name in FILES:
        table=pd.read_csv(T/(name+'.csv'));check(name+'_family_n',len(table)==config['BH_families'][table.family.iloc[0]])
        for i,r in table.iterrows():
            ident=name+'_'+r.metric+'_'+str(i)
            if name.startswith('EF'):
                dd=d[d.HF.ne('Donor')] if name=='EF_disease21' else d
                v=stats.spearmanr(dd.EF_percent,dd[r.metric],alternative='two-sided')
                near(ident+'_rho',r.rho,v.statistic);near(ident+'_P',r.p,v.pvalue);near(ident+'_N',r.n,len(dd))
            else:
                if name=='MI_ICM12':
                    dd=d[d.HF.eq('ICM')];x=dd.loc[dd.MI.eq(1),r.metric].to_numpy();y=dd.loc[dd.MI.eq(0),r.metric].to_numpy()
                else:x=d.loc[d.HF.eq(r.group1),r.metric].to_numpy();y=d.loc[d.HF.eq(r.group2),r.metric].to_numpy()
                v=stats.mannwhitneyu(x,y,alternative='two-sided',method='asymptotic',use_continuity=True)
                near(ident+'_U',r.W_U,v.statistic);near(ident+'_P',r.p,v.pvalue)
                near(ident+'_n',[r.n1,r.n2],[len(x),len(y)])
                near(ident+'_medians',[r.median1,r.median2,r.median_diff],[np.median(x),np.median(y),np.median(x)-np.median(y)])
                near(ident+'_rbc',r.rank_biserial,2*v.statistic/(len(x)*len(y))-1)
                a=np.var(x,ddof=1)/len(x);b=np.var(y,ddof=1)/len(y);se=math.sqrt(a+b)
                df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1));half=stats.t.ppf(.975,df)*se;delta=np.mean(x)-np.mean(y)
                # R qt and SciPy t.ppf invert the same distribution with different numerical precision.
                # Use 1e-9 absolute only for supplementary mean-CI checks; P/BH remain 2e-12.
                near(ident+'_mean_CI',[r.mean_diff,r.mean_diff_CI_low,r.mean_diff_CI_high],[delta,delta-half,delta+half],tol=1e-9)
        near(name+'_BH',table.q,bh_independent(table.p))
        check(name+'_nominal_flags',np.array_equal(table.raw_P_lt_0_05,table.p<.05))
        check(name+'_adjusted_flags',np.array_equal(table.BH_q_lt_0_05,table.q<.05))
    manifest=json.loads((B/'inputs/source_manifest.json').read_text(encoding='utf-8'))
    for a in manifest:check('protected_'+a['key'],sha(ROOT/a['path'])==a['sha256'])
    # Verify the effects helper is an unchanged extraction from existing project code.
    old=(B/'inputs/project_effect_code.R').read_text(encoding='utf-8-sig');new=(ROOT/'scripts/gse314596_clinical01_stats.R').read_text(encoding='utf-8')
    old=old[old.index('welch<-function(x,y){'):old.index('\npermute<-function',old.index('welch<-function(x,y){'))].strip()
    new=new[new.index('welch<-function(x,y){'):new.index('\ncompare<-function',new.index('welch<-function(x,y){'))].strip()
    check('existing_Welch_helper_verbatim',old==new)
    pd.DataFrame(checks).to_csv(T/'independent_checks.csv',index=False)
    (B/'receipts/independent_QC.json').write_text(json.dumps(dict(status='PASS',checks=len(checks),max_absolute_error=max(x['absolute_error'] for x in checks),method='Independent frozen per-cell score aggregation and SciPy tests, direct BH formula; no model selection',scipy=scipy.__version__),indent=2),encoding='utf-8')
    print('INDEPENDENT QC PASS',len(checks),'max error',max(x['absolute_error'] for x in checks))
def ptxt(x):return f'{x:.4f}' if x>=.0001 else f'{x:.2e}'
def metricunit(m):return 'Percent of donor frozen CD8' if m in PROPS else 'Frozen midrank; mean within donor A+B'
def style(ax):
    ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.16);ax.set_axisbelow(True);ax.tick_params(labelsize=9)
def footer(fig,detail):
    fig.text(.055,.017,'GSE314596 | One dot = one author-Label donor | Frozen full-CD8 denominator; six original midrank programs\n'+detail+' | R 4.6.1 stats; Python '+platform_python()+' / matplotlib '+matplotlib.__version__,fontsize=8,color='#444')
def platform_python():return '.'.join(map(str,sys.version_info[:3]))
def savefig(fig,name,panels,points):
    fig.savefig(B/'figures'/f'{name}.png',dpi=160,facecolor='white');fig.savefig(B/'figures'/f'{name}.svg',facecolor='white')
    plt.close(fig)
    with Image.open(B/'figures'/f'{name}.png') as im:w,h=im.size;im.verify()
    return dict(figure=name,panels=panels,points=points,width=w,height=h)
def render():
    assert json.loads((B/'receipts/independent_QC.json').read_text())['status']=='PASS'
    d=pd.read_csv(T/'donor_analysis_input.csv');rng=np.random.default_rng(31459601);inventory=[]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':12,'svg.fonttype':'none'})
    for kind,mm in [('proportion',PROPS),('program',PROGS)]:
        tab=pd.read_csv(T/f'HF_{kind}_pairwise.csv');kw=pd.read_csv(T/f'HF_{kind}_KW.csv').set_index('metric')
        nrows=1 if kind=='proportion' else 3
        fig,axs=plt.subplots(nrows,2,figsize=(14,6 if nrows==1 else 15))
        for ax,m in zip(np.ravel(axs),mm):
            for j,g in enumerate(GROUPS):
                y=d.loc[d.HF.eq(g),m].to_numpy();ax.boxplot([y],positions=[j],widths=.48,showfliers=False,patch_artist=True,boxprops={'facecolor':COLORS[g]+'35','edgecolor':COLORS[g]},medianprops={'color':'black'},whiskerprops={'color':COLORS[g]},capprops={'color':COLORS[g]})
                ax.scatter(j+rng.uniform(-.13,.13,len(y)),y,c=COLORS[g],s=30,edgecolors='white',linewidths=.5,zorder=3)
            ax.set_xticks([0,1,2],['ICM (n=12)','NICM (n=9)','Donor (n=5)']);ax.set_ylabel(metricunit(m),fontsize=9)
            ax.set_title(f'{LABELS[m]}\nKruskal-Wallis raw P={ptxt(kw.loc[m,"p"])}',loc='left')
            rr=tab[tab.metric.eq(m)]
            cell=[[r.group1+' - '+r.group2,f'{r.median_diff:+.4f}',ptxt(r.p),ptxt(r.q)] for _,r in rr.iterrows()]
            tbl=ax.table(cellText=cell,colLabels=['Contrast','Median diff','Raw P','BH q'],cellLoc='center',bbox=[0,-.46,1,.29]);tbl.auto_set_font_size(False);tbl.set_fontsize(9)
            style(ax)
        fig.suptitle(f'HF clinical groups | {"A and B proportions" if kind=="proportion" else "Six frozen programs in A+B"}',x=.055,ha='left',fontsize=17,fontweight='bold')
        fig.subplots_adjust(left=.08,right=.98,top=.86 if nrows==1 else .92,bottom=.31 if nrows==1 else .15,hspace=1.15,wspace=.30)
        footer(fig,f'Two-sided Wilcoxon rank-sum; normal approximation, ties corrected, continuity correction; BH family={6 if kind=="proportion" else 18}. All prelisted pairs shown.')
        inventory.append(savefig(fig,'01_HF_proportions' if kind=='proportion' else '02_HF_programs',len(mm),26*len(mm)))
    for scope in ['disease21','all26']:
        dd=d[d.HF.ne('Donor')] if scope=='disease21' else d;tab=pd.read_csv(T/f'EF_{scope}.csv').set_index('metric')
        fig,axs=plt.subplots(4,2,figsize=(14,16))
        for ax,m in zip(axs.flat,METRICS):
            for g in GROUPS:
                sub=dd[dd.HF.eq(g)];ax.scatter(sub.EF_percent,sub[m],c=COLORS[g],label=f'{g} (n={len(sub)})',s=35,edgecolor='white',linewidth=.5)
            r=tab.loc[m];sig=' | raw P<0.05' if r.p<.05 else '';sig+=' | BH q<0.05' if r.q<.05 else ''
            ax.set_title(f'{LABELS[m]}\nrho={r.rho:+.3f} | raw P={ptxt(r.p)} | q={ptxt(r.q)}{sig}',loc='left',fontsize=11)
            ax.set_xlabel('EF (%)');ax.set_ylabel(metricunit(m),fontsize=9);style(ax)
        handles,labels=axs[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='upper right',bbox_to_anchor=(.97,.976),frameon=False,ncol=3)
        fig.suptitle(f'EF continuous association | {"21 disease donors (primary)" if scope=="disease21" else "All 26 donors (supplement)"}',x=.055,ha='left',fontsize=16,fontweight='bold')
        fig.subplots_adjust(left=.08,right=.98,top=.925,bottom=.075,hspace=.53,wspace=.27)
        footer(fig,'Two-sided Spearman; average ranks for ties, exact=FALSE. BH family=8 within this scope. Points only; no fitted model line.')
        inventory.append(savefig(fig,'03_EF_disease21' if scope=='disease21' else '04_EF_all26',8,len(dd)*8))
    di=d[d.HF.eq('ICM')];tab=pd.read_csv(T/'MI_ICM12.csv').set_index('metric');fig,axs=plt.subplots(4,2,figsize=(14,16))
    for ax,m in zip(axs.flat,METRICS):
        for j,mi in enumerate([1,0]):
            y=di.loc[di.MI.eq(mi),m].to_numpy();color=['#9C527B','#747D88'][j]
            ax.boxplot([y],positions=[j],widths=.45,showfliers=False,patch_artist=True,boxprops={'facecolor':color+'35','edgecolor':color},medianprops={'color':'black'})
            ax.scatter(j+rng.uniform(-.11,.11,len(y)),y,s=35,c=color,edgecolor='white',linewidth=.5,zorder=3)
        r=tab.loc[m];ax.set_title(f'{LABELS[m]}\nMI1 - MI0 median diff={r.median_diff:+.4f}\nraw P={ptxt(r.p)} | BH q={ptxt(r.q)} | rank-biserial={r.rank_biserial:+.3f}',loc='left',fontsize=11)
        ax.set_xticks([0,1],['MI=1 (n=8)','MI=0 (n=4)']);ax.set_ylabel(metricunit(m),fontsize=9);style(ax)
    fig.suptitle('MI comparison within ICM only | All 12 ICM donors retained',x=.055,ha='left',fontsize=16,fontweight='bold')
    fig.subplots_adjust(left=.08,right=.98,top=.92,bottom=.075,hspace=.65,wspace=.28)
    footer(fig,'Two-sided Wilcoxon rank-sum; normal approximation with ties and continuity correction. BH family=8. No NICM/Donor added to MI=0.')
    inventory.append(savefig(fig,'05_MI_ICM12',8,12*8))
    pd.DataFrame(inventory).to_csv(T/'figure_inventory.csv',index=False)
    print('Rendered all 5 main figures / 32 panels')
def mdtable(df,cols,rename=None):
    h=[rename.get(c,c) if rename else c for c in cols];lines=['|'+'|'.join(h)+'|','|'+'|'.join(['---']*len(h))+'|']
    for _,r in df.iterrows():
        vals=[]
        for c in cols:
            v=r[c]
            if isinstance(v,(float,np.floating)):v=ptxt(v) if c in ['p','q'] else f'{v:.5f}'
            vals.append(str(v))
        lines.append('|'+'|'.join(vals)+'|')
    return '\n'.join(lines)
def report():
    d=pd.read_csv(T/'donor_analysis_input.csv');tabs={n:pd.read_csv(T/(n+'.csv')) for n in FILES}
    allrows=[]
    for n,t in tabs.items():
        t=t.copy();t.insert(0,'module',n);allrows.append(t)
    full=pd.concat(allrows,ignore_index=True);full.to_csv(T/'all_48_tests_with_BH.csv',index=False,float_format='%.17g')
    kw=pd.concat([pd.read_csv(T/'HF_proportion_KW.csv'),pd.read_csv(T/'HF_program_KW.csv')],ignore_index=True);kw.to_csv(T/'all_8_KW_raw_P.csv',index=False,float_format='%.17g')
    summary=pd.read_csv(T/'HF_group_descriptives.csv');qcr=json.loads((B/'receipts/independent_QC.json').read_text())
    v26=tabs['EF_all26'].set_index('metric').loc['D_Tpex'];v21=tabs['EF_disease21'].set_index('metric').loc['D_Tpex']
    text=f'''# GSE314596 临床阶段：完整结果

HUMAN-GSE314596-CLINICAL-01｜2026-10-17｜EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW

本次按用户确认方案完成26作者Label的四模块分析。来源是现有冻结A/B计数与六程序汇总，无新评分、患者筛选或表达模型。下文先列实际观察，所有方向与检验完整保留，不据P值取舍。作者Label为供者统计单位；不把细胞数作为临床N。

全26供者补充分析中，EF与Tpex程序为负相关：rho={v26.rho:.5f}，原始P={v26.p:.6f}，BH q={v26.q:.6f}，n=26，明确标为**原始P<0.05**。21疾病供者主分析相应rho={v21.rho:.5f}，P={v21.p:.6f}，q={v21.q:.6f}，n=21。两种范围均展示，不用补充范围替换主分析。

48项带BH的预定检验中，原始P<0.05共{int((full.p<.05).sum())}项，BH q<0.05共{int((full.q<.05).sum())}项；8项KW的原始P<0.05共{int((kw.p<.05).sum())}项。其余结果没有被省略，也未另设“趋势显著”阈值。以下提供分组中位数、效应方向、原始P与独立BH族；本报告不据此扩展临床模型或裁定论文主线。

**输入与固定实现。** ICM12/NICM9/Donor5，共13,330 CD8；A=1,295、B=1,624。比例是每供者A或B除以该供者全部冻结CD8，以下比例数值单位为百分比，差值为百分点。六程序为A+B内细胞均值，按原A/B汇总的有效n加权，沿用患者内全CD8 midrank背景。它们表示供者内相对程序位置，不是全CD8平均约0.5，也非绝对表达或全局GSEA NES。

EF仅将唯一的`7%`格式解析为7，原值仍在本地输入表；主范围为21疾病供者，补充为全26。MI只使用ICM12人（MI=1八人、MI=0四人）。不使用cluster6作新临床分析，不加入其他协变量。

R4.6.1 `stats::wilcox.test`：双侧、非配对、exact=FALSE、correct=TRUE，ties平均秩并使用校正方差的正态近似；`kruskal.test`为含ties校正的卡方近似；`cor.test(method="spearman", exact=FALSE, continuity=FALSE, alternative="two.sided")`为双侧秩相关，保留ties平均秩及t近似。实现执行前冻结，没有试多种版本择P。KW仅原P，不附KW q，不门控任何两两检验。

五个BH族分别为HF两比例×3对比（6）、HF六程序×3对比（18）、疾病EF（8）、全体EF（8）、ICM内MI（8）。每族独立BH，固定对比与全部有限P均纳入。

**HF三组实际摘要。** 每行一指标×临床组，均值/中位数由供者等权得到；完整分位数和极值在`HF_group_descriptives.csv`。

'''
    temp=summary.copy();temp['metric']=temp.metric.map(CN)
    text+=mdtable(temp,['metric','HF','n','mean','median','q25','q75'])+'\n\n'
    text+='**三组KW（8项全部原P）。**\n\n'+mdtable(kw.replace({'metric':CN}),['metric','n','H','df','p','raw_P_lt_0_05'])+'\n\n'
    for name,title in [('HF_proportion_pairwise','HF比例两两比较：BH族6'),('HF_program_pairwise','HF程序两两比较：BH族18'),('MI_ICM12','ICM内MI：BH族8')]:
        t=tabs[name].replace({'metric':CN});text+='**'+title+'。** 差值方向为group1减group2；rank-biserial正值表示第一组倾向更高。\n\n'
        text+=mdtable(t,['metric','group1','group2','n1','n2','median1','median2','median_diff','rank_biserial','p','q','raw_P_lt_0_05','BH_q_lt_0_05'])+'\n\n'
    for name,title in [('EF_disease21','EF疾病21主分析'),('EF_all26','EF全26补充')]:
        text+='**'+title+'：独立BH族8。**\n\n'+mdtable(tabs[name].replace({'metric':CN}),['metric','n','rho','p','q','raw_P_lt_0_05','BH_q_lt_0_05'])+'\n\n'
    text+='''**附加效应区间。** 三个rank-sum结果表还完整保存供者等权均值差、未校正95% Welch均值差区间、W/U和ties数。区间函数逐字复用项目既有供者分析helper；它描述均值差，不是Wilcoxon检验的Hodges–Lehmann区间，不能据区间是否跨0替换秩和P或BH。图中展示所有供者点、箱线中位数及全部预定统计标记。

**全量主图。** 五张PNG/SVG共32面板；每个供者点完整保留，横向抖动只作显示，seed31459601。无患者ID标注，无选择性隐藏面板。全部精确原值仍在本地供者输入表。

'''
    for name in ['01_HF_proportions','02_HF_programs','03_EF_disease21','04_EF_all26','05_MI_ICM12']:text+=f'![{name}](../figures/{name}.png)\n\n'
    text+=f'''**复用与核验。** PRDM1作者06脚本的R Wilcoxon实现为来源参照；Tpex临床MW/Spearman的方法依据来自父对话已核原文。供者聚合、三组KW和明确BH族是批准的项目适配，不宣称作者已有我们的完整患者分析。Cai仅提供展示结构参考，不迁移纵向配对检验。代码来源/版本/参数见`../inputs/config.json`、`../inputs/source_manifest.json`、`../tables/R_sessionInfo.txt`与环境回执。

独立Python/SciPy核验{qcr['checks']}项全部通过，最大绝对数值误差{qcr['max_absolute_error']:.3g}。直接从既有逐细胞冻结分数表重新汇总A/B计数、分母和六程序均值，再逐项核对R KW、Wilcoxon、Spearman、BH及效应量；没有重读表达或重新评分。所有保护来源SHA前后相同。独立指另一算术实现，非另一个专家或实验。

**技术记录。** 默认Python缺SciPy，复用项目既有私有缓存1.16.2；未安装新依赖。首次R合成预检因C locale下中文绝对路径失败，保留失败stdout/stderr并改为工作区相对路径，修复后合成链路PASS才读取真实输入。正式R统计一次运行退出0。单进程×单线程，本地小表并行无明显收益。完整执行日志与原行政文件快照已保留。

独立核验首次对附加Welch区间使用2e−12绝对容差，R qt与SciPy t.ppf的数值反演差导致首项8.56e−12差异触发失败；原失败表保留。仅该附加区间核验容差改为1e−9，最终所有区间最大差4.66e−11；P/BH及其余数值仍按2e−12核对。未改任何效应、P、BH、阈值或统计实现，没有重跑正式科学计算。

**完成范围。** 四模块全部完成；未启动新变量探索、拟时序、TCR/ATAC或临床调整模型。逐供者输入仅保存在本地。当前可调用原生附件工具仅支持pull_request，不能接收Markdown/PNG/HTML文件；未误用附件类型、外传或修改共享权限。提供本地报告、完整图和无供者标识的HTML主图汇总供打开查看。
'''
    (B/'reports/GSE314596_CLINICAL_RESULTS.md').write_text(text,encoding='utf-8')
    # Public-facing local overview contains aggregate statistics and unlabeled dots, no donor input table.
    intro=f'<h1>GSE314596 临床阶段完整图表</h1><p>26作者Label：ICM12、NICM9、Donor5。全部结果保留。全26 EF–Tpex：ρ={v26.rho:.3f}，原始P={v26.p:.4f}，BH q={v26.q:.4f}；原始P&lt;0.05，不称校正显著。</p><p>来源：冻结全CD8计数与六程序midrank；每点一供者，无供者ID。方法：R4.6.1 KW、双侧rank-sum/Spearman；BH族6/18/8/8/8。完整数字见同目录Markdown报告。</p>'
    pictures=''.join(f'<section><h2>{html.escape(name)}</h2><img src="../figures/{name}.png" alt="{name}"></section>' for name in ['01_HF_proportions','02_HF_programs','03_EF_disease21','04_EF_all26','05_MI_ICM12'])
    (B/'reports/GSE314596_MAIN_FIGURES.html').write_text('<!doctype html><meta charset="utf-8"><title>GSE314596 临床结果</title><style>body{max-width:1400px;margin:32px auto;padding:0 24px;font-family:system-ui;line-height:1.65;color:#253243}img{width:100%;height:auto}section{margin-top:36px}h1{font-size:30px}</style>'+intro+pictures,encoding='utf-8')
    shutil.copy2(Path(__file__),B/'code'/Path(__file__).name)
    print('Full result report / 48-test table / 8-KW table / HTML main figures written')
if __name__=='__main__':{'verify':verify,'render':render,'report':report}[sys.argv[1]]()
