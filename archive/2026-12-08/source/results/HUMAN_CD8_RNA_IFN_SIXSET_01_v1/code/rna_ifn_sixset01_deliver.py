"""Validate and report the authorized four-cohort IFN six-set run; no inference reruns."""
from pathlib import Path
import json,hashlib,shutil,datetime,html
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1'
P=R/'results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def write(p,s):p.write_text(s,encoding='utf-8')
checks=[]
def ck(name,x):checks.append(dict(check=name,passed=bool(x)));assert x,name
def md(d):
    return '\n'.join(['| '+' | '.join(map(str,d.columns))+' |','| '+' | '.join(['---']*len(d.columns))+' |']+['| '+' | '.join(str(x) for x in row)+' |' for row in d.itertuples(index=False,name=None)])
def csv(name,d):d.to_csv(W/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA')
cfg=json.loads((W/'inputs/RUN_CONFIG.json').read_text(encoding='utf-8'))
draft=json.loads((W/'inputs/ORIGINAL_REVIEW_ONLY.json').read_text(encoding='utf-8'))
ck('approved exact within-cohort family',cfg['approved'] and cfg['selected_family']=='WITHIN_COHORT6' and cfg['BH_planned_n_per_cohort']==6)
ck('frozen parameters unchanged',cfg['parameters']==draft['parameters'])
ck('original draft preserved',sha(W/'inputs/ORIGINAL_REVIEW_ONLY.json')==sha(P/'inputs/SIX_SET_REVIEW_ONLY.json'))
sets=json.loads((W/'inputs/FROZEN_SIX_SETS.json').read_text(encoding='utf-8'))
ck('frozen six set hash',sha(W/'inputs/FROZEN_SIX_SETS.json')=='fbf40df53d3d6be708a6e1a35c45cdfe6fa7e80fe16162fff5a061b48d46f9ec')
d=pd.read_csv(W/'run/six_set_results.csv');ids=cfg['analysis_ids'];names=list(sets)
d=d.set_index(['analysis_id','pathway']).loc[pd.MultiIndex.from_product([ids,names])].reset_index()
ck('all24 rows retained',len(d)==24 and not d.duplicated(['analysis_id','pathway']).any())
ck('22 finite tests',d.pval.notna().sum()==22)
ck('NA alpha-only exact identities',set(d.loc[d.pval.isna(),'analysis_id'])=={ids[0],ids[2]} and d.loc[d.pval.isna(),'pathway'].eq('alpha_not_gamma').all())
ck('NA p q ES NES',d.loc[~d.eligible,['pval','q_BH_sensitivity','NES','ES']].isna().all().all())
ck('BH fixed n6',d.BH_family_planned_n.eq(6).all())
rankhash=json.loads((W/'inputs/RANK_HASHES.json').read_text(encoding='utf-8'));catalog=json.loads((W/'inputs/ANALYSIS_CATALOG.json').read_text(encoding='utf-8'))
for c,h in zip(catalog,rankhash):
    aid=c['analysis_id'];rr=pd.read_csv(W/h['snapshot']);genes=set(rr[c['symbol_column']]);dd=d[d.analysis_id==aid]
    ck(aid+' frozen rank SHA',sha(W/h['snapshot'])==h['sha256']==sha(R/h['source']))
    ck(aid+' rank count',len(rr)==h['n'])
    ck(aid+' six planned rows',len(dd)==6)
    ok=dd.pval.notna();ps=dd.loc[ok,'pval'].to_numpy();order=np.argsort(ps,kind='stable')
    adj=np.minimum(1,np.minimum.accumulate((ps[order]*6/np.arange(1,len(ps)+1))[::-1])[::-1]);restored=np.empty(len(ps));restored[order]=adj
    ck(aid+' independent BH arithmetic n6',np.allclose(dd.loc[ok,'q_BH_sensitivity'],restored,rtol=1e-12,atol=1e-14))
    ck(aid+' tested_n',dd.BH_family_tested_n.eq(ok.sum()).all())
    for _,row in dd.iterrows():
        ss=set(sets[row.pathway]);ck(aid+' '+row.pathway+' coverage',len(ss&genes)==row.covered_n)
        if row.eligible:
            le=set(str(row.leading_edge).split(';'));ck(aid+' '+row.pathway+' LE subset',le<=ss&genes)
    ck(aid+' completed receipt',json.loads((W/'run'/f'{aid}_COMPLETE.json').read_text(encoding='utf-8'))['status']=='COMPLETE')
ck('opposite direction retained',len(d[(d.analysis_id=='GSE246315')&(d.pathway=='alpha_not_gamma')&(d.NES>0)])==1)
ck('eight significant within-cohort results',int((d.q_BH_sensitivity<.05).sum())==8)
protected=json.loads((W/'inputs/PROTECTED_HASHES.json').read_text(encoding='utf-8'))
for path,h in protected.items():ck('protected unchanged '+path,sha(R/path)==h)
env=json.loads((W/'receipts/ENVIRONMENT_PREFLIGHT.json').read_text(encoding='utf-8'));science=json.loads((W/'receipts/SCIENCE_COMPLETE.json').read_text(encoding='utf-8'))
ck('preflight config bound',env['status']=='PASS' and env['config_sha256']==sha(W/'inputs/RUN_CONFIG.json'))
ck('four scientific calls no DE',science['real_GSEA_calls']==4 and science['real_DE']==0)
d['q_scope']='WITHIN_COHORT_6_PLANNED_INCLUDING_NA_NOT_GLOBAL'
d['direction']=np.where(d.NES.isna(),'UNTESTABLE',np.where(d.NES<0,'negative','positive'))
csv('ALL24_SIX_SET_RESULTS.csv',d)
counts=d.groupby('analysis_id',sort=False).agg(planned=('pathway','size'),tested=('eligible','sum'),q_lt05=('q_BH_sensitivity',lambda x:(x<.05).sum()),positive_NES=('NES',lambda x:(x>0).sum())).reset_index();csv('COHORT_SUMMARY.csv',counts)
old=pd.read_csv(P/'tables/EXISTING_IFNG_EVIDENCE.csv');old=old[old.role=='PRIMARY']
comp=old[['analysis_id','NES','pval','q_existing_original_family']].merge(d[d.pathway=='gamma_full'][['analysis_id','NES','pval','q_BH_sensitivity']],on='analysis_id',suffixes=('_old41','_new6'),validate='one_to_one')
csv('OLD41_VS_NEW6_GAMMA_SEPARATE_FAMILIES.csv',comp)
audit=[]
for k,v in sets.items():
    for g in v:audit.append(dict(set_name=k,gene=g,original_gamma_alpha_partition='shared' if g in sets['shared_gamma_alpha'] else 'gamma_only' if g in sets['gamma_not_alpha'] else 'alpha_only'))
csv('FROZEN_SIX_SET_MEMBERS.csv',pd.DataFrame(audit))
summary=d.pivot(index='pathway',columns='analysis_id',values='q_BH_sensitivity').reindex(index=names,columns=ids)
display=summary.copy().map(lambda x:'NA' if pd.isna(x) else f'{x:.6f}');display.columns=['253903','246315','314596','196943'];display=display.reset_index();display['pathway']=['γ200','α97','共享73','γ-only127','α-only24','γ196']
write(W/'reports/RESULTS.md',f'''# 四队列RNA辅助问题A、B：六集合执行结果

**已按用户批准完成。** 四套最新完整排序853/3447/1159/6064，各串行调用一次既有run_sets；24计划项、22可检验。每队列BH固定n=6，即使α-only覆盖不足也计入规模；没有跨队列统一校正。本轮DE=0、蛋白重跑=0、新评分/标签/深度模型/同义名映射=0。

下表为本次队列内计划6项BH q，全部结果保留；完整NES、P、覆盖、leadingEdge与NA在 [ALL24表](../tables/ALL24_SIX_SET_RESULTS.csv)。

{md(display)}

## 结果回答什么

- **辅助A（响应成员拆分）：** γ200在253903、314596、196943队列内q<0.05，246315不显著。α97和共享73在四队列均为负方向，但均未达到队列内q<0.05。γ-only127在253903（q0.041363）和314596（q0.045244）达到该阈值；196943（q0.082927）和246315（q0.300912）未达到。不能用一项显著、另一项不显著推出两项效应存在显著差异，也不能据此断定IFNγ刺激特异性。
- **辅助B（删除4个交叠成员）：** γ196在253903、314596、196943仍为负且队列内q<0.05；246315为负但不显著（q0.346441）。支持前三队列的负向集合信号并非完全依靠B2M/CCL5/GZMA/KLRK1这四成员，不能提升为已识别上游因果机制。γ196保留72共享+124γ其余，原γ200保持73+127。
- **完整保留相反/不足结果：** 246315 α-only9/24为正NES=0.805485，P/q=0.711044，标低覆盖5–9；196943 α-only12/24为负NES=−0.837384、q0.684649，均不显著。253903 α-only3/24、3145964/24未运行，ES/NES/P/q均NA，不作0或阴性结果解释。

## 与历史结果的关系

本次γ200是六集合运行中的参照项，P/NES及q属于本次运行，不替换历史41集合主结果。历史246315原41家族q=0.116206原样保留，本次六集合γ200 q=0.300912另列。两次GSEA运行的P/NES并非同一结果表，不能只把差异说成BH分母改变；[分列对照](../tables/OLD41_VS_NEW6_GAMMA_SEPARATE_FAMILIES.csv)同时保留原/新NES、P、q。

历史原41按可检验集合进行BH；本次按用户批准的**6个计划项**计规模，2个不可检验项虽不产生P/q仍纳入各自家族的n=6。四队列是四个独立家族；跨队列方向与重复只描述，不声称全局FDR控制。不同背景、RNA选择定义及覆盖差异仍存在；低响应不等于低IFNγ产生或因果抑制。shared/γ-only/α-only仅是Hallmark集合关系。

## 冻结方法与来源

原run_sets/family_BH动态提取自既有项目IFN_FOLLOWUP_01脚本；Cai适配runGSEA来自Zenodo7309628、CC-BY-4.0，原声明随附。fgsea1.36.2、BiocParallel1.44.0；seed25390341、nperm10000、min5/max500、std、gseaParam1、logFC降序/同值按符号、SerialParam、线程1未改。源码和配置在code/、inputs/，真实启动/完成与版本/路径见receipts/、run/和logs/。

**未推进模块：** 主问题描述结果不重算，蛋白6×2不重复，第二阶段状态/深度仍仅准备并优先复用旧分支，受体下游不推进。MARCHF1/WARS1及253903 SOD2保持冻结符号状态。
''')
write(W/'reports/ONE_PAGE.md',f'''# IFN六集合辅助分析已完成

24计划项、22可检验，四队列各自BH n=6；无新DE。以下为队列内q，非跨队列全局q。

{md(display)}

γ196删除4个交叠成员后，253903/314596/196943仍有负向集合证据，246315不显著。α97/共享73均负向但均不显著；不能据此证明γ特异性。246315 α-only为正且不显著（NES0.805485，q0.711044），完整保留。两个NA为253903/314596 α-only覆盖3/4，未运行但仍计入各队列6项。

历史246315原41 q0.116206及全部蛋白结果未覆盖。所有跨队列比较仅描述；低响应不等于IFNγ产生下降或因果抑制。

[完整报告](RESULTS.md) · [全部24项](../tables/ALL24_SIX_SET_RESULTS.csv) · [配置](../inputs/RUN_CONFIG.json) · [原/新γ结果分列](../tables/OLD41_VS_NEW6_GAMMA_SEPARATE_FAMILIES.csv)
''')
write(W/'reports/EXECUTION_AND_REUSE.md','''# 执行及最小适配记录

原审阅配置未改写；新RUN_CONFIG明确选择用户批准WITHIN_COHORT6、approved=true。执行前保存原配置、四个排序逐字节快照、六集合、代码来源和99个保护文件SHA。正式本地R进程UTC 2026-10-19 14:54:16–14:54:18，四队列串行调用各1次；无网络/SSH、无依赖安装。R内部时间为机器本地时间（比UTC日志晚8小时），以启动器带时区时间为准。

预检技术修复保留原日志：attempt01因入口漏加既有用户R库而找不到Rcpp；核实此前成功环境后加回原库，Rcpp1.1.2，不升级/安装。attempt02合成GSEA与BH测试已完成，但digest(file=中文路径)读取失败；改用既有二进制连接readBin后digest，与Python SHA匹配。attempt03复用已通过的合成结果，仅完成SHA/回执；没有重复科学模型。

报告整理attempt01因Python默认GBK读取含中文路径的UTF-8环境回执失败；改为显式UTF-8后继续，仅重做整理与核验，未重跑GSEA。失败位置保存在logs/delivery_attempt01_failure.txt。

真实执行attempt01退出0。fgsea发出建议改用Multilevel的常规警告；按批准的nperm10000保留fgseaSimple。R启动C.UTF-8 locale警告保留，入口随后设置Windows UTF-8，文件/符号/哈希核验通过。没有参数/数据冲突。

核心run_sets、family_BH、Cai runGSEA均复用且未改。适配入口仅增加固定n6/排序长度断言、逐队列开始/完成回执和原始6项保存，以及Windows中文路径SHA读取兼容；完整差异见code/ADAPTER_CHANGES.patch。原项目代码来源及Cai CC-BY-4.0声明在code/reference/；其中历史相对路径按原准备目录解读，不声称复跑整份作者脚本。

第二方向状态/深度、蛋白背景和原41结果均未重跑；未改变模型设置、思考深度、快速模式。完整运行日志和失败现场保留。当前科学结论的范围仍受背景可比性、RNA定义选择和集合覆盖限制。
''')
write(W/'README.md','''# HUMAN-CD8-RNA-IFN-SIXSET-01

用户已批准四RNA队列辅助A/B；已完成，勿重复启动。入口：[一页结果](reports/ONE_PAGE.md)、[完整结果](reports/RESULTS.md)、[全部24项](tables/ALL24_SIX_SET_RESULTS.csv)。

inputs/RUN_CONFIG.json是执行配置；原草案另存，历史草案未改。inputs/frozen_ranks保存四个最新完整排序快照，FROZEN_SIX_SETS.json为原集合；RANK_HASHES/PROTECTED_HASHES留身份。run/保存每队列开始/完成回执和未经BH的6项结果，最终六项BH使用固定n6。tables/包含完整结果及核验；logs/保留三次环境预检和一次正式执行stdout/stderr、退出码、UTC时间。

代码位于项目scripts/并复制到code/。prepare创建新目录且拒绝覆盖现有任务；launch preflight验证原环境，launch execute拒绝已启动任务；deliver仅核验和报告，不重跑科学计算。本任务已运行成功，复现应使用审阅后的新输出目录，不删除回执或绕过防重复保护。

环境预检与正式运行分别计数；无新DE、评分、标签、匹配、蛋白背景或受体推断。4家族各6计划项，不能称全局BH。非显著、正向和未检验项全部保留。
''')
(W/'figures').mkdir(exist_ok=True)
nes=d.pivot(index='pathway',columns='analysis_id',values='NES').reindex(index=names,columns=ids)
fig,ax=plt.subplots(figsize=(10,6.8));cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#d9d9d9')
im=ax.imshow(np.ma.masked_invalid(nes.to_numpy()),cmap=cmap,vmin=-1.8,vmax=1.8,aspect='auto')
ax.set_xticks(range(4),['253903 | 7 pairs','246315 | 8 pairs','314596 | 16 pairs','196943 | 8 pairs'])
ax.set_yticks(range(6),['gamma200','alpha97','shared73','gamma-only127','alpha-only24','gamma196'])
for i,k in enumerate(names):
    for j,aid in enumerate(ids):
        row=d[(d.analysis_id==aid)&(d.pathway==k)].iloc[0]
        s=f'NA\n{row.covered_n}/{row.defined_n}' if not row.eligible else f'NES {row.NES:.3f}\nq {row.q_BH_sensitivity:.3f}'+(' *' if row.q_BH_sensitivity<.05 else '')+f'\n{row.covered_n}/{row.defined_n}'
        ax.text(j,i,s,ha='center',va='center',fontsize=9,color='white' if row.eligible and row.NES< -1 else 'black')
ax.set_title('Frozen RNA ranks: AB minus C+U\nSix planned tests per cohort; all results retained',fontsize=13)
fig.colorbar(im,ax=ax,label='NES',fraction=.025,pad=.025)
fig.text(.03,.02,'* Within-cohort BH q<0.05, n=6 including untestable rows; not global correction.\nSource: four fixed full ranks (853/3447/1159/6064). fgsea 1.36.2; nperm=10000; seed=25390341.\nDifferent backgrounds and coverage; shared/unique membership does not establish ligand specificity.',fontsize=8)
fig.tight_layout(rect=[0,.10,1,1]);fig.savefig(W/'figures/SIX_SET_ALL24.png',dpi=180);fig.savefig(W/'figures/SIX_SET_ALL24.pdf');plt.close(fig)
csv('VERIFICATION.csv',pd.DataFrame(checks))
receipt=dict(status='NUMERIC_PASS_AWAITING_VISUAL_CHECK',checks=len(checks),protected_files_unchanged=len(protected),planned=24,tested=22,
    real_GSEA_calls=4,real_DE=0,within_cohort_BH_n=6,global_BH=False,q_lt05=8,blockers='none',config_sha256=sha(W/'inputs/RUN_CONFIG.json'))
put(W/'receipts/NUMERIC_VERIFICATION.json',receipt)
for p in [Path(__file__),R/'scripts/rna_ifn_sixset01_prepare.py']:shutil.copyfile(p,W/'code'/p.name)
index='<!doctype html><meta charset="utf-8"><title>RNA IFN六集合结果</title><style>body{font:16px system-ui;max-width:1100px;margin:35px auto;padding:20px}td,th{border:1px solid #ccd;padding:8px}table{border-collapse:collapse}img{max-width:100%}</style><h1>RNA IFN六集合：已完成</h1><p>24计划项、22可检验；每队列BH固定n=6，非跨队列全局校正。原41及蛋白结果保留。</p>'+display.to_html(index=False)+'<p><a href="reports/RESULTS.md">完整报告</a> · <a href="tables/ALL24_SIX_SET_RESULTS.csv">完整24项</a> · <a href="inputs/RUN_CONFIG.json">批准配置</a></p><img src="figures/SIX_SET_ALL24.png"><p>不同背景和覆盖仍限制解释；低响应不等于IFNγ产生下降或因果抑制。</p>'
write(W/'INDEX.html',index)
print(json.dumps(receipt,ensure_ascii=False,indent=2))
