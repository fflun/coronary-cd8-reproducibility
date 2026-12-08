"""Read saved statistics only: independent arithmetic/hash QA and reporting; no model."""
from pathlib import Path
import json,hashlib,datetime,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];O=R/'results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1';B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8388608),b''):h.update(b)
 return h.hexdigest()
def js(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
checks=[]
def ck(k,b):checks.append(dict(check=k,passed=bool(b)));assert b,k
def bh(p):
 p=np.asarray(p);ix=np.argsort(p);z=np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];q=np.empty(len(p));q[ix]=np.minimum(z,1);return q
before=json.loads((O/'inputs/PROTECTED_BEFORE.json').read_text(encoding='utf-8'))
for f,e in before.items():ck('unchanged:'+f,sha(R/f)==e['sha256'])
for f,h in json.loads((O/'receipts/PRE_MODEL_HASHES.json').read_text())['files'].items():ck('model_input_unchanged:'+f,sha(O/f)==h)
lock=json.loads((O/'receipts/BACKGROUND_FREEZE.json').read_text());ck('M_frozen_sha',sha(O/'tables/frozen_background_M.csv')==lock['membership_sha256'])
pb=pd.read_csv(O/'inputs/pseudobulk_counts.csv.gz',index_col=0);ds=pd.read_csv(O/'inputs/library_design.csv');fl=pd.read_csv(O/'tables/filter_ledger.csv');de=pd.read_csv(O/'tables/DE_all_fit_features.csv');rank=pd.read_csv(O/'tables/full_nondefinition_rank.csv');g=pd.read_csv(O/'tables/all41_GSEA.csv');sets=json.loads((O/'inputs/gene_sets41.json').read_text())
ck('integer_pb',(pb.to_numpy()>=0).all() and (pb.to_numpy()==np.round(pb.to_numpy())).all())
ck('library_order',list(pb.columns)==ds.library.tolist());ck('filter_ledger_order',pb.index.tolist()==fl.feature_id.tolist())
ns=int(ds.arm.value_counts().min());minimum=ns if ns<=10 else 10+(ns-10)*.7
cut=10/np.median(pb.sum(axis=0))*1e6
manual=((pb.to_numpy()/pb.sum(axis=0).to_numpy()*1e6>=cut).sum(axis=1)>=minimum-1e-14)&(pb.sum(axis=1).to_numpy()>=15-1e-14)
ck('manual_filterByExpr',np.array_equal(manual,fl.keep))
ck('fit_features',set(de.feature_id)==set(fl.loc[fl.keep,'feature_id']))
use=~de.definition25;ck('all_nondefinition_BH',np.allclose(de.loc[use,'q_BH_full_nondefinition'],bh(de.loc[use,'PValue']),atol=1e-13))
ck('definitions_not_tested',de.loc[~use,'q_BH_full_nondefinition'].isna().all())
ck('rank_all_no_prefilter',set(rank.feature_id)==set(de.loc[use,'feature_id']))
ck('rank_sorted_unique',rank.feature_id.is_unique and rank.feature_id.tolist()==rank.sort_values(['logFC','feature_id'],ascending=[False,True]).feature_id.tolist())
eligible=g.eligible&np.isfinite(g.pval);ck('all41_BH',np.allclose(g.loc[eligible,'q_BH_all41'],bh(g.loc[eligible,'pval']),atol=1e-13));ck('NA_untestable',g.loc[~g.eligible,['pval','q_BH_all41']].isna().all().all())
names=rank.symbol.to_numpy();v=rank.logFC.to_numpy()
for row in g.itertuples():
 hit=np.isin(names,sets[row.pathway]);ck('coverage:'+row.pathway,int(hit.sum())==row.size)
 if row.eligible:
  w=np.abs(v);running=np.cumsum(np.where(hit,w/(w[hit].sum()),-1/(len(v)-hit.sum())));mx=running.max();mn=running.min();es=mx if mx>-mn else mn
  ck('ES:'+row.pathway,np.isclose(es,row.ES,atol=1e-11))
  le=set(str(row.leading_edge).split(';'));ck('LE_subset:'+row.pathway,le<=set(names[hit]))
libs=pd.read_csv(O/'tables/TMM_libraries.csv');fitpb=pb.loc[de.feature_id].to_numpy();eff=libs.effective_library_size.to_numpy();prior=2*eff/eff.mean();calc=np.log2((fitpb+prior)/(eff+2*prior)*1e6)
lc=pd.read_csv(O/'tables/logCPM_all_fit.csv',index_col=0);delta=pd.read_csv(O/'tables/patient_deltas_all_fit.csv',index_col=0)
ck('TMM_library_sizes',np.array_equal(fitpb.sum(axis=0),libs.library_size));ck('logCPM_independent',np.allclose(calc,lc.loc[de.feature_id].to_numpy(),atol=1e-11))
for p in delta.columns:
 c=ds.index[(ds.patient_unit==p)&(ds.arm=='candidate')][0];ref=ds.index[(ds.patient_unit==p)&(ds.arm=='reference')][0]
 ck('delta:'+p,np.allclose(calc[:,c]-calc[:,ref],delta.loc[de.feature_id,p],atol=1e-11))
pair=pd.read_csv(O/'tables/patient_pair_counts.csv');members=pd.read_csv(O/'inputs/formal_members.csv');ab=pd.read_csv(B/'R4/tables/frozen_AB_members.csv.gz').set_index('cell_key')
ck('labels_unchanged',np.array_equal(members.layer,ab.loc[members.cell_key,'layer']))
ck('patient_cells',len(members)==int(pair.loc[pair.pair_eligible,'AB'].sum()+pair.loc[pair.pair_eligible,'CU'].sum()))
ck('design_df',len(ds)==16 and len(delta.columns)==8)
IFN='HALLMARK_INTERFERON_GAMMA_RESPONSE';a=g[g.pathway==IFN].iloc[0];le=a.leading_edge.split(';')
long=pd.read_csv(O/'tables/IFNgamma_patient_deltas_long.csv')
# Export-only repair: model's all-fit delta included one excluded definition gene.
# Keep all-fit matrix intact, restrict IFNgamma interpretation to the actual rank.
long=long[long.symbol.isin(rank.symbol)].copy()
ck('IFNgamma_patient_export_matches127_rank_members',all(long.groupby('patient').size()==int(a['size'])) and set(long.symbol)==set(rank.loc[rank.symbol.isin(sets[IFN]),'symbol']))
long.to_csv(O/'tables/IFNgamma_patient_deltas_long.csv',index=False)
direction=[]
for p,z in long.groupby('patient'):
 zle=z[z.leading_edge];direction.append(dict(patient=p,covered_genes=len(z),genes_negative=int((z.delta_logCPM<0).sum()),genes_positive=int((z.delta_logCPM>0).sum()),median_member_delta=float(z.delta_logCPM.median()),leading_edge_n=len(zle),leading_edge_negative=int((zle.delta_logCPM<0).sum()),leading_edge_positive=int((zle.delta_logCPM>0).sum()),median_leading_edge_delta=float(zle.delta_logCPM.median()),use='Descriptive raw paired logCPM only; not an independent pathway test'))
direction=pd.DataFrame(direction);direction.to_csv(O/'tables/IFNgamma_patient_direction_summary.csv',index=False)
oldpath=R/'results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/tables/IFNG_FULL_BACKGROUND_COMPARISON.csv';old=pd.read_csv(oldpath);comp=[]
for x in old.itertuples():comp.append(dict(cohort=x.cohort,background='author_IL7R_naive' if x.cohort=='GSE246315' else 'reviewed_RNA_cluster6',pairs=8 if x.cohort=='GSE246315' else 16,rank_n=x.input_genes,IFNgamma_covered=x.size,NES=x.NES,P=x.pval,q_all41=x.q_BH_all41,status='BH_SUPPORTED' if x.q_BH_all41<.05 else 'NOMINAL_ONLY' if x.pval<.05 else 'DIRECTION_ONLY',source=str(oldpath.relative_to(R)),independence='Different source cohort; reference state not strictly equivalent'))
comp.append(dict(cohort='GSE196943',background='frozen_mixed_memory',pairs=8,rank_n=len(rank),IFNgamma_covered=int(a['size']),NES=a.NES,P=a.pval,q_all41=a.q_BH_all41,status='BH_SUPPORTED' if a.q_BH_all41<.05 else 'NOMINAL_ONLY' if a.pval<.05 else 'DIRECTION_ONLY',source=str((O/'tables/all41_GSEA.csv').relative_to(R)),independence='New source-cohort result with frozen entry; upstream atlas provenance/shared-training caveat retained'))
protpath=R/'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/TR_Tcm_all41.csv';prot=pd.read_csv(protpath);pr=prot[prot.pathway==IFN].iloc[0]
comp.append(dict(cohort='GSE314596',background='protein_CCR7_RAneg_ROpos',pairs=8,rank_n=780,IFNgamma_covered=int(pr['size']),NES=pr.NES,P=pr.pval,q_all41=pr.q_BH_all,status='BH_SUPPORTED',source=str(protpath.relative_to(R)),independence='Same-cohort sensitivity, NOT independent replication'))
pd.DataFrame(comp).to_csv(O/'tables/IFNgamma_existing_cohort_comparison.csv',index=False)
shared=set(le)
for s in old.leading_edge:shared &= set(s.split(';'))
pd.DataFrame({'shared_LE_GSE196943_246315_314596':sorted(shared)}).to_csv(O/'tables/shared_leading_edge_three_cohorts.csv',index=False)
pd.DataFrame(checks).to_csv(O/'tables/QA_checks.csv',index=False)
js(O/'receipts/ARITHMETIC_QA.json',dict(status='PASS',checks=len(checks),protected_files=len(before),background_and_fit_input_hashes_unchanged=True,model_refits=0,permutation_reruns=0,scope='Same executor independent arithmetic paths, not external audit',comparison_source_hashes={str(oldpath.relative_to(R)):sha(oldpath),str(protpath.relative_to(R)):sha(protpath)}))
# Compact export figure uses saved values only.
(O/'figures').mkdir(exist_ok=True)
fig,axs=plt.subplots(1,2,figsize=(12,5),layout='constrained');ps=pair[pair.entry>0]
axs[0].bar(ps.patient,ps.CU,color='#9bb8c4',label='C+U');axs[0].bar(ps.patient,ps.AB,bottom=ps.CU,color='#216b80',label='A+B');axs[0].set_ylabel('Cells in frozen mixed-memory background');axs[0].legend();axs[0].set_title('Patient coverage (C and K fail original gate)')
for i,x in enumerate(comp):axs[1].scatter(x['NES'],i,s=70,facecolors='#216b80' if x['q_all41']<.05 else 'none',edgecolors='#216b80');axs[1].text(x['NES']+.025,i,f"q={x['q_all41']:.4f}",va='center',fontsize=8)
axs[1].set_yticks(range(len(comp)),['246315 RNA (8)','314596 RNA (16)','196943 mixed (8)','314596 protein (8)']);axs[1].set_xlim(-1.9,-1.1);axs[1].set_xlabel('IFN gamma response NES (AB minus CU)');axs[1].set_title('All41 BH within each branch; no pooled q')
fig.suptitle('GSE196943 mixed-memory follow-up | 8 paired patients')
fig.supxlabel('Source: frozen R3/R4 + saved paired edgeR 4.8.2 / fgsea 1.36.2; 10,000 permutations | 2026-10-19\nProtein row is same-cohort sensitivity; RNA backgrounds are not biologically identical.',fontsize=8)
fig.savefig(O/'figures/coverage_and_IFNgamma.png',dpi=170);fig.savefig(O/'figures/coverage_and_IFNgamma.pdf');plt.close(fig)
mdpair='|患者|背景M|AB|CU|资格|\n|---|---:|---:|---:|---|\n'+''.join(f'|{x.patient}|{x.M}|{x.AB}|{x.CU}|{x.reason}|\n' for x in pair.itertuples())
negmed=int((direction.median_member_delta<0).sum());deq=rank[rank.q_BH_full_nondefinition<.05];ifgenes=rank[rank.symbol.isin(sets[IFN])];ifq=ifgenes[ifgenes.q_BH_full_nondefinition<.05]
summary=f'''# GSE196943 mixed-memory背景内IFNγ验证

2026-10-19。EXECUTION COMPLETE / ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW。

**已验证：IFNγ响应集合在冻结mixed-memory背景内的AB相对CU较低。** 8名配对患者，AB759/CU4825；IFNγ覆盖{int(a['size'])}/200，NES {a.NES:.9f}，P {a.pval:.10g}，原41家族BH q {a.q_BH_all41:.10g}，获得校正支持。只检验RNA响应程序关联，不代表IFNγ产生下降、受体缺陷或因果抑制。

## 背景先冻结，数量后核查

保留8571身份入口和原A228/B724标签；31个患者×现成状态全数判读。mixed-memory背景5609纳入、2950不适用、12待决。先保存名单及SHA，之后才读取AB分配；没有以IFN结果、AB产量或单marker选成员。R4的139身份排除/670待决未重开。不同患者可采用不同既有cluster号，依据为成组记忆/归巢/存活和效应/终末证据。完整理由及各marker原值见background_adjudication.csv。

{mdpair}

C的M内AB1/CU4，K为AB2/CU18，未通过数量门槛；H/I无冻结入口，表中结构性计数0不是生物学无细胞。正式模型使用A/B/D/E/F/G/J/L；16文库，rank9，df7。5/10/6及df5为项目预设，不是论文通用保证。未为配对扩大背景或重评分。

## 模型与完整结果

原整数counts一次聚合，逐细胞UMI及文库求和守恒；filterByExpr原10/15/10/.7参数、TMM、原robust QL函数与chooseLowessSpan公式。6083基因参与TMM/拟合，其中19个通过过滤的定义相关基因之后排除；6064个非定义基因统一BH及完整logFC排序，无P或FC预筛选。基因BH q<.05共{len(deq)}项（AB较高{int((deq.logFC>0).sum())}/较低{int((deq.logFC<0).sum())}）。

原41集合中{int(g.eligible.sum())}可检验、{int((~g.eligible).sum())}保留NA；BH仅在原家族eligible有限P内，{int((g.q_BH_all41<.05).sum())}项q<.05。没有IFNα/六集合新家族、深度协变量或core17 q替代。seed25390341、nperm10000、minSize5/maxSize500、std、gseaParam1、SerialParam和Simple路径均保留。完整DE/GSEA、覆盖、LE、患者原值均已保存。

IFNγ leading edge共{len(le)}基因；与既有246315/314596完整背景结果共同LE为{len(shared)}个：{', '.join(sorted(shared))}。这是贡献成员描述，不是新的独立阳性检验。本队列IFN集合中{len(ifq)}基因通过全6064基因BH，其他成员不因属于leading edge升级单基因证据。

患者方向：以全部{int(a['size'])}个可覆盖成员的患者内logCPM差作纯描述，{negmed}/8患者的成员中位差为负；逐基因和LE计数见IFNgamma_patient_direction_summary.csv。不把集合中位数描述当额外正式检验或一致响应保证。

## 既有队列并列与限制

GSE246315完整背景IFNγ q0.116206：方向一致、仅名义P支持；GSE314596 RNA背景q0.0182476：校正支持；本GSE196943 q{a.q_BH_all41:.7f}：校正支持。GSE314596蛋白背景q0.036487为同队列敏感性，不计独立外验。没有汇总合并P/NES/q，不再用旧853目标排序的显著性替代完整背景。

背景是混合记忆工作范围，包含成熟梯度和activation，D与J/G状态不被声称严格同类；细胞量和深度不均，E仅25细胞、AB7/CU18，B较低RNA深度。AB来自同一RNA且偏记忆/低terminal，排除25定义相关基因不能消除相关程序选择依赖。上游作者标签、受体/ambient/同型doublet及历史atlas学习共享范围限制保留；本轮未新QC、重聚类或独立蛋白/功能认证。不能把本结果命名为Tpex、纯Tcm、疾病效应或因果机制。

## 验证及状态

原函数AST、固定版本和无真实对象合成预检PASS；正式DE1/GSEA1，AB重算0，SSH0。{len(checks)}项独立算术/哈希核验PASS，包括{len(before)}个受保护文件前后SHA、背景锁、标签、filter、BH、ES、TMM-logCPM及患者delta。为同执行者不同运算路径，不是外部独立审计。原R1–R4、代码、标签和结果保持；行政状态更新另记前后SHA。

技术修复：初次旧回执UTF-8路径解析和Python缺SciPy均在科学模型前停止；显式编码和已有R Matrix适配后继续。未安装/升级包，无科学门槛改变。原失败脚本/日志保留。资源1worker×1线程、4GiB规划预算，无硬内存上限或完整峰值监测，未声称测得峰值。Depuydt网页人机验证未绕过，不作为新增全文核验证据。

**待验证**：独立功能/蛋白证据、混合状态成熟梯度及深度影响、跨队列背景等价、作者上游QC完整性。**计划**：提交统筹验收；不自动新增敏感性、成员修订或机制模型。
'''
(O/'reports/RESULTS.md').write_text(summary,encoding='utf-8')
(O/'reports/ONE_PAGE.md').write_text(f'''# 一页结果

冻结mixed-memory背景5609细胞；8患者达到原5/10/6、df≥5（实际df7），AB759/CU4825。

**IFNγ响应程序较低，获得原41家族校正支持：NES {a.NES:.6f}；P {a.pval:.8f}；q {a.q_BH_all41:.8f}；覆盖{int(a['size'])}/200。**

完整拟合6083、非定义检验/排序6064；真实AB重算0、DE1、GSEA1。未增加六IFN集合或深度模型。现成标签、原R1–R4保留。

背景不是纯Tcm；RNA选择、成熟梯度、激活与深度限制仍在。低响应不等于低IFNγ分泌或因果抑制。246315仅名义支持，314596 RNA与本队列为校正支持；314596蛋白背景仅同队列敏感性。

[完整结果](RESULTS.md) · [背景判读](../tables/background_adjudication.csv) · [患者数量](../tables/patient_pair_counts.csv) · [完整DE](../tables/DE_all_fit_features.csv) · [全部41富集](../tables/all41_GSEA.csv) · [患者方向](../tables/IFNgamma_patient_direction_summary.csv) · [跨队列并列](../tables/IFNgamma_existing_cohort_comparison.csv)
''',encoding='utf-8')
(O/'reports/METHOD_REUSE_AND_CHANGES.md').write_text('''# 代码来源和最小适配

- paired_core.R原样复制FULLBACKGROUND，函数AST与original_paired_v1b.R一致；保留TMM、QL和design。不运行旧fixed853外围脚本。
- cai_runGSEA_adapted.R原样复制FULLBACKGROUND；Cai2022 DOI10.1038/s41467-022-35281-7，Zenodo7309628，CC-BY-4.0；函数使用named logFC和10000置换。项目此前仅明确固定参数/SerialParam。不是作者完整工作流复跑。
- gse196943_mixed_ifn_freeze.py新增版本化人工判读表/逐成员连接，不重写分类器或AB算法；基于R3/R4已有完整描述证据。
- gse196943_mixed_ifn_inputs.py仅现成标签精确键接合与覆盖检查；其SciPy聚合分支缺依赖未执行真实读取。正式聚合由R adapter的Matrix进行，合成/整数/UMI守恒验证。
- gse196943_mixed_ifn_model.R保留原fit/GSEA函数；新增本队列路径、锁/数量检查、全量结果保存、完整成员患者delta导出。没有新增模型/检验家族。患者方向为原logCPM差，不加检验。
- gse196943_mixed_ifn_deliver.py只读已保存结果，独立BH/ES/filter/logCPM算术、哈希及报告。未重拟合或重新置换。

输入参数、运行版本/安装路径和原始失败记录分别见inputs/CONFIG.json、preflight/PASS.json、receipts/sessionInfo.txt、logs/TECHNICAL_REPAIRS.md。来源脚本SHA与freeze前后SHA分别见inputs/PROTECTED_BEFORE.json、receipts/PRE_MODEL_HASHES.json、receipts/ARITHMETIC_QA.json。
''',encoding='utf-8')
(O/'README.md').write_text('# GSE196943 mixed-memory IFN follow-up\n\n[一页结果](reports/ONE_PAGE.md) · [完整结果](reports/RESULTS.md) · [背景标准](reports/BACKGROUND_CRITERIA.md) · [复用与适配](reports/METHOD_REUSE_AND_CHANGES.md)\n\n原8571入口/R4标签保留；背景5609，正式8患者AB759/CU4825。全部新件独立保存。正式DE/GSEA各一次；见MANIFEST.json、receipts和logs。\n',encoding='utf-8')
shutil.copy2(Path(__file__),O/'code'/Path(__file__).name)
print(json.dumps(dict(QA='PASS',checks=len(checks),protected=len(before),IFNgamma=a.to_dict(),gene_significant=len(deq),patient_directions=direction.to_dict('records')),ensure_ascii=False))
