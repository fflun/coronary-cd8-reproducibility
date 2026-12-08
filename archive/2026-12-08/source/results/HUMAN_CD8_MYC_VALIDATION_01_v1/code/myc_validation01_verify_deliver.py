"""Independent arithmetic checks and complete local MYC delivery; no model fitting."""
from pathlib import Path
import os,sys,json,hashlib,html,shutil,re
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1';B=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import rankdata
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(n):return pd.read_csv(R/'tables'/n)
def js(n):return json.loads((R/'receipts'/n).read_text(encoding='utf-8'))
checks=[]
def ck(name,value,detail=''):
 checks.append(dict(check=name,passed=bool(value),detail=str(detail)))
 if not value:raise AssertionError(name+': '+str(detail))
def bh(p):
 p=np.asarray(p);o=np.argsort(p);v=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);out=np.empty(len(p));out[o]=v;return out
for n in ['local_preflight.json','depth_complete.json','external_complete.json','external_aggregation_complete.json','Marchingo_complete.json','perturbation_gsea_complete.json']:ck(n,js(n)['status'] in ['PASS','COMPLETE'])
for row in js('baseline_source_manifest.json'):ck('baseline unchanged '+Path(row['source']).name,sha(Path(row['source']))==row['sha256'])
for row in js('external_input_manifest.json'):ck('external source unchanged '+Path(row['path']).parent.name+'/'+Path(row['path']).name,sha(Path(row['path']))==row['sha256'])
base=pd.read_csv(B/'tables/all_tested_gene_effects.csv');depth=read('depth_all530_gene_effects.csv');ext=read('GSE246315_all_tested_gene_effects.csv');cls=read('MYC_all200_classification_and_baseline.csv');sets=json.loads((R/'inputs/gene_sets41.json').read_text(encoding='utf-8'));defs=pd.read_csv(R/'inputs/definition.csv').gene
ck('MYC200 exact frozen members',set(cls.gene)==set(sets['HALLMARK_MYC_TARGETS_V1']) and len(cls)==200)
ck('19 leading edge preserved',cls.baseline_leading_edge.sum()==19)
ck('depth same530 tests',list(depth.feature_id)==list(base.feature_id))
for n,d in [('depth',depth),('external',ext)]:
 ck(n+' gene BH',np.max(np.abs(bh(d.PValue)-d.q_BH_all))<1e-12)
 ck(n+' no definition genes',not set(d.feature_id if n=='depth' else d.symbol)&set(defs))
 ck(n+' finite tests',np.isfinite(d[['logFC','PValue','q_BH_all']].to_numpy()).all())
for n,rank,df in [('depth_model_design.csv',18,14),('GSE246315_design_matrix.csv',12,10)]:
 x=read(n).iloc[:,1:].to_numpy(float);ck(n+' rank',np.linalg.matrix_rank(x)==rank);ck(n+' residual df',len(x)-rank==df)
# Full external filtering, from integer pseudobulk rather than model output.
pb=pd.read_csv(R/'inputs/GSE246315_pseudobulk.csv.gz');x=pb.iloc[:,1:].to_numpy();lib=x.sum(axis=0);cut=10/np.median(lib)*1e6;keep=((x/lib*1e6>=cut).sum(axis=1)>=10.7-1e-14)&(x.sum(axis=1)>=15)
ledger=read('GSE246315_all33538_filter_ledger.csv');ck('external filter independent full33538',np.array_equal(keep,ledger.filter_pass))
ck('external integer counts',np.all(x>=0)&np.all(x==np.rint(x)));ck('external 11 pairs A792 B839',js('external_complete.json')['A']==792 and js('external_complete.json')['B']==839)
es_errors=[]
for label in ['depth_fixed41','baseline_MYC_sensitivity','depth_MYC_sensitivity','GSE246315_fixed41','Marchingo_response_in_human_AB']:
 p=read(label+'_programs.csv');v=read(label+'_rank.csv');ok=p.pval.notna();ck(label+' BH',np.max(np.abs(bh(p.loc[ok,'pval'])-p.loc[ok,'q_BH']))<1e-12)
 ck(label+' finite descending unique rank',v.gene.is_unique and np.isfinite(v.logFC).all() and np.all(np.diff(v.logFC)<=0))
 if label in ['depth_fixed41','GSE246315_fixed41']:ss=sets;ck(label+' all41 retained',len(p)==41)
 elif 'MYC_sensitivity' in label:ss={'MYC_full':sets['HALLMARK_MYC_TARGETS_V1'],'MYC_nonstructural':[g for g in sets['HALLMARK_MYC_TARGETS_V1'] if g not in set(cls.loc[cls.category=='ribosomal_structural','gene'])]}
 else:
  m=read('Marchingo_humanRNA_matched_background.csv');ss={'Myc_dependent_WT_higher':m.loc[m.WT_higher_original_threshold,'human_gene'].tolist(),'Myc_repressed_KO_higher':m.loc[m.KO_higher_original_threshold,'human_gene'].tolist()}
 for row in p.itertuples():
  hit=v.gene.isin(ss[row.pathway]).to_numpy();ck(label+' '+row.pathway+' coverage',int(hit.sum())==row.size)
  if pd.isna(row.ES):ck(label+' '+row.pathway+' valid NA',hit.sum()<5 or hit.sum()>500);continue
  w=np.abs(v.logFC.to_numpy());step=np.where(hit,w/max(w[hit].sum(),1e-300),-1/(len(hit)-hit.sum()));running=np.cumsum(step);es=running.max() if running.max()>-running.min() else running.min();err=abs(es-row.ES);es_errors.append(err);ck(label+' '+row.pathway+' independent ES',err<1e-10,err)
s=read('MYC_four_sensitivity_tests.csv');ck('four sensitivity BH',np.max(np.abs(bh(s.pval)-s.q_BH_four_sensitivity_tests))<1e-12)
m=read('Marchingo_all7601_protein_rows.csv');ck('original perturbation WT threshold',np.array_equal(m.WT_higher_original_threshold,m.finite_original_test&(m.WT_vs_KO_log2FC>1)&(m.P_original<.05)));ck('original perturbation KO threshold',np.array_equal(m.KO_higher_original_threshold,m.finite_original_test&(m.WT_vs_KO_log2FC< -1)&(m.P_original<.05)))
matched=read('Marchingo_humanRNA_matched_background.csv');ck('perturbation full273 unique background',len(matched)==273 and matched.human_gene.is_unique);ck('perturbation rank no19 restriction',len(matched)>19 and set(matched.human_gene).issubset(set(base.feature_id)))
pd.DataFrame(checks).to_csv(R/'tables/independent_arithmetic_checks.csv',index=False)
(R/'receipts/independent_QC.json').write_text(json.dumps(dict(status='PASS',checks=len(checks),max_ES_error=max(es_errors),model_refits=0,scope='Same executor independent arithmetic implementation, not external expert review'),indent=2),encoding='utf-8')

plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':160})
colors={'ribosomal_structural':'#3274a1','translation_RNA_processing':'#dc8d2d','other_MYC_targets':'#58a078'}
figs=[]
def save(fig,name,caption):
 fig.text(.01,.01,caption,fontsize=8,va='bottom');fig.tight_layout(rect=[0,.06,1,.96])
 for suffix in ['png','svg','pdf']:fig.savefig(R/'figures'/f'{name}.{suffix}')
 figs.append((name,caption));plt.close(fig)
summary=read('MYC_classification_summary.csv').set_index('category').loc[list(colors)]
fig,axs=plt.subplots(1,3,figsize=(12,4));labels=['Ribosomal\nstructural','Translation /\nRNA processing','Other MYC\ntargets']
for ax,col,title in zip(axs,['defined','evaluable','leading_edge'],['All fixed members (200)','Baseline evaluable members (40)','Baseline leading edge (19)']):
 vals=summary[col];ax.bar(labels,vals,color=list(colors.values()));ax.set_title(title);ax.set_ylabel('Genes');ax.set_ylim(0,max(vals)*1.25)
 for i,n in enumerate(vals):ax.text(i,n+.4,str(n),ha='center')
save(fig,'01_MYC_decomposition','Source: fixed MYC200 + downloaded UniProt annotations; classification independent of significance. Baseline GSE314596: 16 patient pairs.')
gbase=pd.read_csv(B/'tables/all41_programs.csv').rename(columns={'q_BH_all':'q_BH'});gd=read('depth_fixed41_programs.csv');ge=read('GSE246315_fixed41_programs.csv');prog='HALLMARK_MYC_TARGETS_V1'
fig,axs=plt.subplots(1,2,figsize=(12,4.7))
for i,(data,name) in enumerate([(gbase,'GSE314596 baseline'),(gd,'GSE314596 + UMI'),(ge,'GSE246315 external')]):
 r=data[data.pathway==prog].iloc[0];axs[0].scatter(r.NES,2-i,s=90,color=['#3274a1','#dc8d2d','#58a078'][i]);axs[0].text(r.NES+.04,2-i,f'NES {r.NES:.3f}; q {r.q_BH:.4g}; {int(r["size"])}/200',va='center')
axs[0].set_yticks([2,1,0],['Baseline (16 pairs)','Depth sensitivity (16)','External (11)']);axs[0].set_xlim(.5,3);axs[0].set_xlabel('MYC NES; positive = A higher');axs[0].axvline(1,color='.7',ls=':');axs[0].set_title('Fixed41 family: full MYC set')
for i,r in s.iterrows():axs[1].barh(3-i,r.NES,color=['#3274a1','#88b4d0','#dc8d2d','#edc595'][i]);axs[1].text(r.NES+.03,3-i,f'{r.NES:.3f}; q4={r.q_BH_four_sensitivity_tests:.4g}',va='center')
axs[1].set_yticks([3,2,1,0],['Baseline full40','Baseline nonstruct29','Depth full40','Depth nonstruct29']);axs[1].set_xlim(0,3);axs[1].set_title('Prespecified structural-member sensitivity');axs[1].set_xlabel('NES; q4 = BH across four sensitivity tests')
save(fig,'02_MYC_sensitivity_external','Sources: frozen labels/raw-count pseudobulk; paired edgeR4.8.2/fgsea1.36.2; local R4.6.1. Fixed41 BH: baseline/depth32, external36 sets.')
cross=read('MYC_all200_cross_analysis_effects.csv');le=cross[cross.baseline_leading_edge].copy();le=le.sort_values('logFC_baseline')
fig,ax=plt.subplots(figsize=(10,8));y=np.arange(len(le))
for col,offset,c,label in [('logFC_baseline',-.2,'#3274a1','GSE314596 baseline'),('logFC_depth',0,'#dc8d2d','+ UMI sensitivity'),('logFC_external',.2,'#58a078','GSE246315 A-B')]:ax.scatter(le[col],y+offset,label=label,color=c,s=35)
ax.set_yticks(y,le.gene);ax.axvline(0,color='.6',lw=1);ax.set_xlabel('Paired-model log2FC (A minus B)');ax.legend(loc='lower right');ax.set_title('All 19 original leading-edge genes retained')
save(fig,'03_all19_effects','Source: GSE314596 n=16 patient pairs; GSE246315 n=11. edgeR4.8.2; point estimates without gene-level CI. Selection was prior leading edge, not new significance.')
fig,axs=plt.subplots(1,2,figsize=(12,5));finite=m[m.finite_original_test];col=np.where(finite.WT_higher_original_threshold,'#3274a1',np.where(finite.KO_higher_original_threshold,'#dc8d2d','#b5b5b5'))
axs[0].scatter(finite.WT_vs_KO_log2FC,-np.log10(finite.P_original),s=6,c=col,alpha=.6);axs[0].axvline(1,color='.6',ls=':');axs[0].axvline(-1,color='.6',ls=':');axs[0].axhline(-np.log10(.05),color='.6',ls=':');axs[0].set(xlabel='Protein log2FC: activated WT minus Myc cKO',ylabel='-log10 original raw P',title='Marchingo CD8: all 5,244 available tests')
myc=matched.human_gene.isin(sets[prog]);axs[1].scatter(matched.loc[~myc,'WT_vs_KO_log2FC'],matched.loc[~myc,'human_logFC'],s=12,color='#b5b5b5',label='Other matched genes');axs[1].scatter(matched.loc[myc,'WT_vs_KO_log2FC'],matched.loc[myc,'human_logFC'],s=30,color='#3274a1',label='Fixed MYC members');axs[1].axhline(0,color='.7',lw=1);axs[1].axvline(0,color='.7',lw=1);axs[1].set(xlabel='Mouse protein log2FC: WT minus cKO',ylabel='Human RNA log2FC: A minus B',title=f'Full matched background: 273 genes; rho={js("Marchingo_complete.json")["descriptive_spearman"]:.3f}');axs[1].legend(fontsize=8)
save(fig,'04_Marchingo_perturbation','Source: eLife53725 supp1-v2, mouse activated CD8 biological triplicates; original Welch/rawP<.05 + >2-fold. Human n=16; HCOP reciprocal unique mappings. Cross-modal association.')
allp=pd.DataFrame({'pathway':list(sets)})
for data,name in [(gbase,'baseline'),(gd,'depth'),(ge,'external')]:allp=allp.merge(data[['pathway','size','NES','q_BH']],on='pathway',how='left',suffixes=('',f'_{name}')) if name=='baseline' else allp.merge(data[['pathway','size','NES','q_BH']].rename(columns={k:k+'_'+name for k in ['size','NES','q_BH']}),on='pathway',how='left')
allp=allp.rename(columns={k:k+'_baseline' for k in ['size','NES','q_BH']});allp.to_csv(R/'tables/all41_baseline_depth_external.csv',index=False)
arr=allp[['NES_baseline','NES_depth','NES_external']].to_numpy();fig,ax=plt.subplots(figsize=(10,15));im=ax.imshow(arr,aspect='auto',cmap='RdBu_r',vmin=-2.3,vmax=2.3);ax.set_yticks(np.arange(41),allp.pathway,fontsize=8);ax.set_xticks([0,1,2],['Baseline n16','+ UMI n16','External n11']);ax.set_title('All fixed41 programs; * within-family BH q<0.05; blank = not evaluable')
for i in range(41):
 for j,n in enumerate(['baseline','depth','external']):
  if np.isfinite(arr[i,j]):ax.text(j,i,f'{arr[i,j]:.2f}'+('*' if allp.iloc[i]['q_BH_'+n]<.05 else ''),ha='center',va='center',fontsize=7)
fig.colorbar(im,ax=ax,shrink=.4,label='NES (A minus B)')
save(fig,'05_all41_complete','Sources: GSE314596/GSE246315 frozen patient-paired A/B; edgeR4.8.2 + fgsea1.36.2; minSize5, 10,000 permutations; BH32/32/36. Gene coverage differs across cohorts.')
dep=pd.read_csv(B/'tables/patient_depth_diagnostics.csv');fig,axs=plt.subplots(1,2,figsize=(11,6));y=np.arange(len(dep));axs[0].barh(y,dep.log2_A_B_median_cell_UMI,color='#3274a1');axs[0].axvline(0,color='.5');axs[0].set_yticks(y,dep.patient_unit,fontsize=8);axs[0].set_xlabel('log2(A/B median single-cell full-gene UMI)');axs[0].set_title('15 of 16 patients: A higher RNA counts');axs[1].barh(y-.18,dep.A_cells,height=.35,label='A',color='#3274a1');axs[1].barh(y+.18,dep.B_cells,height=.35,label='B',color='#dc8d2d');axs[1].set_yticks(y,[]);axs[1].set_xlabel('Frozen cells per patient/group');axs[1].legend();axs[1].set_title('Unequal cell counts retained, no downsampling')
save(fig,'06_patient_depth','Source: existing GSE314596 library_QC/patient_depth_diagnostics; n=16 pairs. Descriptive; TMM corrects aggregate library scale, not all cell-level RNA-content differences.')

# Preserve actual code and configuration at delivery; source scientific inputs never overwritten.
for f in (ROOT/'scripts/governance').glob('myc_validation01*'):
 if f.is_file():shutil.copy2(f,R/'code'/f.name)
for n in ['original_edgeR.R','original_fgsea.R']:shutil.copy2(B/'code'/n,R/'code'/n)
adapt=[('Core paired model','Original fit_base/qlfit function definitions loaded verbatim; A-B contrast; no scientific core rewrite'),('Depth','Existing DGE/TMM offsets and 539/530 universe retained; single centered log2 medianUMI added; rank18/df14; top.proportion follows original df formula'),('External','New A/B aggregation from existing local integer counts; original labels/background; 11 paired patients; full expressed nondefinition background'),('External mapping','Ensembl IDs used for all gene tests/BH; only globally unique exact symbols enter fgsea. One tested ambiguous symbol excluded from rank, retained in DE'),('MYC decomposition','UniProt reviewed human annotations + uniform GO/function rules; PHB synonym verified; 14 structural/84 translation-RNA/102 other; multifuntion notes retained'),('Nonstructural set','Remove 14 structural members from MYC200; retain whole human rank; no removal from DGE/background; four sensitivity tests separately BH'),('Mouse protein','Use published WT/cKO activatedCD8 FC/P; original absFC>2/rawP<.05; full7601 ledger; no new mass-spec processing'),('Orthology','HCOP >=2 sources and reciprocal-unique exact symbols; ambiguous/missing rows excluded from inference with ledger; no uppercasing'),('Environment','Task-private official Bioconductor3.22 Windows4.5 binaries loaded on R4.6.1; core package versions match baseline; Matrix1.7.5 vs server1.7.4; actual synthetic pipeline passed'),('Public source failure','Tan fulltext API failed HTTP500 twice after60s, stopped. Existing retrieved PubMed/EuropePMC abstract used; no fulltext claim'),('Technical repairs','UTF8 Windows locale repaired; Marchingo sheets joined by protein group (7601 vs6789), not row position; Python True/False parsed explicitly for R subset; invalid empty-set outputs preserved')]
pd.DataFrame(adapt,columns=['item','actual_adaptation']).to_csv(R/'tables/method_and_code_adaptations.csv',index=False)
mg=read('Marchingo_response_in_human_AB_programs.csv').iloc[0];mr=js('Marchingo_complete.json');er=js('external_complete.json')
report=f'''# HUMAN-CD8-MYC-VALIDATION-01 结果

三步已完成至授权边界；GSE253903因配对不足停止于覆盖核查。**原MYC正向信号可与生物合成/翻译相关程序相容，但深度调整后明显衰减，外部A/B未复现；尚不能称为稳定的独立MYC机制或干性证据。**

## 已验证：MYC成员拆解

200个冻结成员全部保留：结构性核糖体14、翻译/RNA处理84、其余102；原40个可评成员分别11/18/11，原19 leading edge分别8/8/3。RACK1为核糖体相关多功能支架，归翻译/RNA类并注明边界；RAN归其余但注明RNA运输关联；NPM1等不归结构性核糖体。PHB→PHB1仅为有来源的注释同义词，冻结集合未改。分类按注释，未按本次显著性选择。

19个旧leading-edge基因的原效应全部正向，但仅7个原基因BH<0.05，患者同向数9–15/16；全200行、40个可评统计、逐患者差值、歧义注释完整保存。去掉结构性核糖体后原集合仍有29个可评成员，NES1.715918、原P0.007777、四项敏感性BH0.015554，故原信号不完全由结构性核糖体贡献；剩余集合仍含翻译/RNA加工成员，不能称为脱离生物合成的MYC特异效应。

## 已验证：深度敏感性

原TMM已校正聚合文库尺度；15/16患者A单细胞中位UMI较高，A/B细胞数也不均衡。预先只加患者内中心化log2单细胞中位UMI，未同时堆入nGene或核糖体比例，未抽稀或重定义标签。设计rank18、df14，VIF2.863；同一539归一化/拟合基因、530检验基因及TMM偏移量不变。

| 对照 | MYC可评 | NES | 原P | 固定41可评集合BH |
|---|---:|---:|---:|---:|
| GSE314596原模型（16对） |40|1.955377|0.001129|0.009034|
| GSE314596加UMI（16对） |40|1.058183|0.357065|0.724160|
| GSE246315外部A−B（11对） |103|0.768029|0.927016|0.927016|

去结构性核糖体的深度分支NES0.901597、P0.611374、四项敏感性BH0.611374。新增深度模型0/530基因达到BH<0.05，全部统计保留。调整改变的是给定RNA量的条件效应；UMI既可能代表技术检出，也可能包含真实RNA含量/细胞大小差异，因此衰减不等于证明全部为技术伪影。原主模型仍并列保留。

## 已验证：Marchingo扰动对照

[Marchingo eLife2020](https://elifesciences.org/articles/53725)补充文件1 v2，鼠CD8经24小时TCR激活，WT与Myc cKO各3个生物重复。沿用原文Fig1补图2的绝对变化>2倍且原始P<0.05；P来自log2蛋白拷贝数的双侧不等方差t检验，FC为条件算术均值之比。没有用FDR替换原阈值，也没有套入Fig3的另一层TCR激活筛选。

总拷贝表7,601蛋白组，FC表6,789，按蛋白组键对齐；实际CD8比较有5,244个有限原统计，其中WT较高3,234、KO较高64。原表的缺失和零不插补。4,688个六重复均正值条目的Welch P独立复算最大误差{mr['Welch_P_positive_six_max_error']:.2g}；FC误差{mr['FC_recalculation_max_error']:.2g}。

[HCOP官方说明](https://www.genenames.org/help/hcop/)及实际下载表用于鼠人映射：要求至少两个来源支持且双向唯一，保留多基因蛋白组、多行、缺失和一对多台账。与完整530个人RNA检验基因匹配273个，非仅19个leading edge；MYC40中22可用于跨层比较，原19中11可比，10/11达到原文WT较高阈值。其余8个不能算阴性。

273基因全背景中，WT较高响应集合162基因，在人A−B排序的NES={mg.NES:.6f}、P={mg.pval:.6g}、BH={mg.q_BH:.6g}；KO较高仅4基因，低于沿用的minSize5，保留NA不降门槛。预设两方向中仅1可评，BH family=1，明确列出。跨物种蛋白效应与人RNA效应的描述性Spearman={mr['descriptive_spearman']:.4f}，不是独立患者相关检验。

这提供了与Myc扰动响应相容的外部生物学联系，但响应覆盖162/273，具有广泛的生物合成性质；鼠激活蛋白与人观察性RNA不同，不能证明人A/B由MYC驱动。文章XML、eLife API和PRIDE项目资料未链接作者分析代码，方法记载Excel/Perseus；本轮是公开处理表的原方法复核与跨层适配，不声称运行作者原代码。未下载原始质谱。

## 已验证：外部A对B

GSE246315使用既有作者IL7R+ Naïve CD8 T cell背景、冻结A/B标签、每患者各≥5细胞，11对A792/B839。完整33,538特征汇总22文库，原filterByExpr保留1,575，排除其中10个定义基因后1,565全基因BH；fgsea使用1,564个唯一symbol完整logFC，1个非唯一映射仍保留DE台账。模型rank12、df10；36/41程序可评，5个NA不补零。

MYC覆盖103/200但NES0.768、q0.927，没有复现A较高富集。效应记忆CD8+.EM（NES−1.9105、q0.01367）与CD8+.cytotoxic（−1.9442、q0.007601）较低得到支持；全集另有氧化磷酸化、蛋白酶体较低及JAK/STAT较高，共5项BH显著。Tpex不显著（NES1.29685、q0.32412），不能证明纯Tpex身份。基因BH显著4项：S100A10、S100A4较低，PASK、TXK较高。全部41与所有基因均交付，未仅展示阳性。

GSE253903 C1只有4对A44/B72，paired设计残差df=3，不满足原fit_base至少5自由度要求，因此仅交付覆盖，不拟合、不放宽条件。该停止由覆盖决定，未看外部效应择队列；不使用旧A+B对参照结果替代A对B。

## 文献解释与证据等级

[Tan PNAS2017](https://pubmed.ncbi.nlm.nih.gov/28696283/)把TCR刺激、核糖体生物发生/翻译、IL2与Myc联系起来；本轮已取得官方摘要，全文API连续两次HTTP500后按规则停止，未声称读过全文。[Verbist Nature2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4851250/)研究首次分裂时Myc与代谢不对称及分化，说明MYC不能被简单等同为干性标签；本轮全文已取得。二者为解释背景，未用于按结果更改集合或门槛。

**待验证**：本队列MYC调控因果、真实翻译通量、细胞大小影响、干性/自我更新、跨病种普适性。**计划**：本轮未启动或自动安排任何追加机制、临床、TCR、ATAC分析。GSE253903不足配对不是执行失败；Tan全文不可得不阻塞其余已完成步骤。

## 代码、环境与核验

全部科学模型本地执行；服务器仅一次只读检查既有进程/资源，没有新服务器作业或私有数据上传。原模型/原冻结输入未改，新DE拟合仅深度1次、外部1次，原模型未重跑。

核心fit_base/qlfit从既有代码原文加载；固定41集合、fgsea seed25390341/nperm10000/minSize5/maxSize500/scoreType std保留。实际R4.6.1、edgeR4.8.2、limma3.66.0、statmod1.5.2、fgsea1.36.2、BiocParallel1.44.0。任务私有库复用官方二进制，未升级共享环境；Matrix1.7.5与服务器旧1.7.4差异记录，合成链路实际验证通过。每任务1worker×1内部线程，独立深度模型与小型聚合短暂并行，总预算不超过2CPU/8GiB；无大型原对象重复读取。

本轮{len(checks)}项独立算术/来源检查PASS，包含全外部表达过滤、BH、设计秩、GSEA ES及覆盖、全部既有来源哈希；ES最大误差{max(es_errors):.2g}。这是同一执行者的独立实现，不是外部专家审计。修复及失败日志保留：Windows路径locale、不同sheet按键对齐、R布尔解析；详见METHOD_AND_SOURCE_NOTES。图件为PNG/SVG/PDF，INDEX.html离线可读。
'''
(R/'reports/RESULTS.md').write_text(report,encoding='utf-8')
(R/'reports/METHOD_AND_SOURCE_NOTES.md').write_text('# 来源与适配\n\n'+pd.DataFrame(adapt,columns=['item','actual_adaptation']).to_string(index=False)+'\n\n下载地址、时间、SHA在logs/*.download.jsonl；官方包ZIP CRC通过并记录SHA，实际依赖加载与合成拟合由local_preflight.json确认。原文补充表采用eLife API给出的v2链接。HCOP旧FTP目录404未重试，依据HGNC官方迁移说明改用公开bucket清单查得准确文件。Tan全文两次500后停止。Marchingo首次按行假定被断言挡下，后按唯一蛋白组键对齐7601/6789；第一次布尔解析空集合无有效GSEA检验，错误产物原样保留于logs/failed_perturbation_boolean，显式布尔读取和273/162/4断言后续行。\n\n文件位置：sources保留公开原文/API/补充表/注释；inputs固定集合、设计、外部新聚合；tables全量统计；code实际脚本与原函数；receipts预检、完成、核验；logs失败/修复/下载；administrative_before保存授权任务开始时项目状态。\n',encoding='utf-8')
(R/'reports/STAGE_03_EXTERNAL_AND_PERTURBATION_COMPLETE.md').write_text('# 外部与扰动验证完成\n\nGSE246315 A/B配对11人，MYC NES0.768029、q0.927016，未重复富集。GSE253903仅4对，按原自由度要求停止于覆盖。\n\nMarchingo保留7601蛋白组、5244原统计，273鼠人匹配全背景；WT较高162基因响应集合NES%.6f，P%.6g，BH%.6g；反向4基因不足minSize，NA。支持响应关联，不能证明人MYC因果。\n'%(mg.NES,mg.pval,mg.q_BH),encoding='utf-8')
# HTML intentionally self-contained except local figures/tables; no remote requests.
def inline_md(s):
 s=html.escape(s)
 s=re.sub(r'\[([^\]]+)\]\((https://[^)]+)\)',r'<a href="\2">\1</a>',s)
 return re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',s)
body=''
for block in report.split('\n\n'):
 if not block:continue
 if block.startswith('# '):body+='<h2>'+inline_md(block[2:])+'</h2>'
 elif block.startswith('## '):body+='<h3>'+inline_md(block[3:])+'</h3>'
 elif block.startswith('|'):
  rows=[line.strip('|').split('|') for line in block.splitlines() if not re.fullmatch(r'[| :\-]+',line)]
  body+='<div class="scroll"><table>'+''.join('<tr>'+''.join('<'+('th' if i==0 else 'td')+'>'+inline_md(cell.strip())+'</'+('th' if i==0 else 'td')+'>' for cell in row)+'</tr>' for i,row in enumerate(rows))+'</table></div>'
 else:body+='<p>'+inline_md(block)+'</p>'
images=''.join(f'<section><h2>{html.escape(n)}</h2><img src="figures/{n}.png" alt="{html.escape(c)}"><p>{html.escape(c)}</p><a href="figures/{n}.pdf">PDF</a> · <a href="figures/{n}.svg">SVG</a></section>' for n,c in figs)
table=allp.round(5).to_html(index=False,na_rep='NA',classes='data')
links=''.join(f'<li><a href="tables/{html.escape(f.name)}">{html.escape(f.name)}</a></li>' for f in sorted((R/'tables').glob('*.csv')))
doc='<!doctype html><html lang="zh"><meta charset="utf-8"><title>MYC validation 01</title><style>body{font-family:Arial,"Microsoft YaHei",sans-serif;max-width:1180px;margin:32px auto;padding:0 24px;color:#203040;line-height:1.65}h1{font-size:30px}h2{margin-top:32px}p{white-space:pre-wrap}img{max-width:100%;height:auto}table{border-collapse:collapse;font-size:12px}td,th{padding:7px;border:1px solid #ccd5dd}th{background:#edf3f7;position:sticky;top:0}.scroll{overflow:auto}a{color:#165e8d}section{margin:40px 0}</style><h1>HUMAN-CD8-MYC-VALIDATION-01</h1><p>全部授权步骤已交付；MYC信号对深度敏感，外部A/B未复现；扰动响应有相容性，尚非人MYC因果。</p><p><a href="reports/RESULTS.md">完整中文报告</a> · <a href="reports/METHOD_AND_SOURCE_NOTES.md">方法/来源/失败修复</a> · <a href="receipts/independent_QC.json">核验回执</a></p>'+images+'<h2>全部41程序</h2><div class="scroll">'+table+'</div><h2>完整说明</h2>'+body+'<h2>全部表格</h2><ul>'+links+'</ul></html>'
(R/'INDEX.html').write_text(doc,encoding='utf-8')
(R/'README.md').write_text('# MYC三步验证交付\n\n[离线总览](INDEX.html) · [完整结果](reports/RESULTS.md) · [适配和来源](reports/METHOD_AND_SOURCE_NOTES.md)\n\n200成员拆解完成；GSE314596单一深度敏感性完成；Marchingo原表/原阈值对照完成；GSE246315 A/B外部配对完成。GSE253903因4对不足原自由度要求不拟合。原输入和原主模型未改。\n\n状态：NUMERIC COMPLETE / ARITHMETIC QC PASS / VISUAL QA PENDING。\n',encoding='utf-8')
(R/'receipts/PROGRESS.json').write_text(json.dumps(dict(status='NUMERIC_COMPLETE_QC_PASS_VISUAL_QA_PENDING',step1='COMPLETE',step2='COMPLETE_ONE_FIT',step3a='COMPLETE_WITH_EXPLICIT_MAPPING_AND_COVERAGE',step3b='GSE246315_COMPLETE_GSE253903_COVERAGE_INSUFFICIENT',baseline_models_rerun=0,checks=len(checks)),indent=2),encoding='utf-8')
print(json.dumps(dict(status='DELIVERY_RENDERED',checks=len(checks),figures=len(figs),ES_error=max(es_errors)),indent=2))
