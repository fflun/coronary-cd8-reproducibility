from pathlib import Path
import json,hashlib,shutil,sys,datetime
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.stdout.reconfigure(encoding='utf-8')
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R2'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def table(x,n):x.to_csv(D/'tables'/n,index=False,encoding='utf-8-sig')
checks=[]
def ck(n,v):
 checks.append(dict(check=n,pass_=bool(v)))
 assert v,n
ctx=pd.read_csv(D/'remote/context/cell_metadata.csv.gz');md=pd.read_csv(D/'remote/cd8/cell_metadata.csv.gz')
raw=pd.read_csv(D/'remote/cd8/marker_counts.csv.gz').set_index('cell_key').loc[md.cell_key]
norm=pd.read_csv(D/'remote/cd8/marker_logdata.csv.gz').set_index('cell_key').loc[md.cell_key]
ck('context_exact_unique',len(ctx)==21991 and ctx.original_column_1based.is_unique)
ck('CD8_candidate_exact_unique',len(md)==9380 and md.original_column_1based.is_unique)
ck('only_source_broad_CD8',md.cell_type_level2.eq('CD8 T cell').all())
ck('10_patients',md.patient.nunique()==10)
err=np.max(np.abs(np.log1p(raw.to_numpy()/md.nCount_RNA.to_numpy()[:,None]*10000)-norm.to_numpy()))
ck('full_gene_normalization_independent_recalculation',err<1e-12)
cr=pd.read_csv(D/'remote/context/marker_counts.csv.gz').set_index('cell_key').loc[md.cell_key]
ck('all_exported_panel_counts_equal_context',np.array_equal(raw.to_numpy(),cr.to_numpy()))
ck('full_UMI_equal_context',np.array_equal(md.nCount_RNA,ctx.set_index('cell_key').loc[md.cell_key,'nCount_RNA']))
for phase in ['preflight','extract','context','cd8','diagnostic']:
 ck(phase+'_exit0',json.loads((D/'remote'/phase/'exit.json').read_text())['exit']==0)
for phase,n in [('context',21991),('cd8',9380)]:
 comp=json.loads((D/'remote'/phase/'COMPLETE.json').read_text())
 ck(phase+'_all_genes_cells',comp['cells']==n and comp['genes']==23858)
 ck(phase+'_no_AB_DE_GSEA',comp['AB_starts']==comp['edgeR_starts']==comp['GSEA_starts']==0)

# Manual evidence review is fixed before any research A/B scoring. No cell gate below.
reviews={
0:('T_CD8_ENRICHED_MIXED_MEMORY_EFFECTOR','CD3D92.9/CD3E87.2/CD8A58.4/CD8B51.5%; IL7R60.7/GZMK62.9%, LEF1 5.7/CCR7 6.6%; not a coherent naive/Tcm reference; myeloid flags heterogeneous'),
1:('T_ENRICHED_A_DOMINANT_GZMK','A99.3%; CD3D86.6/TRAC91.7%, CD8A29.7/CD8B23.6%; GZMK77.4%, LEF1 3.0/CCR7 6.9%; broad CD8 label remains provisional'),
2:('T_CD8_ENRICHED_F_DOMINANT_GZMK','F90.0%; CD8A61.1/CD8B44.2%, IL7R68.5/GZMK74.7%; LEF1 3.5/CCR7 5.6%; myeloid/NK transcript flags need context'),
3:('T_ENRICHED_B_DOMINANT','B99.0%; CD3D73.2/CD3E61.4/CD8A20.9/CD8B35.8%; GZMK60.2%; low naive/Tcm coherence and shallow features'),
4:('T_CD8_ENRICHED_E_DOMINANT_CYTOTOXIC','E97.4%; CD3D73.7/CD3E72.4/CD8A50.0/CD8B35.1%; GNLY64.5/GZMB59.5/FGFBP2 43.7%; myeloid flags present'),
5:('D_ONLY_T_CD8_WITH_MEMORY_SIGNAL','D100%; CD3D91.9/CD3E98.7/CD8A74.9/CD8B71.3%; LEF1 24.1/CCR7 18.8/SELL24.7/MAL16.2 with GZMK71.1%; heterogeneous memory/effector, at most one patient, not a six-patient reference'),
6:('T_CD8_ENRICHED_C_DOMINANT_CYTOTOXIC','C99.3%; CD3D74.8/CD3E70.2/CD8A51.5/CD8B33.9%; GZMB58.9/FGFBP2 52.6%; no coherent naive/Tcm reference'),
7:('HOLD_LOW_LINEAGE_MT_ENRICHED_MEMORY_SIGNAL','CD3D24.6/CD3E32.2/TRAC33.1/CD8A18.3/CD8B9.2%; IL7R79.9/TCF7 38.8/CCR7 27.7%; median mt20.19%; context cluster9 also heterogeneous. Neither validated CD8 reference nor proven non-T; no mt cutoff applied'),
8:('T_CD8_ENRICHED_A_DOMINANT_CYTOTOXIC','A99.8%; CD3D95.8/CD3E84.7/CD8A57.1/CD8B51.9%; GZMB66.8/FGFBP2 68.7%; KLRB1 alone does not establish MAIT'),
9:('D_ONLY_T_CD8_CYTOTOXIC_NK_LIKE','D100%; CD3D97.9/CD3E99.3/CD8A97.2/CD8B84.4%; GNLY97.9/GZMB89.4/FGFBP2 86.5%; NK-like expression does not by itself relabel as NK'),
10:('HOLD_T_B_MIXED_TRANSCRIPTS','CD3D83.6/CD3E74.5 with MS4A1 58.2/CD79A80.0/CD79B32.7%; context B/mixed cluster13; not an accepted pure CD8 or memory reference; doublet vs ambient vs mislabel unproven'),
11:('HOLD_T_MYELOID_MIXED_TRANSCRIPTS','CD3D82.7/CD3E80.8/CD8B59.6 with TYROBP69.2/FCER1G50.0/LYZ46.2/S100A9 42.3%; descriptive C1QA/C1QB/CST3; identity/purity unresolved, not a confirmed doublet'),
12:('HOLD_T_B_MIXED_MEMORY_TRANSCRIPTS','MS4A1 86.7/CD79A80.0/CD79B66.7 with CD3D80.0/CD3E86.7; 15 cells F11/L4; cannot accept memory signature as pure CD8 reference')}
dep=pd.read_csv(D/'remote/cd8/cluster_depth_lineage_flags.csv')
review=[]
for k,(label,evidence) in reviews.items():
 row=dep.loc[dep.cluster==k].iloc[0].to_dict();row.update(review_label=label,evidence=evidence,formal_entry='NA_NOT_ESTABLISHED',formal_memory_reference='NA_NOT_ESTABLISHED',MAIT_gamma_status='NOT_RESOLVED_AS_PURE_CONVENTIONAL_CD8',AB_computed=False)
 review.append(row)
review=pd.DataFrame(review);table(review,'CD8_cluster_manual_review.csv')
save(D/'receipts/ANNOTATION_DECISION.json',dict(time_UTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='ENTRY_AND_REFERENCE_HOLD',decision_basis='Multi-marker, descriptive cluster markers, lineage context, patient concentration, fixed resolution sensitivity, symbol diagnostic',research_AB_started=False,conventional_CD8_count=None,memory_reference_count=None,provisional_T_CD8_enriched=8771,unresolved_low_lineage=487,mixed_T_B_or_myeloid=122,thresholds_changed=False,not_a_new_QC_filter=True))
ck('review_partition_9380',review.n.sum()==9380)
ck('provisional_vs_held_counts',md.cluster.isin([0,1,2,3,4,5,6,8,9]).sum()==8771)
ck('mixed_counts',md.cluster.isin([10,11,12]).sum()==122)

# Complete all-original-cell ledger, preserving source/overlap identity and uncertainty.
ledger=pd.read_csv(D/'tables/input_entry_exclusion_ledger.csv',keep_default_na=False)
ledger['context_cluster']=ledger.original_column_1based.map(ctx.set_index('original_column_1based').cluster).astype('Int64')
ledger['CD8_cluster']=ledger.original_column_1based.map(md.set_index('original_column_1based').cluster).astype('Int64')
labels={k:v[0] for k,v in reviews.items()}
ledger['R2_review_label']=ledger.CD8_cluster.map(labels).fillna('NOT_IN_BROAD_CD8_CANDIDATE')
ledger['final_conventional_CD8']='NA_NOT_ESTABLISHED';ledger['final_memory_reference']='NA_NOT_ESTABLISHED';ledger['R2_AB']='NA_NOT_APPLIED';ledger['R2_final_reason']='ENTRY_REFERENCE_HOLD_NO_FORCED_BIOLOGICAL_EXCLUSION'
table(ledger,'final_all_original_cells_ledger.csv')
ck('whole_ledger_preserved',len(ledger)==26352 and ledger.original_column_1based.is_unique)
ck('shared_Wirka_flag_preserved',ledger.known_Wirka_shared_expression.astype(str).str.lower().eq('true').sum()==548)
ck('ambiguous_keys_preserved',ledger.original_key_multiplicity.astype(int).gt(1).sum()==32)

# Advisory coexpression counts never drive cell exclusions or identities.
flags=md[['cell_key','patient','cluster']].copy();ar=raw.reset_index(drop=True)
flags['T_at_least2']=ar[['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2']].gt(0).sum(axis=1)>=2
flags['TRDC_with_TRGC']=ar.TRDC.gt(0)&ar[['TRGC1','TRGC2']].gt(0).any(axis=1)
flags['SLC4A10_with_KLRB1_or_ZBTB16']=ar.SLC4A10.gt(0)&ar[['KLRB1','ZBTB16']].gt(0).any(axis=1)
flags['TRAV1_2_with_SLC4A10_or_ZBTB16']=ar['TRAV1-2'].gt(0)&ar[['SLC4A10','ZBTB16']].gt(0).any(axis=1)
flags['T_with_MS4A1_and_CD79A']=flags.T_at_least2&ar.MS4A1.gt(0)&ar.CD79A.gt(0)
table(flags.groupby(['cluster','patient'],as_index=False).agg(n=('cell_key','size'),TRDC_with_TRGC=('TRDC_with_TRGC','sum'),MAIT_context_pair=('SLC4A10_with_KLRB1_or_ZBTB16','sum'),TCR_MAIT_context_pair=('TRAV1_2_with_SLC4A10_or_ZBTB16','sum'),T_B_codetection=('T_with_MS4A1_and_CD79A','sum')),'advisory_codetection_by_patient_cluster.csv')
sens=[]
for res in ['cluster_res0.2','cluster_res0.4','cluster_res0.6']:
 for k,ii in md.groupby(res).groups.items():
  a=md.loc[ii];z=ar.loc[ii];row=dict(resolution=res,cluster=k,n=len(ii),n_patients=a.patient.nunique(),max_patient=a.patient.value_counts().index[0],max_patient_fraction=a.patient.value_counts().iloc[0]/len(ii),main_clusters=json.dumps(a.cluster.value_counts().to_dict()))
  row.update({g+'_pct':100*z[g].gt(0).mean() for g in ['CD3D','CD3E','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','MAL','GZMB','FGFBP2','MS4A1','CD79A','LYZ']});sens.append(row)
table(pd.DataFrame(sens),'fixed_resolution_evidence.csv')
diag=pd.read_csv(D/'remote/diagnostic/selected_gene_by_patient.csv');diag['pct_detected']=100*diag.n_detected/diag.n
table(diag,'symbol_and_lineage_by_patient.csv')
pat=[]
for p in list('ABCDEFGHIJKL'):
 a=ledger[ledger.patient==p];m=md[md.patient==p]
 pat.append(dict(patient=p,original_cells=len(a),published_exact_context=a.R2_context_enter.sum(),broad_CD8=len(m),provisional_T_CD8_enriched=m.cluster.isin([0,1,2,3,4,5,6,8,9]).sum(),low_lineage_memory_signal=m.cluster.eq(7).sum(),mixed_T_B_or_myeloid=m.cluster.isin([10,11,12]).sum(),conventional_CD8='NA',memory_reference='NA',A='NA',B='NA',C='NA',U='NA',paired_eligible='NA',reason='R2_ENTRY_REFERENCE_HOLD' if len(m) else 'SOURCE_ANNOTATION_ABSENT_NOT_BIOLOGICAL_EXCLUSION'))
patient=pd.DataFrame(pat);table(patient,'patient_readiness.csv')
ck('patient_candidate_sum',patient.broad_CD8.sum()==9380)
ck('patient_context_sum',patient.published_exact_context.sum()==21991)

sources=[dict(symbol='RACK1',alias='GNB2L1',NCBI_Gene=10399,HGNC='4399',url='https://www.ncbi.nlm.nih.gov/gene/10399/',verified='2026-10-19',use='Alias identity only; no feature remapping performed'),dict(symbol='ATP5F1E',alias='ATP5E',NCBI_Gene=514,HGNC='838',url='https://www.ncbi.nlm.nih.gov/gene/514/',verified='2026-10-19',use='Alias identity only; no feature remapping performed')]
save(D/'receipts/GENE_SYMBOL_SOURCES.json',sources)
pv=diag[diag.gene.isin(['GNB2L1','RACK1','ATP5E','ATP5F1E'])].pivot(index='patient',columns='gene',values='pct_detected').reindex(columns=['GNB2L1','RACK1','ATP5E','ATP5F1E'])
fig,ax=plt.subplots(figsize=(7.2,5.3));im=ax.imshow(pv,vmin=0,vmax=100,cmap='viridis',aspect='auto');ax.set_xticks(range(4),pv.columns);ax.set_yticks(range(len(pv)),pv.index);ax.set_ylabel('Patient (broad CD8 published label)')
for i in range(len(pv)):
 for j in range(4):ax.text(j,i,f'{pv.iloc[i,j]:.1f}',ha='center',va='center',color='black' if pv.iloc[i,j]>60 else 'white',fontsize=9)
fig.colorbar(im,ax=ax,label='Cells with count > 0 (%)');ax.set_title('GSE196943: split gene symbols by patient')
fig.text(.03,.03,'Original GEO counts; 9,380 cells / 10 patients; descriptive detection rate.\nR2 / Python '+sys.version.split()[0]+'; no symbol merge or new biological test.',fontsize=8)
fig.tight_layout(rect=[0,.10,1,1]);fig.savefig(D/'figures/symbol_split.png',dpi=180);fig.savefig(D/'figures/symbol_split.pdf');plt.close(fig)
for scope in ['context','cd8']:
 for name in ['UMAP_patient','UMAP_cluster','marker_dotplot']:
  for ext in ['png','pdf']:shutil.copy2(D/'remote'/scope/(name+'.'+ext),D/'figures'/(scope+'_'+name+'.'+ext))

integrity=[]
for parent in [B,B/'R1']:
 entries=json.loads((parent/'MANIFEST.json').read_text(encoding='utf-8-sig'))
 for x in entries:ck(str(parent.relative_to(R))+'/'+x['path'],sha(parent/x['path'])==x['sha256'])
 integrity.append(dict(phase=str(parent.relative_to(B)),checked=len(entries),all_unchanged=True))
save(D/'receipts/PRIOR_PHASE_INTEGRITY.json',integrity)
save(D/'receipts/FINAL_QA.json',dict(status='PASS',checks=len(checks),all_passed=True,normalization_max_abs_error=float(err),checks_detail=checks,independent_auditor=False,meaning='same executor independent arithmetic and source checks; not biological acceptance'))
table(pd.DataFrame(checks),'QA_checks.csv')
report='''# GSE196943 R2：有限补注释已完成，科学入口仍为 HOLD

本轮完成用户“启动”所授权的有限补注释尝试与入口准备。结果为 **ANNOTATION_EVIDENCE_COMPLETE / ENTRY_AND_REFERENCE_HOLD**，并非正式验证成功。真实 A/B 评分、edgeR、GSEA 均为0；正式常规CD8、参照和可配对患者数均为NA，不能把未建立写成0。

## 已验证

- 实际服务器独立合成预检通过，使用已有 R4.5.3 / Seurat5.5.1 / Matrix1.7.4 / Python3.12.3 / numpy1.26.4 / scipy1.11.4，无共享环境升级。随后读取原counts一次导出全部23858基因，首基因FO538757.2保留，源SHA与冻结值一致。
- 21991精确发表成员进入上下文；9380宽CD8/10患者进入子集。新旧输入逐细胞column/barcode和全基因UMI一致；所有导出marker的LogNormalize独立复算误差小于1e-12。该归一化分母是全部原始基因，未用marker子集或记忆群重标定。
- 固定PCA30/SNN k20/Louvain主res0.4得到上下文15群、CD8候选13群；同图res0.2/0.6仅作敏感性描述，不择优。未使用Harmony、单基因纯化、旧硬编码cluster身份、IFN身份面板、新分类器或新双细胞检测。
- 8771细胞所在群有不同程度T/CD8富集证据，仅为临时描述，**不是已验收常规非MAIT/γδ CD8**。另487细胞为低T/CD8标记且mt富集、伴记忆信号群；122细胞落在T/B或T/髓系混合转录群（55+52+15）。全部保留在证据账本，未以这些数值新增QC排除。

## 为什么尚不能冻结入口和参照

1. **原矩阵存在按患者分离的同基因符号行。** A–D的GNB2L1、ATP5E检测率分别94.7–99.2%（B为96.8%）、85.6–99.2%，对应RACK1、ATP5F1E均0；E/F/G/J/K/L则相反。NCBI确认[GNB2L1是RACK1别名](https://www.ncbi.nlm.nih.gov/gene/10399/)，[ATP5E是ATP5F1E别名](https://www.ncbi.nlm.nih.gov/gene/514/)。这些行还出现在描述性高位marker中。计数分裂是已验证事实；它对全部聚类分离的因果贡献尚未量化，不能宣称全是技术批次或已消除批次。没有擅自合并基因、换参考或重算图。
2. **跨患者可比的naive/Tcm样CD8参照未闭合。** 主群5有CD3D/E、CD8A/B及多记忆marker，但693个细胞全部来自D，且GZMK混合；不能用它凑齐≥6患者。主群7有TCF7/CCR7/IL7R信号，但CD3D/E/TRAC检测24.6/32.2/33.1%、CD8A/B18.3/9.2%，mt中位20.19%；上下文亦混杂。不能因低表达就断定非T，也不能直接验收为纯CD8记忆参照。群10/12伴成组B细胞标记，群11伴成组髓系标记。0.2/0.6敏感性仍保留这些主要限制，未出现可直接验收的替代参照。
3. **MAIT/γδ排除与纯度仍有不确定性。** 输出了TRDC联合TRGC、SLC4A10联合KLRB1/ZBTB16、TRAV1-2联合标记的逐患者计数。TRGC2或KLRB1单独表达、任意两个gamma panel基因共检出都不是身份结论；零表达也不是排除证据。TRAV1-2主要仅D检出，提示可测性差异须保留。当前没有用任意新阈值删细胞或把混合群称为已证实双细胞。

## 覆盖、独立性与冻结规则

[逐患者准备表](../tables/patient_readiness.csv)列出12名原始患者的全部状态；A/B/C/U及配对覆盖均为NA，因入口与参照未验收而未评分，不是数量门失败。最低候选5、参照10、配对6、df≥5保持。

[26352列完整账本](../tables/final_all_original_cells_ledger.csv)保留3334血液、H/I908列、87来源缺失和32歧义列的原理由；H/I缺注释不代表生物学排除。原548个Wirka共享表达标识完整保留。本轮入口无H/I，但不能据此自动宣布整个队列对所有既往atlas学习独立。未从上下文CD4/NK标签中凭少数marker追加“获救CD8”。

原A/B代码3个函数AST原样抽取，240合成细胞向量与标量实现一致。若将来入口获验收，必须在全部最终常规CD8入口上cell-weighted ddof1 z标准化及患者全入口type7分位数；不得在选定记忆群内重算。本轮仅完成合成准备，没有运行真实分层。

## 方法、技术记录和交付

[方法冻结](METHOD_FREEZE.md)、[逐群人工证据判读](../tables/CD8_cluster_manual_review.csv)、[固定分辨率证据](../tables/fixed_resolution_evidence.csv)、[符号及谱系逐患者计数](../tables/symbol_and_lineage_by_patient.csv)。原始图件由R4.5.3/Seurat5.5.1生成，点为单细胞，检测比例和均值为描述性统计，非患者推断；规范图件复制到figures，版本见sessionInfo。

导出44.1秒，context121.9秒，CD8 69.6秒。记录的子进程峰值约0.72/3.57/1.73GiB分别对应导出/context/CD8；后两者不是并发总RSS。顺序主计算，独立cluster摘要2worker×1线程，总预算2CPU/16GiB；诊断导出未单独采样RSS。连接均首次成功，无失败重试；日志保留Seurat/Matrix非致命接口提示，未擅自改环境。

原阶段193件和R1的282件SHA逐项保持。当前行政文件另存前后版本与hash；没有将行政更新称为科学输入漂移。没有正式差异或富集统计，自动QA通过只代表来源/算术/运行核验，不能替代科学验收或独立审计。

## 待验证与下一步计划（未启动）

待验证：全基因符号身份/版本可比性、普通CD8与MAIT/γδ/混合群界限、跨患者相近记忆参照、最终可配对覆盖。

建议下一步进行什么：**针对已证实的符号分裂，先审定有界的基因身份映射与合并规则（唯一稳定ID、歧义保留、原列追踪、每细胞UMI守恒），再决定是否仅重做注释图及参照核查；仍不启动IFN验证。** 这是改变特征空间的targeted revision，未将其当普通列名修复静默实施。若没有可比参照则保持HOLD，不调低原门槛或改用全CD8背景凑覆盖。
'''
# Correct range text is calculated from exported evidence, not manually inferred.
report=report.replace('94.7–99.2%（B为96.8%）','94.7–99.2%')
(D/'reports/RESULTS.md').write_text(report,encoding='utf-8')
(D/'README.md').write_text('# GSE196943 R2\n\n有限补注释完成；ENTRY_AND_REFERENCE_HOLD；真实AB/DE/GSEA=0。\n\n[结果](reports/RESULTS.md) · [逐患者](tables/patient_readiness.csv) · [逐群证据](tables/CD8_cluster_manual_review.csv) · [全细胞账本](tables/final_all_original_cells_ledger.csv)\n',encoding='utf-8')
for p in (R/'scripts').glob('gse196943_r2_*'):
 if p.is_file():shutil.copy2(p,D/'code'/p.name)
print(json.dumps(dict(status='DELIVERY_TABLES_AND_REPORT_READY',normalization_error=float(err),checks=len(checks),integrity=integrity,review_partition=review.groupby('formal_entry').n.sum().to_dict()),ensure_ascii=False))
