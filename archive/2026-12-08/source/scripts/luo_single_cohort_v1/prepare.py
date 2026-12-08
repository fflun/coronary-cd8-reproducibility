from pathlib import Path
import json,hashlib,shutil,re
import pandas as pd
R=Path(__file__).resolve().parents[2]; TASK='LUO_SINGLE_COHORT_v1'; O=R/'results'/TASK/'run01'; T=R/'results/tables'/TASK; D=R/'reports/单队列论文方法对照_20261109_v1'
for p in [O,T,D]:p.mkdir(parents=True,exist_ok=True)
assert not (O/'config.json').exists(),'configuration already frozen'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
old=R/'results/LUO_TNK_PARENT_v1/run01/collected_final'; ref=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01'
m=pd.read_csv(old/'context_metadata.csv');m=m[m.dataset=='GSE198750'].copy()
c=pd.read_csv(ref/'approved_membership.csv');c=c[c.dataset=='GSE198750'].copy()
assert len(m)==6981 and len(c)==2281 and set(c.barcode)<=set(m.barcode)
source=R/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE198750_metadata.txt'
samples=[]
for b in source.read_text(encoding='utf-8').split('^SAMPLE = ')[1:]:
 lines=b.splitlines(); a={'sample_batch':'GSE198750_'+lines[0].strip()}
 for k,pat in [('title',r'!Sample_title = (.+)'),('patient',r'!Sample_characteristics_ch1 = patient: (.+)'),('tissue',r'!Sample_characteristics_ch1 = tissue: (.+)'),('condition',r'!Sample_characteristics_ch1 = condition: (.+)')]:a[k]=re.search(pat,b).group(1)
 samples.append(a)
s=pd.DataFrame(samples);s=s[s.sample_batch.isin(m.sample_batch)];assert len(s)==5 and s.patient.nunique()==3 and (s.tissue=='coronary arteries').all()
s.to_csv(O/'sample_identity.csv',index=False)
m['approved_cd8']=m.barcode.isin(c.barcode);m=m.merge(s,on='sample_batch',validate='many_to_one');m.to_csv(O/'membership.csv',index=False)
c.to_csv(O/'fixed_cd8.csv',index=False)
groups=[
 ('human_coronary_3.12_core','GZMK GZMB','PDF49/51, printed33/35','primary tissue comparator; effector programs, no universal negative gate for TCF7'),
 ('human_carotid_3.11_memory','TCF7 CCR7 SELL CD44','PDF48-50, printed32-34','separate human carotid comparison; not primary coronary definition'),
 ('human_carotid_3.11_effector','NKG7 GZMK CCL5','PDF48-50','separate carotid comparison'),
 ('human_PVAT_3.18_core','TCF7 CD44 SELL GZMK PRF1','PDF58-59, printed42-43','separate PVAT state comparison; do not merge with coronary method'),
 ('human_PVAT_3.18_DE_support','LEF1 TPT1 AIF1','PDF58-59','reported differential evidence, not unique identity markers'),
 ('naive_contrast_mouse_reference','TCF7 SELL CCR7 IL7R CD44','PDF31/40, printed15/24','mouse naive description includes Cd44 negative; human protein/RNA thresholds unavailable; no automatic human gate'),
 ('mouse_Tcf7hi_contrast_only','TCF7 IL7R CD44 NKG7 SELL CCR7','PDF31/40','mouse memory plus effector context, not a verified human classifier'),
 ('identity_review','CD3D CD3E TRAC CD8A CD8B CD4','project existing panel + paper CD3E/CD8A evidence','T/CD8 and competing CD4 review; no new entry gate'),
 ('supplement_lineage','TRDC TRGC1 TRGC2 TRAV1-2 SLC4A10 KLRB1 ZBTB16 KLRD1 KLRF1 NCR1 NCAM1 GNLY FCGR3A','project existing panel','MAIT/gamma-delta/NK boundary, not all paper-derived'),
 ('supplement_contamination','LST1 TYROBP FCER1G LYZ CD68 CSF1R MS4A1 CD79A CD79B IGKC JCHAIN MZB1 ACTA2 TAGLN MYH11 PECAM1 VWF CLDN5 DCN LUM COL1A1','project existing panel','review only; ambient RNA or doublet identity not proven by one gene'),
 ('supplement_activation','PDCD1 TOX SLAMF6 CXCR5 CTLA4 LAG3 HAVCR2 TIGIT FOXP3 IL2RA IKZF2 MKI67 TOP2A STMN1 IFIT1 ISG15 MX1','project existing panel','activation/Treg/cycling/IFN review, not stem-like or Tpex certification')]
rows=[dict(group=g,gene=x,source=src,interpretation=note) for g,genes,src,note in groups for x in genes.split()]
seen={z['gene'] for z in rows}; prior=json.loads((old/'config.json').read_text())
rows += [dict(group='supplement_other_existing',gene=x,source='project existing 84-gene panel',interpretation='supplemental only; provenance in marker audit') for x in prior['panel'] if x not in seen]
pd.DataFrame(rows).to_csv(O/'marker_contract.csv',index=False,encoding='utf-8-sig');shutil.copy2(O/'marker_contract.csv',T/'marker_contract.csv')
cfg=dict(task=TASK,base=prior['base'],seed=prior['seed'],dataset='GSE198750',TNK_cells=6981,CD8_cells=2281,genes=13777,sample_batches=5,patients=3,panel=list(dict.fromkeys(z['gene'] for z in rows)),human=prior['human'],mouse=prior['mouse'],shared=prior['shared'],marker_evidence=prior['marker_evidence'],resources=dict(concurrent_fits=2,per_fit_CPU=4,per_fit_GiB=24,total_CPU=8,total_GiB=48,UMAP_threads=1,extract_CPU=4,extract_GiB=24),parent_sha=json.loads((ref/'exports/done.json').read_text())['before']['parent'],scope='Existing cohort subset; fixed approved membership; TNK and CD8 human-adaptation and mouse-code-transfer; no new entry or disease test',author_DE=dict(test_use='wilcox',logfc_threshold=.25,min_pct=.1,only_pos=True),versions=dict(Seurat='5.6.0',harmony='2.0.5',umap_learn='0.5.12'),replication='method transfer, NOT author original-data replication; historical defaults and human final code unavailable')
(O/'config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(R/'scripts/luo_tnk_parent_v1/pipeline.R',O/'verified_methods.R')
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(R/n,O/('before_'+n))
inputs=[source,old/'context_metadata.csv',ref/'approved_membership.csv',ref/'exports/done.json',old/'config.json',R/'scripts/luo_tnk_parent_v1/pipeline.R',R/'references/403007220014_罗仁飞_学位论文.pdf',R/'reports/罗论文代码归档与流程核查_20261025_v1/code_reading/自代码文件/step2_recluster.R']
(O/'input_manifest.json').write_text(json.dumps([dict(path=str(p.relative_to(R)),sha256=sha(p)) for p in inputs],ensure_ascii=False,indent=2),encoding='utf-8')
(O/'authorization.json').write_text(json.dumps(dict(date='2026-11-09',user='将论文对应部分的核心 marker、naïve 对照和补充排查基因分开固定，再做单队列方法对照，同时检验表达差异和样本支持，严格按照论文方法代码，进行修改重跑',interpretation=cfg['scope'],no_formal_changes=True,prior_adaptations_reused=True),ensure_ascii=False,indent=2),encoding='utf-8')
text='''# 单队列论文方法对照：固定设计

2026-11-09，LUO_SINGLE_COHORT_v1/run01。当前用户授权实施。已有GSE198750子集，不启动新队列采集。

## 输入和重复单位
人冠脉、GEO记录Non-diseased，来自心脏移植患者；与罗人冠脉3.12组织最接近，但非相同队列或疾病构成。已有6981个T+NK，2281个获批CD8，5个GSM捕获样本、3位patient。CA1/CA2来自同一患者，不按5个独立供体解释。继承13777共同基因和现有QC；不是该队列原始全基因/FASTQ全流程复现。

## marker分开固定
marker_contract.csv逐项列出人冠脉核心、人颈动脉比较、PVAT比较、naïve参照和补充排查。人源marker定义在论文里存在；现有压缩包缺少人源对应的完整入口/最终注释脚本，不能判断作者是否漏发。naïve的明确Cd44阴性对照来自小鼠；不虚构人源蛋白或RNA阳性阈值。所有面板用于证据展示，不强制替换HVG，不按UMAP外观选marker。

## 两层、两方法、固定细胞
从已核实T/NK父counts选出本队列；T/NK 6981与CD8 2281分别重算。
- H：沿用已批准H30适配，HVG2000、PCA/Harmony30、lambda1/max_iter20、Louvain0.6、图k20、UMAP30/0.3/500/cosine。
- M：作者step2_recluster.R:27–37可核实参数：HVG3000、全基因Scale、PCA/Harmony50、图25维/k20、Louvain1.2、UMAP15/0.2/200。sample_batch对应orig.ident，当前Harmony2.0.5默认自动lambda/max_iter10；版本/seed20260827为已批准适配。M用于人源是物种迁移，用于CD8另有层级迁移，均不称人源原代码。
- 对照既有全队列H/M的同一批细胞坐标；只裁切显示，不谎称已独立拟合。旧独立T结果4726细胞、旧CD8 1504细胞，入口不同，不能冒充本次固定2281/6981的完成结果。
- 不套作者小鼠簇号、坐标窗口或手工删簇名单，不自动改变本次CD8入口。

## 证据和统计
作者细胞层FindAllMarkers(wilcox, only.pos=TRUE, logfc.threshold=.25,min.pct=.1)按可核实调用运行；历史版本差异保留。另保留现有描述性样本内log2(CPM+1)差值标准（每侧>=10细胞、>=3样本、中位差>=.5、>=75%正向、检出>=10%），不冒称论文统计。同样聚合到3位patient展示方向，按patient重复独立性解释，不开展疾病检验。固定旧标签的高维k20边界、PCA/Harmony差异、样本主导及深度相关并列检查，不以新簇自评纯度或UMAP空隙作成功判据。

## 环境、资源与停止点
复用Seurat5.6.0/Harmony2.0.5/umap-learn0.5.12私有环境。真实环境合成全链路及本次subset/marker/Wilcoxon适配预检通过后读取父对象；2分支并发，各4CPU/24GiB，总8CPU/48GiB，UMAP单线程。先核服务器负载/内存；传输遵守唯一执行者、失败60秒后唯一重试，第二次失败停止。层内两分支并发、两层顺序，避免重复读取大父对象和内存超配。

交付独立图、marker与样本/patient证据、参数、旧新条码交叉表。若新入口或生物状态有疑点，仅报告待定，不更改正式名单/注释。原论文未给出的参数不冒称完全一致。
'''
(D/'设计与参数.md').write_text(text,encoding='utf-8')
print(json.dumps(dict(TNK=len(m),CD8=len(c),samples=len(s),patients=s.patient.nunique(),marker_genes=len(cfg['panel']),config_sha=sha(O/'config.json')),ensure_ascii=False))
