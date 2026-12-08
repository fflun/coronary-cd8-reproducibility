"""Incorporate supplied literature verification, without new biological calculations."""
from pathlib import Path
import pandas as pd,json,hashlib,datetime,shutil
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_IFN_FUNCTION_INVENTORY_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wr(n,v):(W/n).write_text(v,encoding='utf-8')
def put(n,v):wr(n,json.dumps(v,ensure_ascii=False,indent=2))
def update(n,reps):
 p=W/n;t=p.read_text(encoding='utf-8')
 for a,b in reps:
  assert a in t,(n,a)
  t=t.replace(a,b)
 p.write_text(t,encoding='utf-8')
initial=W/'tables/FUNCTION_LABEL_REVIEW.csv';shutil.copyfile(initial,W/'inputs/FUNCTION_LABEL_REVIEW_INITIAL.csv');d=pd.read_csv(initial)
annotations={
 'HLA-DRB1':('MHC-II structure','Expression is not an antigen-presentation capacity assay','https://medlineplus.gov/genetics/gene/hla-drb1/'),
 'CD74':('MHC-II assembly; also MIF receptor','Not a pure or exclusive MHC-II functional readout','https://www.ncbi.nlm.nih.gov/gene/972'),
 'HLA-A':('MHC-I structural branch','Separate from MHC-II and processing; specific URL not supplied','PARENT_LITERATURE_HANDOFF.md'),
 'B2M':('MHC-I structural branch','Not a specific activation marker; specific URL not supplied','PARENT_LITERATURE_HANDOFF.md'),
 'PSMB9':('Immunoproteasome beta1i catalytic subunit; MHC-I processing context','Genomic MHC-II location does not mean MHC-II processing function; specific URL not supplied','PARENT_LITERATURE_HANDOFF.md'),
 'PSME1':('PA28alpha proteasome regulator','Regulatory rather than catalytic subunit','https://www.ncbi.nlm.nih.gov/gene/5720'),
 'PSME2':('PA28beta proteasome regulator','Regulatory rather than catalytic subunit','https://www.ncbi.nlm.nih.gov/gene/5721'),
 'CD69':('Activation and tissue residency context','Do not infer low activation from CD69 alone','https://www.ncbi.nlm.nih.gov/gene/969;https://pmc.ncbi.nlm.nih.gov/articles/PMC5646692/'),
 'GZMA':('Effector granule context','Expression does not establish killing capacity; specific URL not supplied','PARENT_LITERATURE_HANDOFF.md'),
 'LY6E':('Interferon intersection / immunoregulation','Not a specific activation marker','https://www.ncbi.nlm.nih.gov/gene/4061'),
 'MT2A':('Metal homeostasis / stress','Not a specific activation marker','https://www.ncbi.nlm.nih.gov/gene/4502')}
for g,(lab,limit,src) in annotations.items():
 i=d.gene==g;assert i.sum()==1
 d.loc[i,'working_annotation']=lab;d.loc[i,'interpretation_limit']=limit;d.loc[i,'source']=src
 d.loc[i,'annotation_evidence']='PARENT_FINAL_VERIFIED_HANDOFF_NOT_LOCAL_FUNCTIONAL_VALIDATION'
d.to_csv(initial,index=False,encoding='utf-8-sig')
matrix=[
 dict(source='Fernandez2019',url='https://www.nature.com/articles/s41591-019-0590-4',repository='https://github.com/giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques',borrow='Human plaque CD8 context and marker visualizations; parent verified README/notebook/CD8 entry',limit='No author code copied or executed; do not transfer author cell labels/thresholds'),
 dict(source='Depuydt2020',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC7641189/',repository='CirculatoryHealth/MicroanatomyHumanPlaque_scRNAseq',borrow='Multi-marker plaque T-cell presentation; CD69 can accompany less cytotoxic CD8',limit='No re-clustering or frozen label changes; not a universal low-activation classifier'),
 dict(source='Kumar2017',url='https://pmc.ncbi.nlm.nih.gov/articles/PMC5646692/',repository='',borrow='CD69 in human tissue memory context',limit='CD69 is not a unique acute activation readout'),
 dict(source='Oshima1990',url='https://pubmed.ncbi.nlm.nih.gov/2341302/',repository='',borrow='Activated human CD8 can express MHC-II: one alternative interpretation',limit='Does not establish activation or functional presentation in this project'),
 dict(source='Burel2019',url='https://elifesciences.org/articles/46045',repository='',borrow='T-monocyte complexes: alternative explanation to consider against existing QC',limit='Does not diagnose contamination here; no new doublet gate or large audit')]
for a in matrix:a['verification']='PARENT_FINAL_HANDOFF; executor did not repeat browsing';a['execution']='NOT_EXECUTED'
pd.DataFrame(matrix).to_csv(W/'tables/LITERATURE_METHOD_MATRIX.csv',index=False,encoding='utf-8-sig')
literature='''# 功能文献与代码借鉴边界

本节按父任务最终核查交接整理，原文交接保存在inputs/PARENT_LITERATURE_HANDOFF.md。本执行端未重复网络检索、下载或执行作者仓库。功能注释属于文献背景，不是本项目已验证的功能结果；本地已验证结果仍限于现成系数、LE、程序及患者Δ。

|分支|本次采用的解释|来源及边界|
|---|---|---|
|HLA-DRB1/CD74|MHC-II结构/装配；CD74还兼MIF受体|[MedlinePlus HLA-DRB1](https://medlineplus.gov/genetics/gene/hla-drb1/)、[NCBI CD74](https://www.ncbi.nlm.nih.gov/gene/972)；不能从转录量推出呈递能力|
|HLA-A/B2M|MHC-I结构|父任务最终核查交接；单独资源URL未给出，不猜造；与MHC-II分开|
|PSMB9|免疫蛋白酶体β1i催化亚基，主要MHC-I加工语境|父任务最终核查交接；MHC-II基因组区域位置不等于MHC-II功能归属|
|PSME1/2|PA28α/β调节亚基|[NCBI PSME1](https://www.ncbi.nlm.nih.gov/gene/5720)、[PSME2](https://www.ncbi.nlm.nih.gov/gene/5721)；不是催化亚基|
|CD69|兼活化与组织驻留|[NCBI CD69](https://www.ncbi.nlm.nih.gov/gene/969)、[Kumar2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5646692/)；不能单基因判“低活化”|
|GZMA|效应颗粒语境|父任务最终核查交接及既有CD8+.cytotoxic成员记录；表达不等于实际杀伤能力|
|LY6E|IFN交叉/免疫调节|[NCBI LY6E](https://www.ncbi.nlm.nih.gov/gene/4061)；非特异活化marker|
|MT2A|金属稳态/应激|[NCBI MT2A](https://www.ncbi.nlm.nih.gov/gene/4502)；非特异活化marker|

原共同5LE（CD74/GZMA/HLA-A/HLA-DRB1/PSMB9）跨越多个功能，不拼成同质微型集合。一个IFN与加工集合重叠基因不能计成两条独立机制证据；不同集合NES、q及LE也不能作为独立重复“投票”。

[Fernandez2019](https://www.nature.com/articles/s41591-019-0590-4)与[作者仓库](https://github.com/giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques)可借鉴人斑块CD8多marker展示；父任务已核README/notebook/CD8入口，本轮未执行。 [Depuydt2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7641189/)及父任务提供仓库标识CirculatoryHealth/MicroanatomyHumanPlaque_scRNAseq提供多marker思路，不授权重跑聚类或改原注释。未复制仓库代码，因此不声称作者代码已运行，也不移植未知许可、依赖或数值门槛。

[Oshima1990](https://pubmed.ncbi.nlm.nih.gov/2341302/)的人活化CD8可表达MHC-II，以及[Burel2019](https://elifesciences.org/articles/46045)的T–monocyte复合体，只构成不同备选解释。不能凭这些论文诊断本项目污染或认定MHC-II必然来自活化CD8。需要时首先对照现成QC、T/CD8谱系和髓系共表达证据、原双细胞标记及蛋白信息；本轮仅列为草案检查点，没有重启大审计、重算doublet或新增阈值。
'''
wr('reports/LITERATURE_AND_INTERPRETATION.md',literature)
update('reports/ONE_PAGE.md',[
 ('**待验证：** 功能标签的完整文献对应、蛋白/功能读出、精度与因果机制。CD69须同时考虑驻留与活化；LY6E/MT2A没有被归为特异活化marker。MHC-II、MHC-I结构和加工支线分开。当前不能从转录表推断CD8细胞的实际呈递能力或统一低活化状态。','**文献边界已并入：** 父任务最终核查将MHC-II、MHC-I结构、PSMB9催化加工与PSME1/2调节分开；CD74兼MIF受体，CD69兼驻留/活化，GZMA表达不等于杀伤，LY6E为IFN/免疫调节语境，MT2A为金属稳态/应激。共同5LE跨多功能，不拼小集合，重叠基因不重复计独立机制。**待验证：** 本项目蛋白/功能读出、精度与因果；不能从转录表推断实际呈递能力或统一低活化。见[LITERATURE_AND_INTERPRETATION.md](LITERATURE_AND_INTERPRETATION.md)。'),
 ('**最小下一步（仅草案）：** 完成逐项功能文献核对后，将上述支持/不支持写成一条有边界的结果叙事；先不新拆微型集合。','**最小下一步（仅草案）：** 按已交接的功能边界，将上述支持/不支持及患者异质性写成一条有边界的结果叙事；先不新拆微型集合。')])
update('reports/VALIDATION_DRAFT.md',[
 ('功能含义依父任务初步边界，完整出处未齐前不作机制定论。CD69驻留/活化双义；GZMA保留细胞毒集合上下文；LY6E/MT2A暂缓特异marker标签。FUNCTION_LABEL_REVIEW.csv记录哪些已获得初步边界、哪些仍未核对。','已并入父任务最终核查：PSMB9是β1i催化亚基，PSME1/2是PA28调节亚基；CD74兼MIF受体。CD69驻留/活化双义；GZMA效应颗粒表达不等于杀伤，LY6E为IFN交叉/免疫调节，MT2A为金属稳态/应激。FUNCTION_LABEL_REVIEW.csv区分已交接注释与未审阅成员；LITERATURE_AND_INTERPRETATION.md保留具体来源和直接URL缺口。'),
 ('先完成逐基因和原集合名称的原文/官方资源核对，尤其区分结构表达、加工、交叉呈递实际功能及驻留/活化；保留完整引用和反例。','先应用已交接的原文/官方资源边界，区分结构表达、加工、交叉呈递实际功能及驻留/活化；保留完整引用和反例，不把文献背景升格为本项目功能验证。'),
 ('随后用现成全表写结果：','共同5LE跨多个功能，不定义同质小集合；IFN与加工重叠成员不算两条独立机制。Oshima与Burel仅供备选解释，必要时优先对照现成QC/谱系/髓系共表达/双细胞标记；本轮未执行该核查，不开启大审计或新阈值。\n\n随后用现成全表写结果：')])
update('reports/METHODS_AND_PROVENANCE.md', [('功能解释初步边界来自父任务，完整文献核实另存LITERATURE_HANDOFF（若收到）。未核实处不作正式引文或机制结论。','功能解释已合入父任务最终核查，原交接保存inputs/PARENT_LITERATURE_HANDOFF.md，注释/文献矩阵及解释报告同时交付。执行端没有重复检索；没有直接单基因URL的条目明确标出，不猜造链接。本地结果、文献语境与待验证功能分开。')])
update('README.md',[('完整文献标签仍待来源补齐，非执行阻断。','父任务最终文献核查已加入reports/LITERATURE_AND_INTERPRETATION.md，部分单独基因URL未随交接提供，明确保留来源层级；本项目功能意义仍待验证。')])
p=W/'INDEX.html';t=p.read_text(encoding='utf-8');t=t.replace('</body>','<p><a href="reports/LITERATURE_AND_INTERPRETATION.md">最终文献与解释边界</a> · <a href="tables/LITERATURE_METHOD_MATRIX.csv">文献/代码借鉴矩阵</a></p></body>');p.write_text(t,encoding='utf-8')
manifest=pd.read_csv(W/'tables/SOURCE_MANIFEST.csv');h=W/'inputs/PARENT_LITERATURE_HANDOFF.md';new=pd.DataFrame([dict(path=h.relative_to(R).as_posix(),bytes=h.stat().st_size,sha256=sha(h))]);manifest=pd.concat([manifest[manifest.path!=new.path.iloc[0]],new],ignore_index=True);manifest.to_csv(W/'tables/SOURCE_MANIFEST.csv',index=False,encoding='utf-8-sig')
put('receipts/LITERATURE_INCORPORATED.json',dict(status='COMPLETE',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),handoff_sha256=sha(h),source_level='Parent reports completed verification; local executor did not repeat browsing',local_new_scientific_computations=0,initial_annotation_sha256=sha(W/'inputs/FUNCTION_LABEL_REVIEW_INITIAL.csv'),final_annotation_sha256=sha(initial)))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print('LITERATURE_INCORPORATED')
