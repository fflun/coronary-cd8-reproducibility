"""Render qualification from metadata only; preserve old science and plan v1."""
from pathlib import Path
import csv,json,hashlib,re,shutil,html,statistics
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'reports/C2独立疾病验证_阶段A资格筛选_20261208_v1'
T=ROOT/'results/tables/C2_EXTERNAL_STAGE_A_20261208_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p):return list(csv.DictReader((ROOT/p).open(encoding='utf-8-sig')))
def writecsv(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def rel(p):return str(p.relative_to(ROOT)).replace('\\','/')
cov309='results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_patient_coverage_v1.csv'
cov253='results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv'
a=readcsv(cov309);b=readcsv(cov253)
coverage=[]
for x in a:
    if x['layer']=='core':
        ext=next(z for z in a if z['sample']==x['sample'] and z['layer']=='extended')
        coverage.append(dict(cohort='GSE309462',patient=x['sample'],GSM=x['GSM'],group=x['author_clinical_group'],core_CD8=int(x['n']),extended_including_core=int(ext['n']),C2='NOT_MAPPED_THIS_TASK',source=cov309))
for x in b:coverage.append(dict(cohort='GSE253903',patient=x['patient_unit_id'],GSM=x['gsm'],group=x['symptom'],core_CD8=int(x['n_core']),extended_including_core=int(x['n_extended']),C2='NOT_MAPPED_THIS_TASK',source=cov253))
writecsv(T/'T02_existing_CD8_patient_coverage.csv',coverage)
assert sum(x['core_CD8'] for x in coverage if x['cohort']=='GSE309462')==3999
assert sum(x['core_CD8'] for x in coverage if x['cohort']=='GSE253903')==2698
assert len(coverage)==24
old='reports/C2供体去重与生信扩展检索_20261208_v1/sources/'
for name in ['GSE289422_family.soft','EHJ_repo_tree.json','EHJ_readme.md']:
    if (ROOT/old/name).exists():shutil.copy2(ROOT/old/name,R/'sources'/name)
soft=(R/'sources/GSE289422_family.soft').read_text(encoding='utf-8')
samples=[]
for blk in soft.split('^SAMPLE = ')[1:]:
    lines=blk.splitlines();d={'cohort':'GSE289422','GSM':lines[0].strip()}
    for line in lines:
        if line.startswith('!Sample_title = '):d['sample_title']=line.split(' = ',1)[1]
        if line.startswith('!Sample_characteristics_ch1 = '):
            val=line.split(' = ',1)[1]
            if ': ' in val:k,v=val.split(': ',1);d[k.lower()]=v
    samples.append(d)
assert len(samples)==44 and sum(x['disease']=='CAD' for x in samples)==29
writecsv(T/'T03_GSE289422_public_metadata.csv',samples)
soft183=(R/'sources/GSE183852_family.soft').read_text(encoding='utf-8')
m183=[]
for blk in soft183.split('^SAMPLE = ')[1:]:
    lines=blk.splitlines();d={'GSM':lines[0].strip()}
    for line in lines:
        if line.startswith('!Sample_title = '):d['sample_title']=line.split(' = ',1)[1]
        if line.startswith('!Sample_characteristics_ch1 = '):
            k,v=line.split(' = ',1)[1].split(': ',1);d[k]=v
    m183.append(d)
assert len(m183)==45 and sum(x['technology']=='Single Cell' for x in m183)==7
assert sum(x['technology']=='Single Cell' and x['disease state']=='Non-diseased' for x in m183)==2
writecsv(T/'T05_GSE183852_platform_patient_metadata.csv',m183)

# Scores are readiness/evidence scores, not probabilities or publication quality.
common={'species':'Homo sapiens','C2_actual':'待阶段B按冻结C2参考核实；本轮未映射','statistics_unit':'患者；技术文库/测序run不增加n','stage_BC_status':'未授权，未启动'}
rows=[]
def add(**d):
    d.update(common);d['total_score_14']=sum(d[k] for k in ['score_tissue','score_disease','score_independence','score_comparison','score_CD8','score_access','score_metadata']);rows.append(d)
add(rank=1,cohort='GSE309462',status='优先候选；阶段A可进入选定，阶段B需另授权',tissue='颈动脉内膜切除斑块；动脉组织，非同一冠脉部位',comparison='有症状6 vs 无症状6；均为斑块患者，非健康/心衰对照',modality='全细胞scRNA-seq',platform='10x液滴单细胞；不把组织总barcode当CD8',study_n='14个GEO样本中仅纳入12个人样本；另2小鼠排除',patient_n='12名研究声明患者，各1个人样本文库',total_cells='论文最终QC 50,707；公开矩阵115,554 barcodes，非同一过滤口径',CD8_author='作者最终CD8数/逐barcode标签未取得',CD8_project='已审定core 3,999；extended 8,735包含core；boundary 599另列',CD8_per_patient='core 49–1,151；12/12有core；逐患者T02',raw_counts='12个人样本整数稀疏counts已归档并有旧读取校验；本轮不重读',metadata='GSM9267732–43；Sample1–6有症状，7–12无症状；研究声明患者键',batch='处理批次、年龄性别及详细事件资料未齐；无已证实完全混杂',independence='中国郑州独立采集；既有公开样本键交叉核查未见与主冠脉共享；按研究来源支持独立，非基因型证明',prior_use='已有CD8入口与宽早期样/症状分析；本次新C2与六刺激程序未运行，须披露再利用',code='优先复用现有已验入口/患者表及Seurat/edgeR官方实现；作者完整标签/脚本未取得',resources='预计映射4 CPU/32 GiB，统计2 CPU/8 GiB；先复用既有counts导出，实际预算阶段B锁定',key_gap='作者最终QC名单缺失；C2及GZMK逐患者配对数待映射；精细批次未恢复',role='血管病变相关RNA延伸；不能称独立心衰冠脉蛋白重复',sources='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309462 | https://pubmed.ncbi.nlm.nih.gov/41082328/ | '+cov309,score_tissue=2,score_disease=1,score_independence=2,score_comparison=2,score_CD8=2,score_access=2,score_metadata=1)
add(rank=2,cohort='GSE253903',status='并列高资格备选；不自动同时运行',tissue='颈动脉内膜切除斑块；动脉组织，非冠脉',comparison='有症状6 vs 无症状6；症状为术前6个月卒中/TIA；无症状非健康',modality='全细胞scRNA-seq',platform='10x；该子系列为RNA，蛋白属于另一个GSE253902子系列',study_n='本文总队列21不用于本子系列分母；GSE253903为12人',patient_n='12匿名患者、12BioSample、12library、27SRR技术run',total_cells='本轮未重汇总全组织；CD8资格直接以现有审定逐患者表核对',CD8_author='作者本子系列CD8精确总数未取得',CD8_project='已审定core 2,698；extended 4,088包含core；boundary 617另列',CD8_per_patient='core 21–561；12/12有core；逐患者T02',raw_counts='12样本counts已有归档；旧PhaseB与逐患者键已验收；本轮不重读',metadata='GSM8029962–73；年龄性别12/12可用；症状6+6',batch='处理日期/详细批次NA；旧部分簇来源集中，保留限制，不按簇号认C2',independence='独立颈动脉研究；GSE253902为同论文另外6个样本，公开样本名不重叠；不是冠脉主队列',prior_use='已有宽状态和症状分析；旧C1=708不是冠脉C2；原受限143/467、7人比较不等于本任务可用C2规模',code='复用既有患者键链和冻结core；独立参考映射需阶段B；不机械移植旧C1/C2名称',resources='预计映射4 CPU/32 GiB，统计2 CPU/8 GiB；本地已有材料，新增下载低',key_gap='1人仅21 core；C2实际数未核；20细胞混合mural旧群HOLD保留，不自动删除',role='第二套动脉症状RNA延伸；不与GSE253902表型当完全不同研究中心',sources='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253903 | https://pubmed.ncbi.nlm.nih.gov/38385291/ | '+cov253,score_tissue=2,score_disease=1,score_independence=2,score_comparison=2,score_CD8=2,score_access=2,score_metadata=1)
add(rank=3,cohort='GSE289422',status='条件备选；CD8实际计数未核，不判为当前可直接开跑',tissue='冻存外周血PBMC，活CD45+流式富集',comparison='冠脉造影CAD29 vs No CAD15；非心衰对照',modality='全细胞scRNA-seq',platform='10x Chromium；冻存后活细胞分选',study_n='作者起始47，QC后44；公共GEO44；旧README46不采用',patient_n='44个研究声明患者；29+15由SOFT重新计数',total_cells='文献平均2489白细胞转录组/患者；不据平均值推算CD8',CD8_author='正文有CD8各状态；未取得CD8总数及逐患者精确表',CD8_project='未运行；不能从PBMC总数换算CD8',CD8_per_patient='NA_NOT_VERIFIED；缺补充S5/S6或公开逐细胞注释',raw_counts='GSM对应matrix.mtx.gz/feature/barcode公开链接；本轮仅复用SOFT，不下载矩阵',metadata='患者编号、CAD、性别可接；原47到44见正文；不擅自使用未公开随访',batch='冻存LURIC1997–2003；样本处理批次未落地，RPCA不代替批次诊断',independence='德国LURIC独立于主冠脉来源；按采样研究支持独立，未做遗传去重',prior_use='只有检索与元数据；本项目未跑新表达；论文已有huCIRA分析，不能冒充我们方法首创',code='作者GitHub当前仅README；已有huCIRA字典/官方实现可复用，不等于获取完整研究脚本',resources='44份全PBMC矩阵预计高于两颈动脉；拟分样本提取，4 CPU/32 GiB起，体积与峰值待B预检',key_gap='补充PDF官方CDN返回403已停止；CD8逐患者数、注释和批次未齐',role='跨组织CAD延伸；不是CD127蛋白重复；优先顺位低于已核CD8动脉',sources='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289422 | https://academic.oup.com/eurheartj/advance-article/doi/10.1093/eurheartj/ehag553/8761390 | sources/GSE289422_family.soft',score_tissue=0,score_disease=1,score_independence=2,score_comparison=2,score_CD8=1,score_access=2,score_metadata=1)
add(rank=4,cohort='SCP1303_Chaffin2022',status='心衰独立组织储备；CD8规模及可访问元数据未核',tissue='左心室非梗死自由壁，心肌非冠脉',comparison='可提出DCM11 vs 非衰竭16；HCM15保留独立组，不自动合并',modality='单核snRNA-seq；不是全细胞',platform='10x 3-prime v3；预mRNA核计数',study_n='起始44人；QC后42人；技术重复不当新增患者',patient_n='11 DCM +15 HCM +16非衰竭；完整对照范围需B锁定',total_cells='592,689个核，不是592,689个全细胞或免疫细胞',CD8_author='作者主注释含lymphocytes/NK样子群；未核CD8独立数',CD8_project='无本项目CD8入口；不因总核数大而准入',CD8_per_patient='NA_NOT_VERIFIED；不能把lymphocytes等同CD8',raw_counts='论文声明SCP1303公开；门户可查看，下载要求登录；本轮未登录/下载',metadata='MAGNet/Penn研究来源；个人技术重复和批次表需下载后闭合',batch='核文库/重复及组别分布尚未恢复；不能与全细胞组直接混合',independence='MAGNet/Penn采样来源独立于主冠脉WashU来源，研究层支持；逐患者跨库键尚未完成',prior_use='本项目尚未计算；论文主要研究心肌/成纤维细胞，不等于CD8不能做',code='论文和公共门户可定位；本轮未取得CD8元数据或直接分析对象',resources='592689核整体重跑成本高；仅当可取带患者键免疫/CD8 metadata与counts子集后另估资源，不先整库下载',key_gap='精确CD8规模未知且核转录组可能覆盖不足；需小表资格先过，再考虑大型文件',role='同病跨组织RNA验证储备；不能称冠脉重复',sources='https://pubmed.ncbi.nlm.nih.gov/35732739/ | https://singlecell.broadinstitute.org/single_cell/study/SCP1303/single-nuclei-profiling-of-human-dilated-and-hypertrophic-cardiomyopathy',score_tissue=1,score_disease=2,score_independence=2,score_comparison=2,score_CD8=0,score_access=1,score_metadata=1)
add(rank=5,cohort='GSE183852',status='暂缓作为独立疾病重复；同中心独立性及CD8计数待核',tissue='左室透壁心肌/心尖；不是冠脉',comparison='全细胞5 DCM vs 2非病变；单核13 DCM vs 25非病变，必须分开',modality='混合：7人全细胞scRNA +38人单核snRNA，分别登记',platform='10x 5-prime；新鲜细胞与冻存核不同制备',study_n='官方GEO45人；7全细胞、38单核，不可写45人scRNA',patient_n='GEO与作者代码确认全细胞H1/3/4/6/8 DCM，H5/7对照',total_cells='论文49,723全细胞 +220,752核；精确对象维度未新读取',CD8_author='主文T/NK；后续专门T细胞再分析有CD8，精确CD8及每人计数仍未获得',CD8_project='未读取其大型Robj；无项目已验CD8入口',CD8_per_patient='NA_NOT_VERIFIED；不能用49,723全细胞替代',raw_counts='GEO有DCM_Cells/Nuclei/Integrated.Robj.gz及Integrated_Counts.csv.gz；发布存在已核，counts层/键未读取验真',metadata='45 GSM及技术字段已本轮下载解析T05；论文正文28/17与摘要/官方设计27/18不一致，采用GEO逐样本及Fig1',batch='平台与存储方式强相关，分支内病例对照均存在；不把sc/sn合并成增加样本量',independence='与主冠脉/已重叠GSE217494同WashU/Lavine来源；未见可闭合跨库个人键；不指控已重复，也不认证独立',prior_use='本项目未计算；外部有专门T细胞再分析，未据其阳性/阴性决定排序',code='作者仓库可用commit 54968647770a6b88bd7c4a1a0e6f372901d7eae7；全细胞代码已查；含未随包给出的人工cells名单，不声称完整复跑',resources='单独49,723全细胞分支可拟4 CPU/32 GiB；先解决供体独立性和CD8规模，避免下载混合270k对象',key_gap='全细胞仅2对照；同中心潜在重用未解决；实际CD8数未知；完整人工筛选名单缺失',role='同病心肌方法/生物学储备；现阶段不能作为认证独立验证',sources='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183852 | https://pubmed.ncbi.nlm.nih.gov/35959412/ | https://github.com/alkoenig/Atlas_of_Human_Heart_Failure_Lavine | https://pubmed.ncbi.nlm.nih.gov/41453508/',score_tissue=1,score_disease=2,score_independence=0,score_comparison=1,score_CD8=1,score_access=1,score_metadata=1)
writecsv(T/'T01_five_cohort_qualification.csv',rows)

program_path=ROOT/'results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/programs_frozen.json'
pj=json.loads(program_path.read_text(encoding='utf-8'));stat=pj['programs']['STAT5']
sigpath=ROOT/'results/C2_STIMULUS_REFERENCE_20261208_v1/run01/inputs/gene_sets_frozen.json'
gj=json.loads(sigpath.read_text(encoding='utf-8'))
keys=[f'CD8_Memory_T_cell|{cyt}|{direction}|clean' for cyt in ['IL-2','IL-15','IL-7'] for direction in ['upregulated','downregulated']]
assert all(k in gj for k in keys)
plan={'version':'v1.1 Stage-A amendment 2026-12-08','execution_status':'STAGE_A_COMPLETE_WAIT_USER_SELECTION; B/C NOT STARTED','original_plan_unchanged':'reports/C2独立疾病验证_生信项目书_20261208_v1/01_后续生信项目书.md','stage_A_fields':list(rows[0]),'recommended_cohort':'GSE309462','selected_by_user':None,'seed':20261208,'permutation_num':10000,'permutation_semantics':'gene-set permutations of preranked patient-model statistics, not patient permutations; retain raw zero and report below empirical resolution, not exact P=0','primary_signatures':keys,'signature_source':rel(sigpath),'signature_sha256':sha(sigpath),'paired_interaction':{'concept':'~ patient + state + state:disease','implementation':'~ patient + state + interaction; interaction=I(state==C2)*I(disease==case)','reference_state':'GZMK','reference_disease':'control','contrast':'(C2-GZMK)_case - (C2-GZMK)_control on log-expression scale','rank_metric':'sign(interaction_logFC)*sqrt(QL_F), one-df edgeR QL contrast','GSEA':'GSEApy prerank; same universe and fixed six signatures','patient_pair_rule':'both C2 and GZMK meet blind-frozen eligibility; unpaired valid C2 retained in C2-only primary analysis','multiplicity':'C2 disease six and interaction six are two declared question families; report BH6 plus native GSEA FDR separately in each; all results retained','numeric_check':'T04_synthetic_interaction_design_check.csv','not_executed':'No real counts, no edgeR fitting, no GSEA run in Stage A'},'patient_threshold_stage_B':{'status':'not selected; freeze after blind coverage review and before disease effects','candidate_min_C2':[8,10],'basis':'patient/state counts, UMI and gene coverage; no effect/P-based selection','legacy_10_20':'superseded as automatic rule; 20 not mandatory','same_rule_all_groups':True},'auxiliary_STAT5':{'source':rel(program_path),'sha256':sha(program_path),'key':'programs.STAT5.clean_genes','parent_genes':len(stat['genes']),'clean_genes_n':len(stat['clean_genes']),'excluded':stat['excluded'],'gene_list':stat['clean_genes'],'interpretation':'shared cytokine/STAT5-associated transcription, not IL7-specific functional assay'},'stop':'User must select cohort and explicitly authorize separate Stage B/C task. No automatic fallback after negative result.'}
(R/'方案补充_v1.1.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2),encoding='utf-8')

intro='''# 阶段 A：五个候选的资格筛选与首选建议

日期：2026-12-08。范围：公开文献、元数据、已有小型计数表和合成设计矩阵。**阶段 A 已完成；等待用户选队列，阶段 B/C 未启动。**

**首选建议：GSE309462。** 先验证“有症状与无症状颈动脉斑块中，C2 对应群的六组细胞因子相关程序是否出现类似变化”。其优势是全细胞动脉组织、12名患者6+6、有已审定CD8入口，当前可实施性最好。它回答血管病变延伸，不直接重复心衰冠脉或CD127蛋白下降。

同病心肌候选与动脉候选使用同一套评分；没有因为原发现是心衰就优先选择免疫捕获未知的心肌单核数据，也没有按旧分析是否显著挑队列。五个候选中，两套颈动脉可提交阶段B选择；另外三套保留为条件候选，不把未核实项填成合格。

## 1. 一眼能看懂的资格总表

|顺位|队列|真正的样本与技术|实际CD8证据|资格分/14|目前判断|
|---|---|---|---|---:|---|
'''
summarycells=[('12人；有症状6/无症状6；全细胞','core 3,999；每人49–1,151','首选'),('12人；有症状6/无症状6；全细胞','core 2,698；每人21–561','并列高资格备选'),('44人；CAD29/No CAD15；全细胞PBMC','文献有CD8状态，但精确总数/每人数量未核','条件备选'),('42人；DCM11/HCM15/非衰竭16；单核','592,689是总核数；CD8数未核','心衰组织储备'),('7人全细胞（5/2）＋38人单核（13/25）','全细胞49,723；CD8数与独立性未核','暂缓独立验证')]
for d,(n,c,s) in zip(rows,summarycells):intro+=f"|{d['rank']}|{d['cohort']}|{n}|{c}|{d['total_score_14']}|{s}|\n"
intro+='''
核心CD8计数是本项目既有、已审定入口，**不是作者原始CD8计数，也不是C2计数**。extended包含core，不能相加。C2与GZMK在多少患者中够数，必须在阶段B映射后按盲法门槛确定；阶段A不猜C2比例。

完整机器可读字段见 [T01资格表](../../results/tables/C2_EXTERNAL_STAGE_A_20261208_v1/T01_five_cohort_qualification.csv)，24位既有颈动脉患者的CD8数量见 [T02](../../results/tables/C2_EXTERNAL_STAGE_A_20261208_v1/T02_existing_CD8_patient_coverage.csv)。

## 2. 评分标准与并列取舍

评分仅表示当前对本任务的适合程度与证据可用性，不是研究质量、发表潜力或成功概率。每项0–2，总分14；NA按“尚无证据分”计0，不意味着没有该类细胞。

|项目|2分|1分|0分|
|---|---|---|---|
|组织匹配|动脉壁/斑块|心肌等邻近器官组织|外周血等远端组织|
|疾病匹配|心衰/心肌病与非衰竭对照|明确其他血管疾病/症状对照|无对应疾病比较|
|独立性|独立研究采样来源支持且无已知重叠|来源独立性部分支持|同中心潜在重用未排除或已重叠|
|患者比较|两组均至少5位研究声明患者|两组存在但至少一组<5|患者/组别不能恢复|
|CD8规模证据|已取得逐患者CD8实数|论文确认CD8群，但精确计数未取得|只有更宽谱系或尚无CD8证据|
|counts可用性|公开可得矩阵或本地有效counts回执|对象有声明但需登录/层与键尚未验|无可用计数来源|
|元数据/批次|患者、组别及处理批次可核|患者组别有据，批次或详细临床不全|关键映射不清|

GSE309462与GSE253903同为12分：首选前者是因既有core总量3,999高于2,698，最小患者49高于21；但前者缺作者最终QC名单，后者临床定义、年龄性别更完整，两者均有合理价值。并列不靠小数强行制造精确差距。GSE289422与SCP1303同为9分：前者已证明CD8各状态存在且全细胞富集免疫，后者疾病更贴近且独立性较好，但实际CD8覆盖未知。GSE183852低分主要是独立性未核、全细胞仅2对照，不是认定该数据无用。

## 3. 每个队列的完整资格记录

'''
labels={'tissue':'组织','comparison':'对照的准确含义','modality':'全细胞/单核','platform':'平台','study_n':'研究总规模','patient_n':'患者/技术单位','total_cells':'全组织规模','CD8_author':'作者CD8规模','CD8_project':'项目已核CD8规模','CD8_per_patient':'逐患者CD8','C2_actual':'C2规模','raw_counts':'计数可得性','metadata':'样本/临床键','batch':'批次与混杂','independence':'供体独立性','prior_use':'既往使用情况','code':'代码来源','resources':'预计资源（计划，非已执行）','key_gap':'未决项','role':'能回答的问题','sources':'来源'}
for d in rows:
    intro+=f"### {d['rank']}. {d['cohort']}｜{d['status']}\n\n|字段|核查结果|\n|---|---|\n"
    for k,label in labels.items():
        value=str(d[k]).replace('|','；')
        if k=='sources':value='；'.join(f'[{x.strip()}]({x.strip()})' if x.strip().startswith('https') else x.strip() for x in d[k].split('|'))
        intro+=f'|{label}|{value}|\n'
    intro+='\n'
intro+='''## 4. 本轮解决的口径问题与仍缺证据的地方

- GSE253903按已验收PhaseB与逐患者表确定为2,698 core/4,088 extended；不混入其他阶段数字。12个人不是27个测序run，也不是全文21人。旧C1、旧C2等编号不可直接改名冠脉C2。
- GSE289422正文写明最初47人、QC后44人，官方SOFT实际44人且29 CAD/15 No CAD；不是再从44扣3变成41。GitHub旧46人说明不优先于GEO和正文。
- GSE183852官方设计及45份GSM支持7人全细胞（2对照5DCM）、38人单核（25对照13DCM）；论文Results段落的28/17与摘要27/18有矛盾，资格以逐GSM技术/疾病字段和Fig1为据，不悄悄拼成45人全细胞。
- SCP1303起始44人，质控后42人，592,689个是核；技术重复按患者聚合。主文lymphocyte与NK样亚群不能给出CD8数量。
- 后三队列精确CD8数尚未取得，资格表明确待核，未用文献总细胞数、T/NK比例或平均细胞数代算。GSE183852后续T细胞论文支持存在CD8群，但未给可复用的逐患者计数表。
- GSE289422官方补充PDF请求返回403，已留日志并停止；SCP1303门户要求登录下载，未绕过。现有两个可推进的动脉候选不依赖解决这些下载问题。

两套颈动脉曾用于宽早期样/症状探索；不会假称从未分析的新盲验证队列。它们相对于冠脉主发现是独立采样研究，新C2定义与六程序检验须预先锁定。既往阴性不取消资格，也不能在重跑后只保留有利版本。

GSE217494因已有供者强匹配/疑似重叠，不重新列为独立候选；GSE190570遵守既有收口，不重启。首轮不是全库穷尽搜索，本次五个候选是对已有线索的有界资格筛选。

## 5. 四项微调与阶段停点

四项已写入[方案补充v1.1](02_四项方案补充与执行边界.md)及[机器可读方案](方案补充_v1.1.json)。原v1项目书与科学输入均保留。

本次仅验证了合成metadata的设计矩阵，不是完成edgeR/GSEA真实环境预检。实际B/C仍需复用有效回执并补齐新链路预检后才能读真实对象计算。

**已验证：** 文献/官方登记、现有逐患者CD8计数、全细胞与单核拆分、44人GEO分组、合成交互编码、冻结STAT5来源及保全哈希。

**待验证：** 新C2映射、C2/GZMK患者配对规模；后三队列实际CD8数；GSE183852跨研究个人独立性；新疾病效应。

**计划：** 用户决定一个队列后，另开独立任务执行阶段B；身份和门槛锁定、取得对应阶段授权后进入C。当前没有新队列表达读取、重聚类、映射、pseudobulk或疾病检验。

**建议下一步裁决：选GSE309462作为首个“血管症状相关RNA延伸”队列，启动单独阶段B任务；GSE253903保留备选。本报告交付后停在阶段A，不自动推进。**
'''
(R/'01_五队列资格表与首选建议.md').write_text(intro,encoding='utf-8')

amend='''# 四项方案补充与执行边界（v1.1）

2026-12-08。依据用户本轮明确授权。此文件补充而不覆盖原项目书v1。状态：阶段A实施完成；阶段B/C方法约定已登记、科学计算未启动。具体候选尚待用户选定。

## 1. 队列资格

纳入全细胞/单核、研究与实际RNA人数、作者CD8数/项目已核CD8数/逐患者数、计数来源与未决项。动脉病变和心衰组织、PBMC用同一评分体系；不以总细胞数、论文档次或已有P值代替资格。

## 2. 配对edgeR交互作为C2−GZMK主统计

科学比较固定为 `(C2−GZMK)病例 − (C2−GZMK)对照`。患者是独立单位；从原始整数counts按患者×状态聚合，保留同一患者的状态配对。C2-only疾病主比较与“是否更偏向C2”的交互问题分别报告。

概念式：`~ patient + state + state:disease`。由于疾病在患者内不变，直接采用R默认factor展开会冗余；合成8患者/16行检查显示11列、秩10。采用**等价满秩编码**：

```r
state <- factor(state, levels = c("GZMK", "C2"))
disease01 <- as.integer(disease == "case")
interaction <- as.integer(state == "C2") * disease01
design <- model.matrix(~ patient + state + interaction)
# edgeR QL检验interaction一自由度系数
# signed_rank = sign(interaction_logFC) * sqrt(QL_F)
# signed_rank -> GSEApy prerank
```

合成检验：满秩10/10，两种公式列空间相同；设定真实交互3，恢复3。详见T04与R脚本。这只是接口/编码核验，不是新生物学结果；不声称已跑edgeR或模型全链预检。

同一患者须两状态均达到预先锁定的样本资格。没有足够GZMK的患者不造零计数配对；若C2本身合格仍可保留在C2-only模型。患者固定效应已吸收患者层面不随状态变化的主效应，不强塞疾病/年龄主项造成秩亏。需要额外状态相关协变量时在任务单锁定并核可识别性，不事后增删找显著。

保留`ssGSEA(C2−GZMK)`患者散点/效应作配套解释；不单靠该分数判定六组程序，也不以任一辅助P跨0.05否决患者级主观察。两类主要问题各固定六签名家族，分别列名义P、BH6及GSEA原生FDR，不混称患者置换，不相减NES，不以两组单独P值差异代替交互。

## 3. GSEA置换10,000、固定种子

后续新任务统一`permutation_num=10000`、`seed=20261208`，复用GSEApy1.3.1（执行时核实），保留旧1000次结果。这提高Monte Carlo分辨率，**并不能保证软件永不输出0**：保留原始输出；报告未观察到超越及实际同号零分布数量/分辨率，不能将零写作真实概率为零，也不私改核心P计算。

pre-ranked GSEA的置换是基因集/排序相关零模型，不是10,000次患者标签置换。将患者级edgeR统计作为输入与置换类型分开说明。签名依据原冻结Memory CD8六套clean集合，不选择最小P的签名替换；总CD8参考及IFN解释保留原计划。

## 4. 原冻结STAT5与患者最低细胞规则

辅助程序锁定原`programs.STAT5.clean_genes`，来源为`results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/programs_frozen.json`；原文件199基因、排除CD44/SELL后197基因。JSON记录源SHA与完整197基因，后续仅按可测/表达宇宙求交并报告覆盖，不重选有利基因。它是共享细胞因子/STAT5相关转录程序，不自动等于IL-7特异反应。

阶段B在不查看疾病表达效应/P值的前提下，以匿名患者×状态的数量、UMI与基因覆盖决定C2最低**≥8或≥10**。不按某一组是否保留或显著选择；各组同一规则，锁定后报告患者流转。GZMK配对资格同样预列。原拟议≥10/≥20不再是自动强制规则；20不作为额外一票否决。当前不裁定8或10，不凭未知C2数量先设门槛。

## 5. 运行边界

阶段A结束立即停；选定候选和新阶段需用户拍板。后续单队列独立任务携带输入SHA、冻结参考、患者键、身份标准、统计对照与停止条件。先真实环境合成链路预检，复用有效旧预检，不升级共享环境。拟映射4CPU/32GiB、统计2CPU/8GiB，禁止嵌套超配；具体预算按选定对象锁定。

本次R合成检查有Windows locale启动警告，矩阵满秩/真值恢复检查通过；已记录，不影响结果。未安装依赖、未连接科研服务器、未读取大型研究对象。
'''
(R/'02_四项方案补充与执行边界.md').write_text(amend,encoding='utf-8')

# A simple self-contained qualification viewer; no external assets or publishing.
parts=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>C2阶段A队列资格</title><style>body{font:16px/1.7 system-ui,Microsoft YaHei;margin:40px auto;max-width:1160px;padding:0 20px;color:#163047}h1,h2{line-height:1.35}table{border-collapse:collapse;width:100%;margin:20px 0}td,th{border:1px solid #dbe2e9;padding:10px;text-align:left;vertical-align:top}th{background:#edf4f6}td:first-child{min-width:110px}a{color:#126b99}.note{padding:18px;background:#e9f4ef;border-left:5px solid #28815b}details{margin:18px 0}summary{font-weight:bold;cursor:pointer}.wrap{overflow-x:auto}</style><h1>C2独立疾病验证 · 阶段A</h1><p>2026-12-08 · 仅资格筛选 · 阶段B/C未启动</p><div class="note"><b>建议首选GSE309462</b>：全细胞动脉组织、6+6患者、已有3,999个核心CD8。验证症状相关RNA延伸，不冒充心衰冠脉蛋白重复。等待用户选定后再开独立任务。</div><p><a href="01_五队列资格表与首选建议.md">完整中文报告</a> · <a href="../../results/tables/C2_EXTERNAL_STAGE_A_20261208_v1/T01_five_cohort_qualification.csv">完整资格CSV</a> · <a href="../../results/tables/C2_EXTERNAL_STAGE_A_20261208_v1/T02_existing_CD8_patient_coverage.csv">逐患者CD8表</a> · <a href="02_四项方案补充与执行边界.md">四项方案补充</a></p><div class="wrap"><table><tr><th>候选</th><th>人数与技术</th><th>实际CD8证据</th><th>分数/14</th><th>状态</th></tr>']
for d,(n,c,s) in zip(rows,summarycells):parts.append('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in [d['cohort'],n,c,d['total_score_14'],s])+'</tr>')
parts.append('</table></div><p>分数仅表示本任务当前资格，不预测阳性或期刊档位。CD8不是C2；未知数不当作零。C2数量必须阶段B映射后再核。</p>')
for d in rows:
    parts.append('<details><summary>'+html.escape(d['cohort']+'：'+d['status'])+'</summary><table>')
    for k,label in labels.items():parts.append('<tr><th>'+label+'</th><td>'+html.escape(str(d[k]))+'</td></tr>')
    parts.append('</table></details>')
parts.append('<p><b>已完成：</b>资格/计数汇总与合成交互编码。<b>待核：</b>C2身份、后三队列CD8规模及新疾病效应。<b>停点：</b>用户选队列，B/C另行授权。</p></html>')
(R/'00_阶段A结果入口.html').write_text(''.join(parts),encoding='utf-8')

before=json.loads((R/'protected_before.json').read_text(encoding='utf-8'))
integrity=[{'path':p,'sha_before':h,'sha_after':sha(ROOT/p),'unchanged':h==sha(ROOT/p)} for p,h in before.items()]
assert all(x['unchanged'] for x in integrity)
writecsv(T/'T06_protected_science_integrity.csv',integrity)
sources=[]
for p in sorted((R/'sources').glob('*')):
    if p.is_file():sources.append({'path':rel(p),'bytes':p.stat().st_size,'sha256':sha(p)})
(R/'source_manifest.json').write_text(json.dumps(sources,ensure_ascii=False,indent=2),encoding='utf-8')
qa={'date':'2026-12-08','stage':'A_COMPLETE_WAIT_USER','candidate_count':len(rows),'existing_patient_rows':len(coverage),'GSE309462_core':3999,'GSE253903_core':2698,'GSE289422_patients':44,'GSE289422_CAD_NoCAD':[29,15],'GSE183852_cell_nucleus_patients':[7,38],'synthetic_design_only':True,'new_scientific_computation':False,'new_expression_download':False,'new_chat_created':False,'stage_BC_started':False,'old_scientific_files_unchanged':all(x['unchanged'] for x in integrity),'old_plan_v1_unchanged':True,'STAT5_clean_n':len(stat['clean_genes']),'remaining_gaps':['C2 counts require authorized Stage B','three cohorts exact CD8 count unverified','GSE183852 independent donor status unresolved'],'no_claim_of_full_compute_preflight':True}
(R/'delivery_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(qa,ensure_ascii=False,indent=2))
