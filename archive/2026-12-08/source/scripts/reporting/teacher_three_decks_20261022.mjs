import fs from 'node:fs/promises';
import path from 'node:path';
import crypto from 'node:crypto';
import {pathToFileURL} from 'node:url';
import {createRequire} from 'node:module';
const ROOT='C:/Users/CYZ20/Documents/单细胞测序';
const DIR=ROOT+'/reports/导师汇报_三条路线_20261022_v1', WORK=DIR+'/制作', OUT=DIR+'/成品';
const MOD='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/node/node_modules';
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1017.22135/skills/presentations';
const PY='C:/Users/CYZ20/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe';
process.env.RUNTIME_NODE_MODULES=MOD; process.env.CODEX_PRIMARY_RUNTIME_NODE_MODULES=MOD;
const {Presentation,PresentationFile}=await import(pathToFileURL(MOD+'/@oai/artifact-tool/dist/artifact_tool.mjs').href);
const req=createRequire(MOD+'/entry.cjs'), sharp=req('sharp');
await fs.mkdir(WORK,{recursive:true});await fs.mkdir(OUT,{recursive:true});
const used=new Map(), images=[];const abs=p=>path.isAbsolute(p)?p:path.join(ROOT,p);
async function read(p){const b=await fs.readFile(abs(p));used.set(abs(p),{path:abs(p),bytes:b.length,sha256:crypto.createHash('sha256').update(b).digest('hex')});return b;}
function csv(s){let rows=[],row=[],v='',q=false;for(let i=0;i<s.length;i++){let c=s[i];if(c==='"'){if(q&&s[i+1]==='"'){v+='"';i++;}else q=!q;}else if(c===','&&!q){row.push(v);v='';}else if(c==='\n'&&!q){row.push(v.replace(/\r$/,''));if(row.some(Boolean))rows.push(row);row=[];v='';}else v+=c;}if(v||row.length){row.push(v.replace(/\r$/,''));rows.push(row);}const h=rows.shift().map(x=>x.replace(/^\uFEFF/,''));return rows.map(r=>Object.fromEntries(h.map((k,i)=>[k,r[i]??''])));}
async function rows(p){return csv((await read(p)).toString('utf8'));}
const old=JSON.parse((await read('reports/导师汇报_20261021_v2/制作/slides.json')).toString());
const dict=await rows('results/tables/atlas_CD8_target01_evidence_rulebook.csv');
const luoGenes=await rows('results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/program_gene_source_mapping.csv');
const states=await rows('results/tables/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/state_evidence_summary.csv');
const fixed19=await rows('results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv');
const pts=await rows('results/tables/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_patient_endpoint_table_v2.csv');
const ROOTNOTES='reports/导师汇报_20261022_v2b/成品/03_老师追问_先短答再讲细节.md';
await read(ROOTNOTES);await read('STATUS.md');
const S={
 atlas:'reports/导师汇报_20261021_v1/详细附录与方法细节.md',
 target:'reports/CD8-TARGET-01_orchestrator_freeze.md',rule:'results/tables/atlas_CD8_target01_evidence_rulebook.csv',
 b1:'reports/B1-MATCH-TR1_orchestrator_acceptance_and_B1_freeze.md',
 oldclinical:'reports/HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01_executor_evidence_v1.md',
 cd:'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',
 de:'reports/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_integrated_report_v1.md',
 u:'reports/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_controller_acceptance_v1.md',
 rep:'reports/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_controller_acceptance_v1.md',
 sym:'reports/HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_integrated_report_v1.md',
 symprog:'reports/HUMAN-GSE253903-PATIENT-SYMPTOM-PROGRAM-01_executor_evidence_v1.md',
 path:'reports/HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01_controller_acceptance_v1.md',
 luo:'reports/HUMAN-CD8-LUO-STATE-ANNOTATION-REPLICATION-01_executor_evidence.md',
 method:'reports/HUMAN-CD8-LUO-METHOD-REPLICATION-REVIEW-01/原文方法与项目对照.md',
 func:'reports/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_controller_acceptance.md',
 ft:'reports/tasks/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_executor_task.md',
 kegg:'reports/HUMAN-CD8-LUO-KEGG-RESUME-20261022_execution_report.md',
 within:'reports/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_controller_acceptance.md',
 depth:'reports/HUMAN-GSE314596-SNN10-DEPTH-MEMORY-COMPARISON-01_controller_acceptance.md',
 joint:'reports/HUMAN-CD8-SNN10-MAINFIG-RESULTS-INTEGRATION-01_v3/Results_中英与图注.md',
 cross:'reports/HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01_controller_acceptance.md',
 clinical:'reports/HUMAN-GSE314596-SNN10-GZMK-CLINICAL-GAP-01_controller_acceptance.md'
};
for(const p of Object.values(S))await read(p);
const decks=[];
function deck(id,title,subtitle){const d={id,title,slides:[],questions:[]};decks.push(d);d.slides.push({title,lines:[subtitle,'研究对象、方法、原图与已完成结果','2026年10月22日'],kind:'cover',notes:subtitle+'。这份单独汇报自己的研究对象。',sources:[]});return d;}
function tab(d,title,values,take,sources,notes='',opts={}){d.slides.push({kind:'table',title,values,take,sources,notes,...opts});}
function fig(d,title,img,take,sources,notes='',sub=''){d.slides.push({kind:'figure',title,image:img,take,sub,sources,notes});}
function txt(d,title,lines,sources,notes='',opts={}){d.slides.push({kind:'text',title,lines,sources,notes,...opts});}
function appendix(d){d.mainCount=d.slides.length;}
const qcf=[['来源','已用QC范围','图谱层级 / 保留规模'],['GSE314596','nFeature 300–8000；mt<20%','13,330 CD8'],['GSE131778','nFeature 400–6000；mt<15%','11,756源细胞；282 CD8'],['GSE198750','nFeature 400–7000；mt<15%','68,915源细胞；2,281 CD8'],['GSE317680','nFeature 400–7000；mt<15%','31,825源细胞；48 CD8'],['GSE184073','CD45+富集；沿用源级处理','1,323 T细胞；382 CD8']];
const qcNote='区间是既有方法记录，实际边界比较符号以源代码为准。GSE184073历史DF排除168、真实捕获装载与影响仍有限定；合成接口等价不等于逐真实细胞排除混合。各来源处理链不同。';
const figBase='results/figures/';
const d1=deck('01','五来源CD8图谱与127个候选','从公开动脉数据建立图谱，刻画多程序候选的表达特征');
tab(d1,'五个来源与CD8数量',old[3].rows,'49,783个T细胞；16,323个CD8',[S.atlas],old[3].notes,{widths:[1.2,2,2.6,.7],font:26});
tab(d1,'公开数据整理与分析流程',[['步骤','实际方法 / 参数','形成的产物'],['数据接入','作者对象与公开计数矩阵','来源级counts、barcode、metadata'],['质量检查','按来源沿用实际QC；谱系/双细胞证据审查','T层49,783；CD8层16,323'],['标准化与整合','LogNormalize；vst 3,000 HVG；PCA50取1–30；Harmony sample_batch','保存的表达层与低维空间'],['历史分区','旧NN：k=20、resolution=0.6','11群及原127/473名单'],['现行状态分区','SNN：k=20、prune=1/15、resolution=0.6','15群，独立版本']],'旧候选与现行分区分别保留',[S.atlas],qcNote,{widths:[1.1,3.2,2]});
fig(d1,'T细胞识别与CD8提取',figBase+'FigA_T_reviewed_v1_subtype_UMAP.png','49,783个T细胞中保留16,323个CD8',[S.atlas],'多基因T/CD8骨架、既有群和冲突证据联合审查。1,711个CD8A/B双未检出细胞依骨架证据仍保留。','谱系核查：CD3D/E/G、TRAC、TRBC1/2、CD8A/B');
tab(d1,'127个候选的联合条件',[['证据轴','实际marker','主条件'],['T/CD8','CD3D CD3E TRAC CD247 CD8A CD8B','score≥0.40；检出≥2'],['记忆相关','TCF7 LEF1 IL7R BCL2 SLAMF6 ID3 MAL','score≥0.60；检出≥3'],['激活/耗竭背景','PDCD1 TIGIT TOX LAG3 HAVCR2 CTLA4\nENTPD1 TNFRSF9 NR4A1 NR4A2 NR4A3','score≥0.55；检出≥3'],['竞争状态','细胞毒、NK、增殖、IFN、应激、竞争谱系','保留低边界flag条件']],'主分数：既有基因跨细胞秩百分位的程序均值',[S.rule,S.target],'这是项目联合规则，不是罗论文的整套原方法。CXCL13缺行保留缺失。条件应用于既有路由：primary249和supporting473，非任意全体重筛。规则完整表在附录。',{widths:[1,3.7,1.6],font:25});
fig(d1,'127个候选在原图谱中的位置',figBase+'atlas_CD8_target01_proposed_status_existing_UMAP.png','127个候选；473个supporting另存；历史NN分区9个群包含候选',[S.target],'历史图中proposed是执行时字段，127正式按条码冻结。主要旧群1=55、2=22、5=20、0=16；这不是现行SNN同编号。','来源：GSE314596 121；GSE198750 5；GSE184073 1');
fig(d1,'候选、记忆与效应参照的程序',figBase+'atlas_CD8_target01_joint_program_overview.png','记忆相关与激活背景共同用于候选描述',[S.target,S.rule],'127作为操作性候选接受；高置信身份数为0。primary臂相对naive参照偏激活/过渡，不能把后续局部匹配参照误说成同一naive比较。','对照包含naive/Tcm、GZMK过渡、细胞毒及竞争状态');
tab(d1,'同来源、同工作样本、同旧群匹配',[['项目','实际数量 / 方法'],['完整候选','127'],['进入主匹配','126；另1个保留unmatched'],['主参照','630个独立细胞；每候选1:5'],['精确层','60个dataset × working unit × 旧cluster层'],['深度平衡','原主SMD：log-depth 0.1398；nFeature 0.0936'],['敏感性','深度、参照重抽样、参照比例、逐单位/群剔除']],'主结果沿用B1 v1，TR1作为匹配限制与稳定性补充',[S.b1],'六个失衡层涉及17/126。25个多候选层19个通过预定平衡线。保留残余不平衡，TR1未替代v1。',{widths:[1.3,4.5],font:29});
fig(d1,'局部匹配参照下的程序差异',figBase+'atlas_CD8_B1_function01_effect_size_unit_consistency.png','GZMK过渡、细胞毒、NK相关及竞争谱系程序相对较低',[S.b1],'这里的参照是同来源、同工作单位、同旧群的局部CD8。四个方向在50/50参照重抽样等规定敏感性保持。统计对象不是独立供者身份验证。','126候选对630参照；固定四项非定义性程序');
fig(d1,'GSE314596的蛋白组合背景',figBase+'atlas_CD8_target01_ADT_working_class.png','CD45RA/RO、CCR7及checkpoint等提供working-class级描述',[S.target,S.rule],'本图比较working class，并非127条码集合的直接独立蛋白验证。原图保留映射分母和缺失；研究结论为激活/记忆相关背景，身份等级保持候选。','蛋白对应范围和分母按原图逐组呈现');
tab(d1,'127候选的ICM/NICM历史样本探索',[['读出（10月10日P17范围）','ICM','NICM'],['工作样本','8','9'],['候选 / CD8','31 / 2,930','45 / 5,930'],['样本等权平均比例','0.7829%','0.8954%'],['样本比例中位数','0.5399%','0.5997%'],['ICM−NICM均值差','−0.1126个百分点','逐样本剔除：−0.3841至+0.1978']],'样本范围与权重选择影响组间方向',[S.oldclinical,S.atlas],'本页保留当时工作样本描述估计，不赋新患者级P值。后续作者26Label桥为ICM12/NICM9/Donor5，不能无重算就替换本历史P17分母。ICM/NICM均为心肌病背景。',{widths:[2.2,2,2.5],font:27});
txt(d1,'这条路线获得的结果',['五来源图谱：16,323个CD8，来源与处理流程可追溯','127候选：多程序规则、条码、参照关系已固定','局部匹配比较：四项程序降低方向在预定检查中保留','研究定位：候选相关转录描述；临床联系继续作为探索问题'],[S.target,S.b1,S.oldclinical],'这份关注原127。后续冠脉A/B规则迁移、IFN、ADT及TCR使用不同对象，另见分支索引；不是127的一串验证。');
appendix(d1);
tab(d1,'附录：各来源QC记录',qcf,'原始处理范围及现有修复记录',[S.atlas],qcNote,{font:27,widths:[1.2,2.5,2]});
for(let i=0;i<12;i+=3){const rs=dict.filter(r=>r.record_type==='program_rule').slice(i,i+3);tab(d1,`附录：完整程序与阈值 ${i/3+1}/4`,[['程序','基因','条件'],...rs.map(r=>[r.program,r.available_markers.replaceAll(';',' '),r.threshold_or_rule])],'score沿用原程序；hits表示已测得的marker数',[S.rule],'原规则照录，具体来源和代码可由备注定位。CXCL13为未测得特征。',{font:23,widths:[1.7,3.2,2.6]});}
tab(d1,'附录：来源与深度分布',[['范围','原结果'],['候选来源','GSE314596 121/127（95.28%）；其他5+1'],['候选工作样本','27个sample_batch；3个研究来源'],['nFeature四分位','Q1 4；Q2 13；Q3 38；Q4 72'],['supporting来源','GSE314596 436/473（92.18%）'],['匹配限制','六个失衡层，17/126候选；候选集合保持原样']],'来源集中和深度梯度随结果一起报告',[S.target,S.b1],'这些分布说明数据支持范围；不把工作样本数当独立患者数。',{widths:[1.5,4.5]});
tab(d1,'附录：后续相关分支的对象索引',[['分支','实际对象','与本127的关系'],['冠脉迁移A/B','旧cluster6背景；A671/B215主比较','另一套候选规则'],['完整背景IFN','253903/246315/314596/196943的各自A/B','分别使用各自患者和背景'],['蛋白背景','GSE314596 TR_Tcm内8对98/345','蛋白门内的RNA比较'],['RNA+TCR','AZ-AT3：strict343，配对264；候选15/12','另一个单供者研究对象'],['现行群10','SNN群10共245','完整状态群；另册汇报']],'完整历史图表和方法继续保留在原汇报包',[S.atlas,ROOTNOTES],'索引用来防止把其他范围的成果套给127。TCR新版EM–terminal共享10的结果与旧C0–C3图不同，旧F06不用于新版共享证据。',{widths:[1.4,3,2.5],font:25});
d1.questions=[['127是不是独立的一群？','127分布在原NN分区的9群，是联合规则选出的候选集合。'],['marker从哪里来？','本项目预先整理的多程序规则，完整基因和数值条件在附录；逐项文献出处仍需与原记录对应。'],['为什么要同群匹配？','比较同样本、相近状态内候选的额外特征，减少来源和粗状态差异。'],['匹配充分吗？','大部分层可比，六个失衡层涉及17个候选；结论保留残余深度不平衡。'],['旧结果与群10是什么关系？','共享图谱基础，集合定义不同；最近群10的分析另册呈现。'],['与疾病有什么关系？','历史限定样本探索中，候选比例方向随样本范围变化，适合作为探索描述。']];

const d2=deck('02','颈动脉A/B候选的转录差异','同患者、同状态比较，以及另一批患者中的部分复现');
tab(d2,'数据与实际比较范围',[['层级','患者 / 细胞','用途'],['GSE253903入口','12患者；2,698 core CD8；7状态','独立颈动脉图谱'],['候选层','A90 + B222 = 312','来源内RNA模式'],['主功能比较','7患者；143候选 / 467参照','C1内患者配对'],['参照组成检查','6患者；136候选 / 237 U参照','同六人旧C+U为452'],['GSE246315外部','8患者；1,578候选 / 636参照','作者IL7R背景适配复现']],'分母随问题分别列出',[S.cd,S.de,S.u,S.rep],'GSE253903整项论文21人、子系列18标签与当前scRNA12患者不同。143只覆盖312一部分。外部采用新患者来源，原研究22人中的复用10人不进入这里。',{widths:[1.6,2.8,2.2]});
fig(d2,'2,698个CD8的七状态分区',figBase+'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_01a_core_partition_UMAP.png','PCA 1–30；SNN k=20；resolution=0.4',[S.cd],'原图proposed为制图时字段，后续已验收。入口core2698、extended4088含core；boundary617独立。C6共20细胞继续保留混合RNA标签。','主功能背景C1：IL7R/LTB记忆、Tcm及激活成分');
tab(d2,'五套RNA程序与marker',[['程序','完整基因'],['记忆相关（8）','TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'],['效应记忆（4）','GZMK CCL5 NKG7 GZMH'],['细胞毒（4）','PRF1 GZMB FGFBP2 GNLY'],['耗竭/激活相关（6）','PDCD1 TIGIT TOX ENTPD1 LAG3 HAVCR2'],['增殖（3）','MKI67 TOP2A STMN1']],'固定core内每基因z标准化，程序取等权均值',[S.cd],'使用原全基因LogNormalize data。core均值和SD固定后应用extended；这些mean-z与罗论文UCell是不同评分口径。',{widths:[1.5,4.6],font:30});
tab(d2,'A90与B222的实际筛选条件',[['条件','A：较强模式，90细胞','B：中间模式，222细胞'],['候选分数','≥同GSM Q75','≥同GSM Q50，排除A'],['八基因记忆程序','≥同GSM Q75','≥同GSM Q50'],['四个核心基因检出','≥3/4；含TCF7或LEF1','≥2/4；含TCF7或LEF1'],['细胞毒端','GZMB、FGFBP2各≤各自Q50','两基因mean-z≤Q50']],'候选分数 = mean-z(TCF7 LEF1 CCR7 IL7R) − mean-z(GZMB FGFBP2)',[S.cd],'Q50/Q75为同GSM core的linear/type7分位数，包含等号；检出为counts>0。C6固定HOLD。A/B是来源内相对模式，不是固定细胞配额或已认证身份。',{widths:[1.4,2.5,2.5],font:27});
fig(d2,'A/B候选的位置与来源',figBase+'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_04_candidate_layers.png','A90；B222；效应层C1,114；其余U1,252；C6 HOLD20',[S.cd,S.sym],'字母C为候选模式中的效应层，与编号C1/C6等cluster是不同字段。全部合计2698。','312个候选保持原名单');
fig(d2,'候选与参照的marker表达',figBase+'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_05_candidate_marker_dotplot.png','展示定义基因及既有补充marker',[S.cd],'定义基因用于确认规则呈现；新的转录比较以非定义性背景单列。点大小为检出比例，颜色为表达。');
tab(d2,'C1内七位患者的配对比较',[['患者','A+B候选','同C1参照'],['carotid_9','6','25'],['carotid_13','14','116'],['carotid_15','37','62'],['carotid_16','16','64'],['carotid_17','7','15'],['carotid_18','11','24'],['carotid_19','52','161'],['合计','143','467']],'每患者汇总原始计数；模型 ~ patient + candidate_status',[S.de],'14列pseudobulk对应7位患者。主覆盖候选≥5、参照≥10，至少6配对；C1本身为混合背景。其余169候选仍在原312集合。',{font:26,widths:[2,1.4,1.6]});
fig(d2,'患者内差异表达',figBase+'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_02_nondefinition_gene_effects_v1.png','853个非定义性可检验基因；33项FDR<0.05；19项达到效应量报告线',[S.de,S.u],'edgeR robust QL，TMM，患者配对。19=FDR<.05且绝对log2FC≥.5，4上15下，是33的报告子集。CCL4/KLF2/HOPX/GZMA示例及完整19附后。','报告线：BH FDR<0.05 且 |log2FC|≥0.5');
fig(d2,'患者方向与逐患者剔除',figBase+'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_03_patient_direction_and_LOO_v1.png','19/19报告基因在7次剔除分析中保留效应方向',[S.de],'逐患者描述中9/19为7/7同方向，18/19至少6/7，XCL1为5/7。LOO各次满足报告线数量3–22，方向稳定与显著性稳定分别说明。','深度范围敏感性131/467：19项同向，15项FDR<0.05');
fig(d2,'改用U参照后的差异幅度',figBase+'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_02_reference_effect_comparison_v1.png','同六患者：19项方向保留，18项效应减弱',[S.u],'136/237对照同六人136/452。CCL4−1.149 FDR.000378，RGS1−.976 FDR.00744均6/6方向。U不是纯naive或普通memory认证阴性；预定深度模型因仅5/6患者达覆盖而NA。','CCL4与RGS1在固定853基因家族中继续获得统计支持');
fig(d2,'另一批患者中的配对复现',figBase+'HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_01_fixed19_effects_v1a.png','8患者：17/19可评价基因同方向；效应幅度均减小',[S.rep],'12新增患者入口中8位满足配对。主1578/636；U7为1550/605。外部作者IL7R+背景是适配。XCL1/XCL2低表达NA。论文22人=12新+10复用，当前使用新增来源。','固定853家族：GZMA、CST7、HLA-DRB1、CCL4获得支持');
tab(d2,'四个重点基因的外部证据',[['基因','外部FDR','同方向患者','敏感性要点'],['GZMA','9.74×10⁻⁸','8/8','LOO与深度方向稳定'],['CST7','2.29×10⁻⁶','8/8','LOO与深度方向稳定'],['HLA-DRB1','0.0414','6/8','主分析统计支持'],['CCL4','0.0351','6/8','U参照FDR=0.166，方向保留']],'比较方向统一为候选减同患者参照',[S.rep],'17同向不是17显著。原上调4项外部方向保留但FDR均未达线；完整19保留附录。QC保留名单差异的既有核查范围保留为技术限制。',{widths:[1,1.4,1.4,3],font:29});
fig(d2,'固定853基因背景的通路解释',figBase+'HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01_01_primary_pathway_dotplot_v1.png','主分析Hallmark；Reactome与GO BP补充',[S.path],'本图为早期853背景版本。MYC NES1.8095 q.01708；IFNγNES−1.7571 q.04180；同队列深度q.08698。后续全背景/单D结果单独呈现，不能混作同一版本。','排序：sign(logFC) × sqrt(QLF)；集合覆盖10–300');
tab(d2,'临床比较：症状与候选比例',[['指标','有症状','无症状'],['患者数','6','6'],['等权平均A+B/core','8.80%','12.46%'],['有症状−无症状','−3.6547个百分点','95%区间 −12.9955 至 +5.6861'],['全枚举置换','342 / 924','P=0.3701']],'两组均为颈动脉斑块患者',[S.sym],'有症状定义术前6个月内卒中/TIA；无症状为无缺血事件史。27技术run对应12患者。比例是各患者等权均值，宽区间覆盖两种方向。',{widths:[2.3,2,2.5],font:28});
fig(d2,'逐患者候选比例与症状',figBase+'HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01_figure01_patient_proportions_v1.png','各患者比例范围1.26%–24.23%；患者间差异较大',[S.sym],'保留全部12患者。图内两组各6独立匿名患者；疾病背景为颈动脉斑块症状，不是健康对照。');
tab(d2,'临床比较：候选程序强弱',[['程序','有症状−无症状','原P','五轴BH q'],['记忆相关','+0.04722','0.76190','1.000'],['效应记忆','−0.08270','0.61905','1.000'],['细胞毒','0（中位数常数）','1.000','1.000'],['耗竭/激活相关','+0.00646','1.000','1.000'],['增殖','0（中位数常数）','1.000','1.000']],'≥5候选主分析：4对5患者；≥3敏感性：5对6患者',[S.symprog],'候选程序范围为全core A/B，不限C1。既有患者中位数为观察值。常数不代表所有细胞无表达；该摘要在本样本无区分度。',{widths:[1.8,2.4,1.4,1.4],font:28});
txt(d2,'这条路线获得的结果',['7位患者内：固定背景中观察到候选相关转录差异','改变参照：主要方向保留，多数效应减弱','外部8位患者：17项可评价报告基因同向，4项获统计支持','临床探索：比例差−3.65个百分点，区间较宽；程序比较q=1'],[S.de,S.u,S.rep,S.sym,S.symprog],'最强结果是转录关联及部分适配复现。普通记忆/naive竞争解释、状态迁移及深度仍限制特异性和临床外推。');
appendix(d2);
for(let i=0;i<pts.length;i+=6)tab(d2,`附录：12位患者覆盖 ${i/6+1}/2`,[['患者','症状','core','A','B','A+B'],...pts.slice(i,i+6).map(r=>[r.author_sample_id,r.symptom==='Symptomatic'?'有症状':'无症状',r.n_core,r.n_A,r.n_B,r.n_AB])],'同一患者的技术run合并为一个生物学单位',[S.sym],'来源表保留每行患者、GSM、症状定义和小分母标记。',{widths:[1.8,1.2,1,1,1,1],font:27});
const num=(x,n=3)=>x===''||x==='NA'||!Number.isFinite(Number(x))?'NA':Number(x).toFixed(n);
const pval=x=>x===''||x==='NA'||!Number.isFinite(Number(x))?'NA':Number(x)<.001?Number(x).toExponential(2):Number(x).toFixed(4);
for(let i=0;i<fixed19.length;i+=7)tab(d2,`附录：完整19基因效应 ${Math.floor(i/7)+1}/3`,[['基因','原log2FC','原FDR','外部log2FC','外部FDR'],...fixed19.slice(i,i+7).map(r=>[r.gene,num(r.original_logFC),pval(r.original_FDR),num(r.P8_logFC),pval(r.P8_FDR_fixed853)])],'完整保留已评价、敏感及低表达NA结果',[S.de,S.rep],'外部FDR基于固定853项家族，XCL1/XCL2低表达不可评价。全19从冻结表直接读取。',{widths:[1.3,1.4,1.4,1.6,1.5],font:27});
tab(d2,'附录：配对模型与过滤参数',[['步骤','实际设置'],['低表达过滤','filterByExpr：min.count=10；min.total.count=15；large.n=10；min.prop=0.7'],['模型','edgeR4.8.2 robust QL；TMM；~ patient_unit_id + candidate_status'],['检验家族','864拟合feature；排除11定义相关项；853非定义性BH'],['报告线','FDR<0.05且|log2FC|≥0.5；全33项FDR结果保留'],['敏感性','原7次LOO；深度131/467；U参照6患者；外部U7及深度']],'患者为配对单位，原始counts按患者和候选状态汇总',[S.de,S.u,S.rep],'过滤前定义基因25项，14项未过过滤。深度范围重叠不等于完全平衡。外部8患者使用其完整过滤拟合后再截取853。',{widths:[1.3,4.7],font:25});
tab(d2,'附录：通路版本与深度敏感性',[['版本 / 集合','主结果','深度检查'],['853背景 MYC V1','NES+1.8095；q0.01708','q0.01813'],['853背景 IFNγ','NES−1.7571；q0.04180','q0.08698'],['853背景 allograft / complement','q0.01752 / 0.04180','均q0.08698'],['后续完整背景单D','四队列γ200方向均负','仅253903保留队列内六集合BH支持']],'版本、可检验背景与校正家族分别注明',[S.path,S.atlas],'完整背景报告见原附录A06及图表导航T01。IFN RNA响应不等于IFNG分泌，通路共享成员仍是同RNA结果。',{widths:[2.5,2.5,2.5],font:24});
fig(d2,'附录：完整背景IFN的后续检查','results/HUMAN_CD8_STATE_DEPTH_01_v1/figures/DEPTH_SIX_SETS.png','既有四队列结果；每队列固定六项集合BH',[S.atlas],'这是A/B路线的后续RNA响应检查，各队列定义和背景分别适配；不是新一轮本次计算，也不能移植到冠脉127或群10。','单D深度敏感性；缺覆盖保留NA');
d2.questions=[['A和B是什么意思？','较严格与较宽的来源内记忆相关RNA模式，两层互斥，共312个细胞。'],['为什么差异比较只用143？','只有C1内7位患者具备固定候选和同状态参照覆盖；其余候选仍保留。'],['为什么用患者配对？','让同一患者的候选与参照相比较，患者是独立统计单位。'],['19还是33个基因？','33项FDR<.05，其中19项同时达到绝对log2FC≥.5报告线。'],['外部是否完整复制？','17项可评方向一致，4项获固定家族统计支持；效应均减弱，IL7R背景是适配。'],['16个CEA7细胞/QC问题？','作者注释与最终QC版本对应按已有核查限制保留；本轮不改变计数、名单或已验收结果。'],['能解释为临床作用吗？','目前主要支持患者内转录关联，症状比较估计较不精确。']];

const d3=deck('03','按罗论文开展的群10状态研究','全部15群注释、固定参照比较与功能解释');
tab(d3,'罗论文与本研究的方法对应',[['环节','罗论文','本研究实施'],['数据与图谱','小鼠及人公共数据；HVG2,000；Harmony','已有五来源CD8；HVG3,000；现行SNN15'],['状态注释','naive / Tcf7hi记忆伴效应 / Tcf7lo细胞毒','原文marker对照全部15群'],['程序评分','表2.10四套UCell','人源符号；4/6/7/23基因'],['功能比较','目标对其他CD8；FindMarkers；GO/KEGG','GSE314596群10对固定参照；DE及GO/KEGG'],['分组与验证','ND/HFD及公共数据','ICM/NICM背景；颈动脉部分状态支持']],'主模板：罗仁飞2025年学位论文；人源数据实施适用步骤',[S.method,S.ft,S.kegg],'未报告的聚类、UCell、DE阈值均记本研究实现。复现方法逻辑而非保证原文阳性；原文还有轨迹和湿实验。本轮这些没有启动。',{widths:[1.2,2.8,3],font:25});
fig(d3,'五来源CD8现行15群',old[5].image,'16,323个CD8；群10共245个细胞',[S.atlas,S.luo],'本页是现行SNN15，原坐标与名单沿用，Luo marker没有生成这套聚类。历史NN11另存。','LogNormalize；HVG3,000；Harmony1–30；SNN k20 / resolution0.6');
fig(d3,'原文marker对照全部15群',old[6].image,'TCF7、SELL、CCR7、IL7R与CD44、NKG7、GZMK、GZMB共同定位状态',[S.luo,S.method],'点大小为检出比例，颜色为平均表达。先看全部15群再确定固定角色。正向描述状态，独特身份留待进一步证据。');
tab(d3,'四套UCell与完整marker',[['程序','人源基因','数量'],['记忆相关','TCF7 SELL IL7R CCR7','4'],['细胞毒（原文组合）','PRF1 GZMB GZMK TIGIT IFNG NKG7','6'],['耗竭相关','HAVCR2 LAG3 PDCD1 CTLA4 TIGIT CD160 TOX','7'],['增殖','AURKA BUB1 CCNB1 CCND1 CCNE1 DEK E2F1 FEN1\nFOXM1 H2AFZ HMGB2 MCM2 MCM3 MCM4 MCM5 MCM6\nMKI67 MYBL2 PCNA PLK1 TOP2A TYMS ZWINT','23']],'UCell2.14.0；13,777基因背景；maxRank=1,500；ties=average',[S.luo,S.method],'程序来自表2.10，原文称stem-related/干性，本汇报按记忆相关解释。TIGIT两程序重复保持原表。各程序范围内比较，分数不直接互比实际功能强度。',{widths:[1.5,5.3,.6],font:25});
fig(d3,'四套程序的全群分布','results/figures/HUMAN_CD8_LUO_STATE_ANNOTATION_REPLICATION_01/02_four_UCell_distributions.png','群6记忆程序突出；群8偏细胞毒；群9偏增殖',[S.luo],'此页为新补原文四程序，后续旧分数供者比较另标，不能混为相同数值尺度。');
tab(d3,'群10与固定参照',old[7].rows,'群10：记忆相关表达伴效应与激活',[S.luo],old[7].notes,{widths:[.8,1.1,2.9,2.4],font:27});
tab(d3,'群级marker检出与记忆程序',[['群','TCF7%','IL7R%','GZMK%','GZMB%','记忆UCell'],...['6','10','3','0','8'].map(k=>{const r=states.find(x=>x.working_cluster==='SNN_WORK_'+k);return[k,num(r.TCF7_pct,1),num(r.IL7R_pct,1),num(r.GZMK_pct,1),num(r.GZMB_pct,1),num(r.stem_related_UCell,4)];})],'同一程序内对照各群；检出定义为RNA counts>0',[S.luo],'全五来源的群描述，与同供者旧百分位程序检验不同。群6CD44889/1292，所以状态名为naive/Tcm相关。',{widths:[.7,1.1,1.1,1.1,1.1,1.5],font:29});
tab(d3,'同细胞中的记忆、效应和HLA-II',old[8].rows,'TCF7 + IL7R + GZMK + HLA-DRB1共同检出',[S.joint],old[8].notes,{widths:[2,1.6,2.3],font:32});
fig(d3,'同供者内的固定程序比较',old[9].image,'群10−群6：记忆−0.0694；GZMK效应+0.3021；细胞毒+0.1125',[S.within],old[9].notes,'≥5主分析14供者；三项均14/14同向，Holm P=0.009873');
fig(d3,'深度可比范围内的记忆差异',old[10].image,'群10−群3：6供者，中位差+0.0151，P=0.2945',[S.depth],old[10].notes,'对群3方向较弱但保留；对群0受参照与样本范围影响');
fig(d3,'群10相对其他CD8的差异基因',old[11].image,'240对13,090细胞；4,538可检验基因；155上调、49下调',[S.func,S.ft],old[11].notes,'Wilcoxon；Bonferroni P<0.05；|log2FC|≥0.25');
fig(d3,'GO：HLA-II与翻译相关转录背景',old[12].image,'HLA相关条目命中8基因；胞质翻译命中21基因',[S.func,S.joint],'GO0019886 BH5.38e−6；GO0002181 BH4.75e−5；下调cell killing7基因BH.0247。相对全rest的killing降低与相对群6cytotoxic升高是不同参照。原图KEGG not evaluated是当时制图状态，当前下一页已补。','GO BP/CC/MF分别按方向校正；原图为先前制图版本');
fig(d3,'KEGG：免疫、黏附与核糖体注释','results/figures/HUMAN_CD8_LUO_KEGG_RESUME_20261022/01_KEGG_context.png','上调203项检验、24项BH<0.05；下调117项、0项',[S.kegg],'KEGG官方人源hsa，10月22获取/10月21最后更新。背景2343Entrez；96up30down映射。GO/KEGG共享RNA不是独立验证。疾病名称条目主要HLA共享，不表示相应疾病关联。','原155上/49下延续；ORA minGS10 / maxGS500');
fig(d3,'颈动脉中的部分组合状态支持',old[13].image,'C3效应与HLA-II较高；记忆关系随参照变化',[S.cross],old[13].notes,'C3共303；200来自carotid_6；组合54细胞涉及8/9有C3患者');
tab(d3,'群10与疾病背景的既有比较',old[14].rows,'GZMK差距方向在预定敏感性中保留，P=0.230',[S.clinical,S.joint],old[14].notes,{widths:[2.6,1.5,1.5,1.5,.8],font:26});
txt(d3,'群10研究的当前结论',['状态：TCF7相关记忆表达伴GZMK效应和HLA-II','同供者：相对群6区别较稳定，相对群0/3差异较弱','功能注释：HLA相关免疫、黏附及核糖体转录背景','跨研究：颈动脉提供部分状态支持；临床比较仍属探索'],[S.luo,S.within,S.depth,S.kegg,S.cross,S.clinical],'当前表述是可研究的转录状态，不把它称confirmed Tpex、新独特细胞类型或实测功能。sample37、深度和参照限制保留。');
txt(d3,'向老师讨论的下一步',['是否以“记忆伴激活和效应”的CD8状态为主要对象？','下一步优先回答状态区别，还是明确一种疾病情境？','前期患者内差异与当前群10研究，如何安排主次？'],[S.method],'当前交付为既有成果整理，下一步问题尚待老师/用户决定，未启动任何新科学分析。');
appendix(d3);
tab(d3,'附录：来源、同供者门槛与深度',[['项目','实际范围'],['群10来源','245总数；240 GSE314596；其余来源1/2/2'],['sample37','107/240主来源细胞；四基因共检出46/81'],['同供者程序主分析','每供者两组各≥5；对群6共14位'],['宽松敏感性','两组各≥3；对群6共18位；逐供者剔除'],['深度共同范围10对3','6供者；109/255细胞；4正2负；≥3为9供者'],['深度共同范围10对0','3供者；22/157细胞；中位差−0.018484']],'原有细胞和sample37均保留',[S.luo,S.within,S.depth],'共同范围仍有残余深度差异；六位10对3群10总计数中位数仍较高。临床背景和对应性继承各原任务。',{widths:[2.1,4.7],font:26});
tab(d3,'附录：固定DE比较与阈值',[['比较','目标 / 参照细胞','固定方法'],['10对rest','240 / 13,090','Seurat FindMarkers；RNA data'],['10对6','240 / 1,233','wilcox；min.pct=0.1；logfc.threshold=0'],['10对0+3','240 / 4,051','pseudocount=1；base=2；全部细胞'],['10对8','240 / 401','报告：Bonferroni P<0.05；|log2FC|≥0.25'],['GO/KEGG','仅主10对rest上下调','实际可检验映射基因背景；每方向/库BH']],'细胞级状态DE与供者级程序检验分别报告',[S.ft,S.func,S.kegg],'这些具体参数为本研究执行前固定；原文没有报告的参数不归给作者。DE无深度协变量；不能将供者程序LOO替代新DE的稳健性。',{widths:[1.2,1.8,4.6],font:25});
for(let i=0;i<15;i+=5){const rs=[...states].sort((a,b)=>Number(a.working_cluster.split('_').at(-1))-Number(b.working_cluster.split('_').at(-1))).slice(i,i+5);tab(d3,`附录：全部15群四程序 ${i/5+1}/3`,[['群','细胞数','记忆UCell','细胞毒','耗竭','增殖'],...rs.map(r=>[r.working_cluster.split('_').at(-1),r.cells,num(r.stem_related_UCell,4),num(r.cytotoxic_UCell,4),num(r.exhaustion_UCell,4),num(r.proliferation_UCell,4)])],'原文四程序，同一程序内比较；完整细胞保持固定',[S.luo],'数据直接读取冻结state_evidence_summary.csv，未重算分数。',{widths:[.7,1.1,1.4,1.4,1.4,1.4],font:28});}
tab(d3,'附录：KEGG重点条目与命中',[['条目','命中数','BH调整P','主要解释'],['Hematopoietic cell lineage','12','4.04×10⁻⁸','CD5/CD7/IL7R及HLA成员'],['Cell adhesion molecules','11','8.90×10⁻⁶','HLA、ICAM2、SELL、TIGIT'],['Ribosome','19','7.72×10⁻⁵','核糖体成员'],['Antigen processing/presentation','9','3.31×10⁻⁴','CD74、HLA-C及HLA-II']],'官方人源hsa；固定背景2,343 Entrez',[S.kegg],'条目名称是已有基因集注释，命中重叠。Hematopoietic cell lineage不等于血液干细胞身份，抗原处理也不是CD8实测呈递功能。',{widths:[3.4,1,1.5,3.2],font:24});
d3.questions=[['群10怎么来的？','群10来自已有SNN15分区；罗论文marker用于解释全部群并选择研究状态。'],['按罗论文改了什么？','补齐原文marker及四套UCell，确定固定参照，再完成DE/GO/KEGG。'],['为什么选群10而非群6？','群10同时有记忆相关、效应与HLA-II，群6更偏naive/Tcm相关基准。'],['245还是240？','245是全图谱群10，240是主要来源GSE314596内用于功能比较的细胞。'],['为什么sample37保留？','原成员固定，现有证据支持保留；其107/240贡献如实展示。'],['群10是否独特Tpex？','当前采用记忆伴效应和激活的转录状态描述，普通效应记忆竞争解释仍在。'],['功能有多强？','GO/KEGG是RNA基因集注释，实际自我更新、分化或因果功能需要直接证据。'],['临床做了什么？','已做ICM/NICM比例、HLA-II和GZMK状态差距，当前统计支持仍有限。']];

// Each deck retains source-bound notes and an editable question appendix.
for(const d of decks){for(let i=0;i<d.questions.length;i+=3)tab(d,`附录：老师追问 ${Math.floor(i/3)+1}`, [['问题','简答'],...d.questions.slice(i,i+3)],'详细出处见本页备注与配套讲稿',[ROOTNOTES,...Object.values(S).filter(p=>d.id==='01'?p===S.target||p===S.b1:d.id==='02'?p===S.de||p===S.rep:p===S.luo||p===S.ft)],'保留科学解释的必要限制，避免把描述性RNA状态写成功能确证。',{widths:[1.8,5],font:26});}

// Presentation-only refinements after the first full PowerPoint render.
// Source figures and all scientific result files stay unchanged.
d1.slides[1].values=d1.slides[1].values.map(r=>r.map(v=>String(v).replace('两个混池，不能拆成7个表达重复','2个混池，来自7位患者').replace('只纳入CA，排除AO/PA','冠状动脉CA部分').replace('患者桥未闭合','患者对应仍待补齐')));
d1.slides[7].values[3][1]='630个唯一参照细胞；每候选1:5';
d1.slides[10].take='平均差−0.11个百分点；剔除一个样本后，差值可转为正向';
d1.slides[10].sub='现有估计随样本范围变化，临床关联保持探索性解释';
d2.slides[7].sources.push('reports/tasks/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_executor_task_v1.md');
d2.slides[7].sub='覆盖线：同患者候选≥5、参照≥10、合格患者≥6';
d2.slides[14].take='差值区间−13.00至+5.69个百分点，横跨0；P=0.370';
d2.slides[14].sub='两组均为斑块患者；比较的是有症状与无症状背景';
d2.slides[16].sub='每项校正q=1；小患者数和低检出限制了组间区分';
d3.slides[6].values=d3.slides[6].values.map(r=>r.map(v=>String(v).replace('不并入群10','独立补充描述').replace('naive/Tcm相关，非纯naive','naive/Tcm相关混合背景')));
d3.slides[8].sub='群10共检出81/240，涉及15个工作样本；sample37贡献46/81';
d3.slides[15].take='比例差仅−0.0048个百分点；GZMK差距6对6人，P=0.230';
d3.slides[15].sub='群6参照及测序深度影响差距大小，现有证据支持探索性线索';
const goFull={...d3.slides[12],title:'附录：GO原始完整图',take:'既有六面板原图；主讲第13页列重点条目',sub:'图中的KEGG未评价为当时记录，现行补充见第14页'};
const keggFull={...d3.slides[13],title:'附录：KEGG原始完整图',take:'原图呈现上下调各前10项；主讲第14页列解释重点',sub:'上调24项BH<0.05；下调0项；原始结果完整保留'};
d3.slides[12]={kind:'table',title:'GO：HLA-II与翻译相关转录背景',values:[['方向 / 生物学过程','命中基因','BH调整P','简要解释'],['上调：MHC-II相关抗原呈递','8','5.38×10⁻⁶','HLA-II相关转录组合'],['上调：胞质翻译','21','4.75×10⁻⁵','核糖体及翻译相关成员'],['下调：cell killing','7','0.0247','相对其余CD8的杀伤相关表达']],take:'新增信息：差异基因集中于免疫及翻译相关注释',sub:'同一RNA结果的功能解释；来源集中与深度影响随结果保留',sources:[S.func],notes:goFull.notes,widths:[2.5,1,1.5,2.5],font:27};
d3.slides[13]={...d3.slides[23],title:'KEGG：免疫、黏附与核糖体注释',take:'上调203项检验、24项BH<0.05；下调117项、0项',sub:'背景2,343 Entrez；minGS10 / maxGS500；上下调分别BH'};
d3.slides[23]=keggFull;
d3.slides.splice(24,0,goFull);
const spoken={
'01':[
'这一份讲最早做的冠脉为主的五来源图谱，以及其中127个候选。先讲怎么找到，再讲和参照有什么区别，最后看临床探索。',
'五个来源合起来有16,323个CD8，大部分来自GSE314596。这里逐项列了组织和供者信息，所以我们能分清细胞多和独立患者多是两回事。',
'我们先整理各来源数据、做质量和谱系检查，再标准化、整合和分群。127用的是历史11群背景；后来15群保存在另一版本中，两套编号各有用途。',
'这是全部T细胞的地图。我们结合T细胞骨架、CD8A和CD8B及群的整体表达，保留16,323个CD8，作为后续研究基础。',
'早期筛选同时看三条线：T/CD8身份、记忆相关表达，以及激活或耗竭背景。表里是当时真实使用的基因和分数门槛，属于项目的探索规则。',
'按这套规则最后保留127个候选，另外473个支持性细胞单列。127散在多个旧群里，其中121个来自最大来源，所以它是跨群选出的集合。',
'我们把候选和普通记忆、过渡效应、细胞毒等参照放在一起看。不同参照有不同的程序组合，这一步说明候选处在怎样的表达背景。',
'为了比较额外差异，我们让每个候选在同来源、同工作样本、同旧群找五个参照。126个候选找到630个参照；一例单独保留。',
'相对这些局部参照，四项程序的方向较低，而且在预定的换参照检查中保留。这个结果回答的是同一背景下的表达区别。',
'已有蛋白数据提供了记忆和激活的组合背景。这张图按当时的工作类别展示，精确对应范围和名单关系在备注里。',
'我们也看过心肌病背景。候选平均比例是0.78%对0.90%，相差约0.11个百分点；拿掉不同样本时，差值有时变正，说明临床结果受样本组成影响。',
'这条早期路线留下了完整图谱、127个固定候选和局部参照比较。主要成果是可追溯的转录差异，临床联系目前还是探索结果。'],
'02':[
'这一份单独讲颈动脉。核心问题是记忆相关候选和同一患者的相近状态细胞有什么差异，以及另一批患者中能看到多少相同方向。',
'起点是12位患者、2,698个CD8。A90加B222共312个候选；主要差异分析使用其中C1内7位患者的143个，与467个参照配对。',
'这是原来的七状态地图。后面的主分析固定在C1这个含记忆、Tcm和激活成分的背景里，让比较对象尽量接近。',
'这里是五套程序和完整marker。每套都看多个基因，包括记忆、效应、细胞毒、耗竭相关和增殖，分数沿用原结果。',
'A要求记忆组合更突出，B相对宽一些。分位数在同来源内确定，既看分数，也看多个核心基因检出，并结合细胞毒端表达。',
'最后得到A90、B222，共312个。图里同时显示它们在哪些群、来自哪些样本。其余效应层和U层也都保留作描述或参照。',
'这张点图展示候选及参照的表达组合。TCF7、LEF1、CCR7、IL7R是定义的一部分；它们能说明规则选中了怎样的RNA模式。',
'正式表达比较的单位是患者。每位患者分别把候选和同C1参照的原始计数汇总，再用患者内配对模型比较。表中7人合计143对467。',
'排除定义相关基因后，可检验853项。33项达到FDR小于0.05，其中19项同时达到预先设定的变化幅度线，主要是4项升高、15项降低。',
'我们检查了是不是某一位患者撑起结果。19项在7次逐患者剔除中都保留总体方向，但每位患者的具体幅度有所不同。',
'接着把参照换成同患者的U层。19项方向保留，18项幅度减弱，CCL4和RGS1仍有统计支持。这说明参照组成解释了差异的一部分。',
'在另一批8位患者中，17个可评价基因方向一致，变化幅度整体减小。四项通过固定家族的统计检验，属于部分跨队列复现。',
'GZMA和CST7在8位患者中都同向；HLA-DRB1和CCL4是6位同向。CCL4换U参照后FDR升到0.166，所以我们把不同稳定程度分别展示。',
'已有通路结果把这些RNA差异归纳为若干程序。这里列固定853背景的结果，完整背景和深度检查放在附录，方便区分版本。',
'临床比较是6位有症状和6位无症状斑块患者。候选比例平均8.80%对12.46%，差约3.65个百分点；区间从负13到正5.69，跨过零，现阶段估计仍不精确。',
'看每个人会更直观：比例从1.26%到24.23%，同组患者之间也差很多。因此两组平均值的差异还不足以形成明确的症状关联。',
'我们还比较了候选的程序强弱。主分析只有4对5位患者，五项校正值都是1，细胞毒和增殖的中位数还存在低检出造成的常数，组间区分能力有限。',
'这条路线最稳的成果是患者内的转录差异，以及独立队列中的部分方向复现。临床方面有可报告的估计，但症状关联仍然需要更多证据。'],
'03':[
'这一份是最近按老师指定的罗论文开展的研究。重点是先看全部CD8状态，再确定值得深入的状态和参照，最后解释功能及临床背景。',
'我们复用了原图谱，把罗论文的marker和四套程序补齐，再沿用目标对参照、差异基因、GO和KEGG的思路。物种和分组不同的部分按人源数据适配。',
'这是已经保存的15群地图，全部16,323个CD8。罗论文的marker用于解释这些群的特点；群10共有245个，其中240个来自主要来源。',
'我们用同一套marker看完所有群。群6更偏naive/Tcm相关，群8偏强细胞毒，群10同时保留记忆相关表达并有GZMK等效应信号。',
'这里把四套程序的全部基因列出来，老师问marker就看这一页。UCell按单细胞内基因排序打分，每套程序的组成都固定。',
'程序分布支持前面的注释：群6记忆分数突出，群8偏细胞毒，群9偏增殖。群10位于记忆与效应特征共同存在的范围。',
'确定群10作重点后，我们固定三个参照方向：群6是naive/Tcm相关基准，群0和3是相近效应记忆，群8是强细胞毒端。',
'具体看检出率，群10的TCF7约42%，IL7R约91%，GZMK约98%。这些数字让我们直接说明它兼有怎样的表达，而不只是给一个名字。',
'这些特征也能在同一细胞里出现：群10有81个细胞共同检出TCF7、IL7R、GZMK和HLA-DRB1，涉及15个工作样本，其中46个来自sample37。',
'同一供者内比较时，群10相对群6记忆程序较低，效应和细胞毒程序较高，14位供者方向一致。相对群0和3，差异就弱一些。',
'让测序深度尽量可比后，群10相对群3的记忆差值从约0.043减到0.015，6人中4正2负，P为0.295。这支持较弱的方向线索。',
'我们按照罗论文的逻辑进一步看差异基因。主来源中240个群10对13,090个其他CD8，得到155个上调和49个下调基因。',
'GO把这些差异归纳成HLA-II相关免疫和翻译相关背景。这里列出命中基因数和校正值，表示RNA功能注释；原图保留在附录。',
'KEGG也已补齐。上调集合中24项通过校正，主要涉及免疫、黏附和核糖体相关条目；下调集合的校正支持较弱。',
'在颈动脉现有状态中，可以看到部分相似的效应与HLA-II组合。记忆差异会随参照变化，C3来源也较集中，因此称为部分跨研究支持。',
'临床上，群10比例的两组中位数都约1.32%，几乎重叠。GZMK差距是0.288对0.338，6对6人、P为0.230，现有结果是稳定方向线索而非明确关联。',
'综合起来，群10可以描述为记忆相关表达伴效应与激活的状态。同供者比较把它和群6区分得较清楚，功能注释补充了免疫和翻译背景。',
'想请老师指导的是：是否以这个组合状态作为下一阶段重点，以及优先深入状态差异还是聚焦一种疾病情境。之前的候选成果保留，分别汇报。']};
for(const d of decks)for(const [i,s]of d.slides.entries())if(spoken[d.id][i])s.simple=spoken[d.id][i];
const FONT='Microsoft YaHei';
function text(s,t,x,y,w,h,size=30,color='#203C4D',bold=false){let a=s.shapes.add({geometry:'textbox',position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});a.text=t;a.text.style={typeface:FONT,fontSize:size,color,bold,wrap:'square',autoFit:'none',verticalAlignment:'top',insets:0};return a;}
function grid(s,d){let vals=d.values,w=1472,h=Math.min(590,vals.length*85+50),ws=d.widths||Array(vals[0].length).fill(1);const t=s.tables.add({rows:vals.length,columns:vals[0].length,left:64,top:157,width:w,height:h,values:vals,columnWidths:ws.map(a=>w*a/ws.reduce((x,y)=>x+y,0))});t.borders.assign({fill:'#D8E0E4',width:1});for(let r=0;r<vals.length;r++)for(let c=0;c<vals[0].length;c++){let a=t.getCell(r,c);a.fill=r===0?'#1E485C':r%2?'#F0F5F6':'#FFFFFF';a.text.style={typeface:FONT,fontSize:d.font||28,color:r===0?'#FFFFFF':'#203C4D',bold:r===0,wrap:'square',autoFit:'none',verticalAlignment:'middle',insets:12};}}
async function picture(s,p,deckId,n){const b=await read(p),m=await sharp(b).metadata(),scale=Math.min(1472/m.width,575/m.height),w=m.width*scale,h=m.height*scale;s.images.add({blob:b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength),contentType:'image/png',fit:'contain',position:{left:64+(1472-w)/2,top:148+(575-h)/2,width:w,height:h},alt:path.basename(p)+'；原图'});images.push({deck:deckId,page:n,path:abs(p),sha256:used.get(abs(p)).sha256});}
const {finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const esc=t=>t.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
const chosen=process.argv[2];
for(const d of decks.filter(d=>!chosen||d.id===chosen)){
 const pres=Presentation.create({slideSize:{width:1600,height:900}}),tableOwners=[];
 let guide=`# ${d.title}\n\n主讲${d.mainCount}页，其后为方法、完整数据与追问附录。\n\n`;
 for(const [i,a]of d.slides.entries()){
  for(const p of a.sources)await read(p);
  const s=pres.slides.add();s.background.fill='#FFFFFF';s.hidden=i>=d.mainCount;
  text(s,a.title,64,43,1472,92,a.title.length>33?40:44,'#123447',true);
  text(s,`${d.id}  ${i>=d.mainCount?'附录':'主讲'}  ·  2026-10-22`,64,856,1200,24,18,'#687D89');text(s,String(i+1),1478,856,60,24,18,'#687D89');
  if(a.kind==='cover'){a.lines.forEach((v,j)=>text(s,v,76,230+j*150,1420,112,j===0?45:32,j===0?'#17676A':'#203C4D',j===0));}
  else if(a.kind==='table'){grid(s,a);tableOwners.push(i+1);}
  else if(a.kind==='figure')await picture(s,a.image,d.id,i+1);
  else a.lines.forEach((v,j)=>text(s,v,76,195+j*135,1440,110,35,j===0?'#17676A':'#203C4D',j===0));
  if(a.take)text(s,a.take,76,760,1440,60,27,'#17676A',true);
  if(a.sub)text(s,a.sub,76,822,1440,27,21,'#526E7C');
  const say=a.simple||a.notes||a.take||a.lines?.join('。')||'按表中数据逐项说明。';
  const src=[...a.sources,...(a.image?[a.image]:[])].map(abs);
  s.speakerNotes.text=`第${i+1}页 ${a.title}\n\n口头讲解\n${say}\n\n方法与追问细节\n${a.notes||''}\n\n关键数据\n${a.values?.map(r=>r.join(' | ')).join('\n')||a.lines?.join('\n')||a.take||''}\n${a.sub||''}\n\n来源\n${src.join('\n')}\n\n证据状态：已有结果的汇报整理；本次没有新增科学计算。`;
  guide+=`## 第${i+1}页 ${a.title}${i>=d.mainCount?'（附录）':''}\n\n${say}\n\n${a.take||''}\n\n`;
  if(a.values)guide+=a.values.map((r,j)=>'|'+r.join('|')+'|'+(j===0?'\n|'+r.map(()=>'---').join('|')+'|':'')).join('\n')+'\n\n';
  if(a.image)guide+=`原图：${abs(a.image)}\n\n`;
  guide+=`来源：\n${src.map(p=>'- '+p).join('\n')}\n\n`;
 }
 const name=`${d.id}_${d.title.replace(/[\\/:*?"<>|]/g,'＋')}_正式版`,build=WORK+'/'+d.id+'/final';await fs.mkdir(build,{recursive:true});
 const candidate=build+'/candidate.pptx',final=OUT+'/'+name+'.pptx';
 await(await PresentationFile.exportPptx(pres)).save(candidate);console.log('DRAFT '+d.id+' '+d.slides.length);
 await finalizePresentation({explicitTotalSlideCount:d.slides.length,workspaceDir:DIR,candidatePath:candidate,finalPath:final,pythonExecutable:PY,integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',layoutArgs:['--expected-slide-size-emu','15240000,8572500','--validate-bullet-geometry','--validate-heading-fit',...tableOwners.flatMap(n=>['--require-native-table-slide',String(n)])],requiredNativeTableOwnerSlides:tableOwners,fontPolicy:{basis:'design',families:[FONT]},verifyArtifactToolImport:true,receiptPath:build+'/finalizer_receipt.json'});
 await fs.writeFile(OUT+'/'+name+'_逐页讲稿.md',guide);
 await fs.writeFile(OUT+'/'+name+'_逐页讲稿.html',`<!doctype html><meta charset="utf-8"><title>${d.title}</title><style>body{font:18px/1.8 'Microsoft YaHei',sans-serif;max-width:1100px;margin:35px auto;padding:0 25px;color:#203c4d}pre{white-space:pre-wrap;font:inherit}h1{font-size:30px}</style><h1>${d.title}</h1><pre>${esc(guide)}</pre>`);
 await fs.writeFile(build+'/slides.json',JSON.stringify(d,null,2));console.log('FINAL '+final);
}
await fs.writeFile(WORK+'/source_hashes.json',JSON.stringify([...used.values()],null,2));await fs.writeFile(WORK+'/figure_sources.json',JSON.stringify(images,null,2));
await fs.writeFile(WORK+'/deck_outline.json',JSON.stringify(decks.map(d=>({id:d.id,title:d.title,main:d.mainCount,total:d.slides.length})),null,2));
let mismatch=[];for(const x of used.values()){const b=await fs.readFile(x.path);if(crypto.createHash('sha256').update(b).digest('hex')!==x.sha256)mismatch.push(x.path);}if(mismatch.length)throw Error('Source changed '+mismatch.join(','));
console.log('SOURCES_UNCHANGED '+used.size);
