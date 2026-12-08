import fs from 'node:fs/promises';
import {pathToFileURL} from 'node:url';
import {FileBlob,PresentationFile} from '@oai/artifact-tool';
const ROOT='C:/Users/CYZ20/Documents/单细胞测序',BASE=ROOT+'/reports/CD127前置与空间参考映射_20261207_v1',BUILD=BASE+'/build';
const INPUT=ROOT+'/reports/C2主线汇报与定义对齐_20261205_v1/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx';
const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1130.10127/skills/presentations';
const RUNTIME='C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1130-87-0_26.1130.87.0_x64__3k8sg7r9htsxt/dependencies';
const {makeSpeakerNotesParagraphs,finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
const C=JSON.parse(await fs.readFile(BUILD+'/clinical_evidence.json','utf8')),S=JSON.parse(await fs.readFile(BUILD+'/spatial_evidence.json','utf8'));
const E=JSON.parse(await fs.readFile(ROOT+'/results/tables/C2_MAINLINE_20261205_v1/verified_evidence.json','utf8'));
const p=await PresentationFile.importPptx(await FileBlob.load(INPUT));
const snap=(await p.inspect({select:'$.slides[*]',include:['id','index','elements.id','elements.kind','elements.text','elements.position']})).records;
const slides=p.slides.items.slice();
const F='Microsoft YaHei',D='#111827',B='#1B3B6F',G='#16866F',R='#C44147',M='#64748B';const num=x=>Number(x.toFixed(6));
function text(sl,t,x,y,w,h,pt=16,color=D,bold=false,name='Text'){
 const s=sl.shapes.add({geometry:'textbox',name,position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});s.text=t;s.text.style={typeface:F,fontSize:`${pt}pt`,color,bold,verticalAlignment:'top',insets:0};return s;
}
function line(sl,x,y,w){sl.shapes.add({geometry:'rect',name:'Rule',position:{left:x,top:y,width:w,height:1.2},fill:'#CBD5E1',line:{fill:'none',width:0}})}
function header(sl,title,tag=''){text(sl,title,53,22,1030,43,18,D,true,'Title');if(tag)text(sl,tag,1050,28,178,30,9,M,false,'Tag');line(sl,53,70,1174)}
function bottom(sl,t,src){line(sl,53,573,1174);text(sl,t,53,590,1174,76,12,D,false,'Takeaway');text(sl,src,60,543,1160,27,8.5,M,false,'Source')}
function notes(sl,cues,sources=[]){sl.speakerNotes.text=makeSpeakerNotesParagraphs({cues,sources:sources.map(s=>s.startsWith('http')?s:ROOT+'/'+s)})}
async function clear(index){const x=(await p.inspect({select:`$.slides[${index}].elements[*]`,include:['id']})).records;p.delete(x.map(x=>x.id));}
async function newSlide(){const i=p.slides.items.length,sl=p.slides.addCopy(slides[9].copy());slides.push(sl);await clear(i);return sl;}
function chartBase(position){return{position,chartFill:'#FFFFFF',plotAreaFill:'#FFFFFF',hasLegend:false,xAxis:{textStyle:{typeface:F,fontSize:'10pt'},line:{fill:'#9CA3AF',width:1}},yAxis:{textStyle:{typeface:F,fontSize:'10pt'},majorGridlines:{fill:'#E2E8F0',width:.7}},dataLabels:{showValue:false}}}
function update(id,t){p.resolve(id).text=t;}
function bars(sl,position,categories,series,max=100){return sl.charts.add('bar',{...chartBase(position),categories,series,barOptions:{direction:'column',grouping:'clustered',gapWidth:85},hasLegend:series.length>1,legend:{position:'top',textStyle:{typeface:F,fontSize:'10pt'}},yAxis:{min:0,max,numberFormatCode:'0"%"',majorGridlines:{fill:'#E2E8F0',width:.7},textStyle:{typeface:F,fontSize:'10pt'}}})}

// Preserve the original absolute-C2 / C2b comparison as a supplement before editing.
const absolute=p.slides.addCopy(slides[7].copy());slides.push(absolute); //21
const robust=await newSlide(),composition=await newSlide(),background=await newSlide(); //22..24
update('sh/k3yl0zql','人冠状动脉 stem-like CD8 T 细胞\nCD127 临床信号与空间对应');
update('sh/7qp4be9c','以完整 C2 为研究对象：患者级蛋白发现，连接参考映射与组织验证');
update('sh/ts7md4r2','01  CD127 主结果');update('sh/sryl4zqx','同患者状态参照，患者级检验');
update('sh/fu94fe98','02  C2 定义');update('sh/utg3698n','罗人源多 marker 簇级逻辑');
update('sh/wn6dc7eh','03  空间映射');update('sh/hofulsf2','固定 CD8 入口，分层对应');
update('sh/ul4vaxgb','04  验证计划');update('sh/vmdcj2xw','独立供体与 IL-7 响应');
update('sh/4r6dg7et','2026 年 12 月 7 日　前 8 页主讲；组成、背景及其他队列放入补充');
notes(slides[0],['先讲一个已有患者级支持的阳性探索结果：心衰组C2相对GZMK状态的CD127蛋白优势缩小。随后说明C2定义、稳健性和空间参考映射的新进展。','C2b属于完整C2内部细分，组成和技术背景保留在补充页，不替代主结果。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv']);

await clear(7);const main=slides[7];header(main,'心衰组 C2 相对 GZMK 状态的 CD127 优势减小','5 供体 / 20 心衰');
text(main,'每位患者先作内部对照',65,103,645,36,19,B,true);text(main,'D = C2 的平均 CD127 − GZMK 状态的平均 CD127',65,149,680,34,13,D);
const pts=C.patients.filter(x=>x.primary_eligible),series=[];
for(const [hf,color,label] of [[0,G,'供体'],[1,R,'心衰']]){
 const q=pts.filter(x=>x.HF===hf);const xx=q.map((x,i)=>hf+1+((i%7)-3)*.032);
 series.push({name:label,xValues:xx.map(num),values:q.map(x=>num(x.D_mean)),marker:{symbol:'circle',size:7,fill:color},line:{fill:'none',width:0},fill:color});
 const mean=q.reduce((s,x)=>s+x.D_mean,0)/q.length;series.push({name:label+'均值',xValues:[hf+.8,hf+1.2],values:[num(mean),num(mean)],marker:{symbol:'none'},line:{fill:D,width:1.8}});
}
main.charts.add('scatter',{...chartBase({left:75,top:195,width:665,height:315}),series,scatterOptions:{style:'lineWithMarkers'},xAxis:{min:.5,max:2.5,visible:false},yAxis:{min:0,max:1.9,majorUnit:.5,title:'患者内 CD127 差值（CLR）',textStyle:{typeface:F,fontSize:'10pt'},majorGridlines:{fill:'#E2E8F0',width:.7}}});
text(main,'供体 n=5',206,508,170,26,12,G);text(main,'心衰 n=20',491,508,180,26,12,R);
text(main,'−0.435',835,156,340,85,40,B,true);text(main,'心衰 − 供体的差值变化',827,246,350,34,16,D);
text(main,'95% CI  −0.790 至 −0.080\n\n患者级 Welch P = 0.023\n穷举置换 P = 0.032',827,314,365,167,16,D);
bottom(main,'这是有患者级支持的阳性探索性关联：C2 的 CD127 相对优势缩小。\n这一观察提示 IL-7 受体表型改变；IL-7 响应和存活功能留待实验验证。','GSE314596；冻结 C2=2,153；每点1位患者，横线为组均值；T02/T05，2026-12-06');
notes(main,['先在同一个人的C2和GZMK状态之间计算CD127差值，再比较5名非心衰供体和20名心衰患者。这个设计减少不同样本整体蛋白水平的影响。','主检验效应−0.434873，Welch P=.02313485，53,130次患者标签穷举置换P=.032298。属于同队列探索发现，不是独立临床验证。','完整C2单独绝对水平的精确秩和P=.04235、Welch P=.09467，已在补充页并列；不与本页内部参照检验混为一个P值。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T02_patient_comparison_and_eligibility.csv','results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv']);

header(robust,'留出任一患者后，CD127 差异方向保持一致','25 次留一检查');
const loo=C.loo.filter(x=>x.endpoint==='D_mean');const ls=[];
loo.forEach((x,i)=>{ls.push({name:x.removed_sample+' CI',xValues:[num(x.ci_low),num(x.ci_high)],values:[i+1,i+1],marker:{symbol:'none'},line:{fill:'#CBD5E1',width:1.2}})});
ls.push({name:'效应',xValues:loo.map(x=>num(x.delta_HF_minus_Donor)),values:loo.map((_,i)=>i+1),marker:{symbol:'circle',size:4,fill:B},line:{fill:'none',width:0}});
ls.push({name:'零效应',xValues:[0,0],values:[0,26],marker:{symbol:'none'},line:{fill:R,width:1}});
robust.charts.add('scatter',{...chartBase({left:70,top:118,width:715,height:405}),series:ls,scatterOptions:{style:'lineWithMarkers'},xAxis:{min:-1,max:.25,majorUnit:.25,title:'心衰 − 供体的 D 差值',textStyle:{typeface:F,fontSize:'10pt'}},yAxis:{min:0,max:26,majorUnit:5,title:'留出患者编号',textStyle:{typeface:F,fontSize:'10pt'}}});
text(robust,'25 / 25',855,141,330,70,35,B,true);text(robust,'效应方向一致',855,217,320,35,19,D);
text(robust,'23 / 25',855,296,330,65,30,G,true);text(robust,'留一分析名义 P < 0.05',855,369,330,37,16,D);
text(robust,'中位数替代：P = 0.035\n明确临床对应者：P = 0.021\n去除 WashU 来源：P = 0.031',855,429,330,95,12,D);
bottom(robust,'主方向并非由某一位患者单独造成。\n两次留出供体后的 P 为 0.067、0.071；方向仍一致，按效应与整体证据判断。','GSE314596；患者级差值；T08 留一表及 T13–T15 稳健性表，2026-12-06');
notes(robust,['25次留一检查效应均为负，23次名义P<.05。这里不要求每个辅助分析都显著。','同队列内部参照和协变量分析是必要稳健性，独立供者验证仍为下一步。组成和同型背景集中放在补充解释。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T08_leave_one_patient_out.csv']);

await clear(4);header(slides[4],'分层参考映射能识别 C2 对应候选','3 位空间供体');
text(slides[4],'以已有 CD8 身份为前提',65,106,615,36,19,B,true);
text(slides[4],'主队列固定 C2 与其他 CD8 状态\n共有757个基因；18个基质/血管壁标记不参与降维\n参考深度匹配 → Seurat anchors → 状态预测',65,158,720,124,15,D);
const met=S.identity.heldout_validation;
bars(slides[4],{left:67,top:303,width:690,height:224},['预测 C2 中正确比例','已知 C2 的找回比例'],[{name:'留出供者内部回测',values:[num(met.C2_precision*100),num(met.C2_recall*100)],fill:B}],100);
text(slides[4],'10 / 369',850,149,330,65,31,B,true);text(slides[4],'重度供体中的 C2 候选',850,222,335,36,17,D);
text(slides[4],'1 / 43',850,298,330,55,26,D,true);text(slides[4],'中度供体',850,359,330,30,15,M);
text(slides[4],'0 / 8',850,420,330,55,26,D,true);text(slides[4],'轻度供体；不能据此判断不存在',850,482,350,36,12,M);
bottom(slides[4],'已得到可逐细胞复核的空间 C2 对应候选，完整 T/NK 映射保留为谱系核对。\n约94% / 75%来自7名留出供者的模拟低深度回测，不是空间细胞的实测准确率。','Seurat 5.5.1；固定主队列 CD8=15,973 / C2=2,153；CosMx 严格 CD8=369/43/8；2026-12-07');
notes(slides[4],['标准全T/NK投影在模拟低深度数据上不能可靠找回C2。参考深度匹配有所改善，但初始/记忆CD4等状态仍竞争。','在冻结CD8入口内进行条件性状态映射，7名留出供者1332个CD8的回测C2精确率93.8%、召回75.3%。不同供者召回约29%–95%，不能把总体指标当空间真值。','空间10+1候选中8个达到预先固定的0.5分数；1个候选有较强NK竞争标签，逐细胞表保留。正式注释未改。'],['results/tables/COSMX_REFERENCE_20261207_v1/T16_mapping_method_comparison.csv','results/tables/COSMX_REFERENCE_20261207_v1/conditional_CD8/T15_individual_C2_candidates_with_lineage_counterevidence.csv','https://satijalab.org/seurat/reference/findtransferanchors','https://satijalab.org/seurat/reference/transferdata']);

await clear(5);header(slides[5],'C2 映射候选偏向外膜 B 细胞聚集区','重度冠脉，n=1');
const rr=S.regional.frozen_primary_region_counts;const regions=['1_Adv_ELS_Aggregate','3_Adv_NonAggregate','5_Plaque_Intima'].map(z=>rr.find(r=>r.zone===z));
text(slides[5],'同一横断面，保持原分区与 CD8 分母',65,105,1120,34,18,B,true);
bars(slides[5],{left:65,top:168,width:725,height:330},['外膜 B 聚集区','非聚集外膜','斑块 / 内膜'],[{name:'C2 条件映射候选',values:regions.map(r=>num(r.predicted_C2_pct)),fill:B}],12);
regions.forEach((r,i)=>text(slides[5],`${r.predicted_C2_n} / ${r.CD8_n}`,168+i*209,506,155,28,13,D,true));
text(slides[5],'6 个候选',859,168,325,55,28,B,true);
text(slides[5],'位于外膜 B 聚集区\n其中5个映射分数 ≥0.5',859,235,330,75,16,D);
text(slides[5],'与斑块比较：P = 0.011\n与非聚集外膜：P = 0.183',859,344,330,77,14,D);
text(slides[5],'单供体、细胞级描述性 Fisher 检验\n候选计数≠真实 C2 总丰度',859,447,335,63,11,M);
bottom(slides[5],'定位方向值得继续验证；现有空间细胞尚属条件映射候选。\n旧早期样 34/71 仍属另一种宽口径表型；新 C2 候选为 6/71，不能互换。','GSE277441；冻结 section 3；候选先盲法冻结再读区域；T12/T13，2026-12-07');
notes(slides[5],['这页是本次新重算，不沿用旧早期样细胞的分子或比例。主横断面219个严格CD8，8个候选中6个在B聚集区、2个在轻度B富集外膜，非聚集外膜和斑块未预测到。','6/71与0/77的细胞级Fisher P=.01087；6/71与0/27的P=.183。1名供体不可代替多患者重复。','更严格的既有UltraClean入口中候选为2/39、0/15、0/31；1个原候选有NK竞争信号。相关信息放入补充，方向存在但身份与效应大小需验证。'],['results/tables/COSMX_REFERENCE_20261207_v1/conditional_CD8/T12_frozen_region_candidate_counts.csv','results/tables/COSMX_REFERENCE_20261207_v1/conditional_CD8/T14_region_depth_and_fixed_entry_sensitivity.csv']);

await clear(8);header(slides[8],'下一步连接 CD127 表型、空间位置与 IL-7 响应');
text(slides[8],'已验证',70,104,330,36,19,B,true);text(slides[8],'C2 的患者级 CD127 相对差异\n多 marker 身份与样本支持\n空间参考映射和候选区域计数',70,158,1100,118,18,D);
line(slides[8],70,295,1120);text(slides[8],'优先：独立供体组织验证',70,329,520,36,19,B,true);
text(slides[8],'保留外膜的冠脉组织\n同时核对 CD8、TCF7 与记忆/效应表型\n比较 B 聚集区、非聚集外膜、斑块\n在同一批细胞上测 CD127',70,386,520,140,16,D);
text(slides[8],'随后：IL-7 响应实验',680,329,510,36,19,B,true);
text(slides[8],'先验证活细胞分选面板\n测 IL-7 刺激后的 pSTAT5\n再测存活与增殖\n检验蛋白下降是否伴随功能变化',680,386,510,140,16,D);
bottom(slides[8],'当前主结论是 C2 的 CD127 阳性探索性关联；空间提供有身份依据的定位候选。\n组成与背景解释见补充。独立供体和功能实验为计划，尚未实施。','本次仅复用既有队列；正式细胞名单、注释和所有旧结果保持原样。');
notes(slides[8],['向老师先汇报CD127主发现，再申请独立供体组织验证。优先明确同定义C2及其CD127是否在同一局部位置发生变化。','IL-7功能实验是下一步计划，不把蛋白较低直接写成生存能力下降。面板和样本量应结合实验条件另行设计。']);

header(composition,'补充解释：C2 内部组成可能贡献部分差异','同一组 4 / 19 人');
const cm=C.composition;const vals=['C2_CD127_mean','C2_standardized','D_mean','D_standardized'].map(e=>cm.find(x=>x.endpoint===e));
composition.charts.add('bar',{...chartBase({left:80,top:153,width:720,height:360}),categories:['C2 原始','C2 固定组成','D 原始','D 固定组成'],series:[{name:'心衰−供体',values:vals.map(x=>num(x.delta_HF_minus_Donor)),fill:B}],barOptions:{direction:'column',grouping:'clustered',gapWidth:85},yAxis:{min:-.85,max:0,majorUnit:.2,title:'CD127 组间效应（CLR）',textStyle:{typeface:F,fontSize:'10pt'},majorGridlines:{fill:'#E2E8F0',width:.7}}});
text(composition,'相对差值 D',870,164,310,40,20,B,true);text(composition,'−0.504 → −0.285\nP 0.028 → 0.167',870,229,325,97,19,D);
text(composition,'完整 C2 绝对水平',870,363,310,40,18,B,true);text(composition,'固定组成后仍较低\nP = 0.021',870,423,325,80,17,D);
bottom(composition,'组成标准化后的相对差异减弱，提示部分主信号可能由内部状态比例贡献。\n它用于解释“差异来自哪里”，不替代原25人的主比较，也不等于证明只有组成变化。','患者范围固定为同时有C2a/C2b的23人；T11/T12；C2a为非双阳剩余，不等于全为naïve。');
notes(composition,['本页前后均使用相同4供体19心衰，避免更换分母混淆。D原始−.503565，固定组成−.285330；完整C2固定组成−.497868。','C2b由CD69/CD95定义，余下C2a并非纯naive。组成分析属于主发现的解释层，不能由一个辅助P值否决或证明全部机制。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T12_composition_sensitivity_effects.csv']);

header(background,'补充解释：背景信号与归一化检查');
const tx=[['全零目标背景','25 / 25 为零','不可估计，已跳过\n不放入回归模型'],['全来源同型背景','23 / 25 为零','仅作弱辅助诊断\n调整后 P = 0.098'],['其他技术参照','方向保留','CD8 q95调整 P = 0.021\n270 / 279 抗体 CLR 近乎一致']];
tx.forEach((a,i)=>{const x=70+405*i;text(background,a[0],x,121,370,42,18,B,true);text(background,a[1],x,204,370,65,27,D,true);text(background,a[2],x,314,365,114,16,D);});
bottom(background,'稀疏背景变量的信息不足，应与主要患者级结果分开解释。\n保留技术检查记录；独立供体、统一处理的蛋白验证是下一步实质提升。','GSE314596；T21 背景诊断、T22 归一化与背景核查；不新增协变量或重算主检验。');
notes(background,['isotype_target_median全零；isotype_all_median是23/25零，不能混称全零。后者来自全来源细胞，且仅两名供体非零，属于弱背景代理。','主方向、必要稳健性与背景诊断按层级汇报，不删除不显著项，也不让不可辨识的代理变量替代主问题。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T21_patient_background_diagnostics.csv','results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T22_archived_normalization_and_background_checks.csv']);

// Replace outdated future-only checklist with completed mapping audit in backup.
await clear(9);header(slides[9],'补充：空间对应的技术选择与细胞身份反证');
text(slides[9],'三个对照全部保留',65,106,1100,35,19,B,true);
text(slides[9],'完整 T/NK 原深度：已知 C2 回测召回 0.4%\n完整 T/NK 深度匹配：召回 11.8%，与 CD4/初始记忆竞争\n冻结 CD8 条件映射：召回 75.3%，预测精确率 93.8%',65,167,1140,145,18,D);
text(slides[9],'空间候选的逐细胞核对',65,354,1100,36,19,B,true);
text(slides[9],'11 个候选中 1 个有较强 NK 竞争标签；不删除原细胞，不改正式注释。\n主切片候选 8 个：6 个在 B 聚集区，2 个在轻度 B 富集外膜。\n既有 UltraClean 入口：聚集区 2/39、非聚集外膜 0/15、斑块 0/31。',65,409,1140,120,15,D);
bottom(slides[9],'条件映射回答的是“假定这些是 CD8，它们更接近哪个 CD8 状态”。\n它提高状态对应能力，不能独立替代 CD4/CD8/NK 的组织身份验证。','无区域输入的身份冻结在先；标记检测为一致性核对，未当作独立于分类基因的验证。');
notes(slides[9],['三种方法均公开。选择分层方案依据固定CD8研究问题和留出供者回测，不依据区域P值。','预先固定0.5仅为分数描述；不是校准概率或新的正式细胞阈值。低探针深度与同类早期T状态竞争仍影响归属。'],['results/tables/COSMX_REFERENCE_20261207_v1/T16_mapping_method_comparison.csv']);

// Keep original absolute-level page, adding the new mean-test qualification.
const absSnap=(await p.inspect({select:'$.slides[21].elements[*]',include:['id','kind','text','position']})).records;
for(const e of absSnap){if(e.kind==='textbox'&&e.position?.top>575&&e.position.top<615)update(e.id,'完整 C2：精确秩和 P=0.042，Welch 均值检验 P=0.095；C2b 是内部补充。\n主讲使用同患者 C2−GZMK 相对差值（Welch P=0.023），二者检验的问题不同。');}
notes(absolute,['保留整个C2绝对蛋白结果及C2b补充。原P=.0423为精确秩和，不与新主检验混称。Welch=.09467说明绝对均值检验较不确定。','本页不改任何源表、细胞定义和蛋白分组。'],['results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv']);
// Imported embedded chart workbooks are not carried by the runtime import.
// Rebuild the three affected native charts from their verified original values,
// explicitly using literal snapshots rather than claiming original formulas.
for(const ix of [3,21]){const cs=(await p.inspect({select:`$.slides[${ix}].elements[*]`,include:['id','kind']})).records.filter(e=>e.kind==='chart');p.delete(cs.map(e=>e.id));}
bars(slides[3],{left:555,top:145,width:650,height:375},E.markers.genes,[{name:'C2',values:E.markers.C2,fill:B},{name:'GZMK+ CD8 参照',values:E.markers.GZMK_reference,fill:'#BAC7D8'}],100);
for(const [key,x,w] of [['C2',68,700],['C2b',820,380]]){
 const d=E.clinical[key],ss=[];
 for(const [isHF,c,label,center] of [[false,G,'供体',1],[true,R,'心衰',2]]){
  const a=d.points.filter(z=>(z.group!=='Donor')===isHF);const med=isHF?d.median_hf:d.median_donor;
  ss.push({name:label,xValues:a.map((_,i)=>num(center+((i%7)-3)*.027)),values:a.map(z=>num(z.value)),marker:{symbol:'circle',size:6,fill:c},line:{fill:'none',width:0}});
  ss.push({name:label+'中位数',xValues:[center-.2,center+.2],values:[num(med),num(med)],marker:{symbol:'none'},line:{fill:D,width:2}});
 }
 absolute.charts.add('scatter',{...chartBase({left:x,top:184,width:w,height:320}),series:ss,scatterOptions:{style:'lineWithMarkers'},xAxis:{min:.5,max:2.5,visible:false},yAxis:{min:0,max:4,majorUnit:1,title:'CD127 蛋白（CLR）',textStyle:{typeface:F,fontSize:'11pt'},majorGridlines:{fill:'#E2E8F0',width:.6}}});
}
const overview=p.resolve(snap[10].elements.find(x=>x.kind==='table').id);overview.cells.set(1,3,'完整C2为主：患者内C2−GZMK的CD127差值在心衰组较小，Welch P=0.023，置换P=0.032；组成/背景作为补充。');
overview.cells.set(4,3,'新条件映射：主切片C2候选6/71位于B聚集区，非聚集外膜0/27、斑块0/77；单供体候选定位。旧早期样及邻域结果另存，不能等同C2。');
const ledger=p.resolve(snap[19].elements.find(x=>x.kind==='table').id);ledger.cells.set(4,1,'C2−GZMK患者内CD127差值：5供体/20心衰，效应−0.435，P=0.023，置换P=0.032；25/25留一同方向。');ledger.cells.set(4,2,'阳性探索性关联；组成和背景单列解释。完整C2绝对秩和P=.042、WelchP=.095；IL-7功能未实测。');
ledger.cells.set(2,1,'2026-12-07条件映射：主切片C2候选6/71（B聚集区）、0/27（非聚集外膜）、0/77（斑块）；与斑块的细胞级P=.011。旧早期样34/71为另一表型。');
ledger.cells.set(2,2,'1位供体，CD8入口条件下的预测候选；全T/NK竞争证据和原UltraClean入口保留。需多供体确认身份及定位，不能当作已证实机制。');

const order=[0,7,3,22,1,4,5,8,10,23,24,21,20,2,9,6,11,12,13,14,15,16,17,18,19];
const latest=(await p.inspect({select:'$.slides[*]',include:['id']})).records;p.slides.reorder(order.map(i=>latest[i].id));
const after=(await p.inspect({select:'$.slides[*]',include:['id','index','elements.id','elements.kind','elements.text','elements.position','notes.text']})).records;
for(let i=0;i<after.length;i++){
 const foot=after[i].elements.filter(e=>e.kind==='textbox'&&e.position?.top>670&&/^((Backup\s*)?\d+\s*\/\s*\d+)$/.test((e.text||'').trim()));for(const e of foot)p.delete(e.id);
 if(i>0)text(p.slides.items[i],i<8?`${i+1} / 8`:`补充 ${i-7} / 17`,1090,684,140,22,9,M,false,'Page');
}
await fs.mkdir(BUILD+'/previews',{recursive:true});await (await PresentationFile.exportPptx(p)).save(BUILD+'/candidate.pptx');
for(let i=0;i<p.slides.items.length;i++){const b=await p.export({slide:p.slides.items[i],format:'png',scale:1.25});await fs.writeFile(BUILD+`/previews/slide_${String(i+1).padStart(2,'0')}.png`,new Uint8Array(await b.arrayBuffer()));}
await fs.writeFile(BUILD+'/final_inspect.json',JSON.stringify((await p.inspect({select:'$.slides[*]',include:['id','index','title','elements.id','elements.kind','elements.text','elements.position','notes.text']})).records,null,2));
await fs.writeFile(BUILD+'/slide_order.json',JSON.stringify({original_zero_based_order:order,main_slides:8,total_slides:25},null,2));
if(process.argv.includes('--finalize')){
 process.env.RUNTIME_NODE_MODULES=RUNTIME+'/node/node_modules';
 const chartSources={};for(let i=1;i<=8;i++)chartSources[`ppt/slides/charts/chart${i}.xml`]='Verified source snapshots: build/clinical_evidence.json, build/spatial_evidence.json and results/tables/C2_MAINLINE_20261205_v1/verified_evidence.json; source CSV paths and hashes recorded; chart values to 6 decimals, original precision in tables. Literal editable snapshot, not preserved Excel formulas.';
 const result=await finalizePresentation({workspaceDir:BASE,candidatePath:BUILD+'/candidate.pptx',finalPath:BASE+'/output/冠脉C2_CD127主结果与空间映射_20261207.pptx',pythonExecutable:RUNTIME+'/python/python.exe',integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',sourcePresentationPath:INPUT,sourceTemplatePath:INPUT,requestedSlideCount:25,layoutArgs:['--expected-slide-size-emu','12191695,6858000','--cover-role','preserve'],fontPolicy:{basis:'reference',families:[F],referencePath:INPUT,referenceSha256:C.source_ppt_sha256},requiredNativeChartOwnerSlides:[2,3,4,6,7,10,12],materializeLiteralChartWorkbooks:true,chartSources,verifyArtifactToolImport:true,receiptPath:BUILD+'/validation.json'});console.log(JSON.stringify(result));
}else console.log('Candidate built: 25 slides, first 8 main');
