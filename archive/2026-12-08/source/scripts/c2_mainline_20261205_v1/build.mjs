import fs from 'node:fs/promises';
import {FileBlob, PresentationFile} from '@oai/artifact-tool';
import {pathToFileURL} from 'node:url';

const ROOT='C:/Users/CYZ20/Documents/单细胞测序';
const BASE=ROOT+'/reports/C2主线汇报与定义对齐_20261205_v1';
const BUILD=BASE+'/build';
const input=ROOT+'/reports/江老师汇报_20261205_9页精简主讲版_含备用页/冠脉早期记忆样CD8_汇报精简版_20261205.pptx';
const evidence=JSON.parse(await fs.readFile(ROOT+'/results/tables/C2_MAINLINE_20261205_v1/verified_evidence.json','utf8'));
const p=await PresentationFile.importPptx(await FileBlob.load(input));
const snap=await p.inspect({select:'$.slides[*]',include:['id','index','elements.id','elements.kind','elements.text','elements.position','elements.style']});
const slides=p.slides.items.slice();
const records=snap.records;
const F='Microsoft YaHei',D='#111827',B='#1B3B6F',M='#64748B',RED='#C44147',TEAL='#16866F';
const sourceTable='results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv';
// Native Excel chart snapshots retain six decimal places; statistics above use
// the untouched full-precision frozen values in verified_evidence.json.
const chartNumber=v=>Number(v.toFixed(6));

// Preserve the original protein-subdivision page as a separate backup slide.
const abBackup=p.slides.addCopy(slides[3].copy());

function shapeText(slide,text,x,y,w,h,size=14,color=D,bold=false,name='Body'){
 const s=slide.shapes.add({geometry:'textbox',name,position:{left:x,top:y,width:w,height:h},fill:'none',line:{fill:'none',width:0}});
 s.text=text;s.text.style={typeface:F,fontSize:`${size}pt`,color,bold,verticalAlignment:'top',insets:0};return s;
}
function update(id,text,size){
 const s=p.resolve(id); s.text=text;
 if(size)s.text.style={typeface:F,fontSize:`${size}pt`,color:D,bold:false,verticalAlignment:'top'};
 return s;
}
function header(i,title,tag){
 const titleRecord=records[i].elements.find(e=>e.kind==='textbox'&&e.position?.top<24);
 const obj=update(titleRecord.id,title);obj.name='Title';obj.text.style={typeface:F,fontSize:'18pt',bold:true,color:D};
 if(tag){const tagRecord=records[i].elements.find(e=>e.kind==='textbox'&&e.position?.top<30&&e.position.left>990);if(tagRecord)update(tagRecord.id,tag);}
}
function body(i,text){
 const e=records[i].elements.find(e=>e.kind==='textbox'&&e.position?.top>575&&e.position.top<610);
 if(e){const t=update(e.id,text,11.5);t.position={left:52.8,top:588,width:1174,height:88};}
}
function notes(i,text,sources=[]){
 slides[i].speakerNotes.text='讲述提示\n'+text+'\n\n来源\n'+sources.map(s=>ROOT+'/'+s).join('\n');
}
function removeCentral(i){
 for(const e of records[i].elements){
  if(e.kind==='image'||(e.position&&e.position.top>=80&&e.position.top<575))p.delete(e.id);
 }
}
function footerSource(slide,text,y=550){shapeText(slide,text,60,y,1160,27,9,M,false,'Source');}

update('sh/k3yl0zql','人冠状动脉 stem-like CD8 T 细胞\n以 C2 为核心的表型与病变研究');
update('sh/7qp4be9c','参照罗论文人源 TCF7hi 识别逻辑，连接临床蛋白与外部验证');
update('sh/ts7md4r2','01  C2 识别');update('sh/sryl4zqx','罗人源多 marker 簇级逻辑');
update('sh/fu94fe98','02  外部空间');update('sh/utg3698n','相关表型的定位线索');
update('sh/wn6dc7eh','03  C2 临床');update('sh/hofulsf2','整个 C2 的 CD127 蛋白');
update('sh/ul4vaxgb','04  定义对齐');update('sh/vmdcj2xw','先核身份，再验证作用');
update('sh/4r6dg7et','2026 年 12 月 5 日　C2 主线核对版：前 10 页，附 11 页备用资料');
notes(0,'研究对象固定为蛋白质控后 C2 的 2,153 个细胞。stem-like 是参照罗论文人颈动脉部分的转录组表型注释。C2b 是内部蛋白细分。外部空间和 TCR 结果尚未建立与 C2 的同一身份，作为后续研究线索。',['references/403007220014_罗仁飞_学位论文.pdf']);

header(1,'人冠脉图谱中定位目标群 C2','GSE314596，26 份冠脉');
body(1,'全组织 150,339 个细胞中识别 T 细胞，再在 CD8 层定位 C2。\nC2 为 2,153 个 TCF7hi stem-like CD8，按罗人颈动脉簇级逻辑注释，保留现有细胞名单。');
// Display-label overlays only: preserve all original plotted points and counts.
shapeText(slides[1],'CD8 · C2 stem-like',691,530,194,20,10,D).fill='#FFFFFF';
notes(1,'先介绍组织与入口，再指向 C2。这里的 stem-like 是多 marker 转录表型。图中已有绘图分母和原蛋白细分颜色予以保留，不能把图上距离当作功能证据。',['results/tables/LUO_CLOSURE_ERRATA_v3/E1_Cell_Definition_Scope_and_UMAP_Boundary_v3.csv']);
header(2,'C2 位于 15,973 个蛋白质控后 CD8 T 细胞中','GSE314596');
body(2,'C2 来自既有 CD8 上游聚类，经蛋白质控保留 2,153 个细胞，在 26 份样本均检出。\n主分析使用完整 C2。C2a/C2b 作为内部蛋白表型细分，二者在 RNA 坐标上高度穿插。');
shapeText(slides[2],'C2 stem-like · 2,153 个点（占绘入 T 细胞 5.3%）',72,538,355,25,11,D,true).fill='#FFFFFF';
notes(2,'不重新调整门槛或追求 UMAP 空隙。现有 684 个蛋白质控排除对象包含 CD4/双阳及其他疑点，不能全部称为隐匿 CD4。C2 的选择依据是簇级多 marker 和 CD8 身份。',['results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_protein_purity_audit_by_cluster.csv','results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv']);

// Replace the former C2a/C2b main page with the primary C2 definition and evidence.
header(3,'C2 符合罗论文人源 TCF7hi CD8 的识别特征','C2 = 2,153');
removeCentral(3);
shapeText(slides[3],'罗论文人颈动脉：簇级识别',66,100,465,36,19,B,true,'Panel heading');
shapeText(slides[3],'CD8 相关细胞重聚类\n\n寻找 TCF7 检出最突出的簇\n\n结合 CCR7、SELL、CD44\n与效应状态进行比较',66,156,460,265,19,D);
shapeText(slides[3],'迁移到本项目人冠脉\nC2 在 26/26 份样本中检出',66,448,460,74,18,TEAL,true);
shapeText(slides[3],'本项目同层级的 RNA 检出比例',560,100,640,36,18,B,true,'Panel heading');
const markerChart=slides[3].charts.add('bar',{
 position:{left:555,top:145,width:650,height:375},
 categories:evidence.markers.genes,
 series:[{name:'C2',values:evidence.markers.C2.map(chartNumber),fill:B},{name:'GZMK+ CD8 参照',values:evidence.markers.GZMK_reference.map(chartNumber),fill:'#BAC7D8'}],
 barOptions:{direction:'column',grouping:'clustered',gapWidth:80},
 hasLegend:true,legend:{position:'top',textStyle:{typeface:F,fontSize:'11pt'}},
 xAxis:{textStyle:{typeface:F,fontSize:'11pt'},line:{fill:'#9CA3AF',width:1}},
 yAxis:{min:0,max:100,majorUnit:25,numberFormatCode:'0"%"',textStyle:{typeface:F,fontSize:'10pt'},majorGridlines:{fill:'#E2E8F0',width:.7}},
 chartFill:'#FFFFFF',plotAreaFill:'#FFFFFF',dataLabels:{showValue:false}
});
footerSource(slides[3],'来源：罗论文正文 32–33 页（图 3.11）；本项目冻结纯化 C2 与 GZMK+ 参照汇总表');
body(3,'命名：TCF7hi stem-like CD8 T 细胞（参照罗论文人源转录组定义）。\n相应 marker 支持状态注释。自我更新、分化供给与作用方向仍需功能验证。');
notes(3,'本页是整个汇报的定义锚点。原 RNA C2 中 TCF7 检出率在 11 簇最高；蛋白质控后 TCF7 64.84%、CCR7 65.40%、SELL 66.88%、CD44 71.11%。罗图3.11报告的是 TCF7hi 与记忆相关 marker，不是一个通用逐细胞硬阈值。图中低 GZMB 是本项目支持证据，不能倒推为罗论文硬门。C2b 已移到备用末页。',['references/403007220014_罗仁飞_学位论文.pdf','results/tables/LUO_PURE_ENTRY_v1/LUO_CD8AB_cluster_summary.csv','results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv']);

header(4,'外部空间：早期样 CD8 在外膜聚集区较多','CosMx，单供体线索');
body(4,'三种 CD8 入口下，外膜聚集区早期样比例均较高。当前结果来自 1 位重度冠脉供体。\n此处按 TCF7/CCR7/SELL/IL7R 任一检出且低杀伤筛选，尚未建立与冠脉 C2 的对应关系。');
notes(4,'保留空间发现，但不能直接把图中 EarlyAny4 改名为 C2。空间入口是逐细胞基因检测适配，罗原方法是簇级多 marker 注释。当前双聚集结构属于同一个人。下一阶段应先检查空间平台对 C2 marker 组合的覆盖与身份对应。',['scripts/run_cosmx_coronary_spatial_cd8_20261202.py']);
header(5,'外部空间：早期样 CD8 邻近 B 与 IL7 检出细胞','与 C2 身份待对齐');
body(5,'深度匹配和防串扰检查后，局部富集方向仍保留。最严小样本分支未达统计显著。\n这批早期样 CD8 邻近 B 与 IL7 检出候选细胞，为 C2 定位与维持机制提供待检验线索。');
notes(5,'这是外部相关表型的空间证据，不是已完成 C2 定位验证。IL7 候选细胞62个，其中53个仅1个转录本；单切片细胞级置换 P 不代表多供体重复。不能写 IL7 已供养 C2。',['scripts/run_cosmx_coronary_spatial_cd8_20261202.py']);
header(6,'外部配对：共享克隆 CD8 在不稳定区 GZMK 偏低','颈动脉，5 位患者');
body(6,'按患者汇总，细胞加权结果 5/5 同向，t 检验 P=0.0032，控深度后 P=0.088。\n此结果来自共享克隆 CD8，尚未限定为 C2。GZMK 变化不直接代表 stem-like 分化或杀伤强弱。');
notes(6,'这页是独立的 CD8 病变区域线索。不能改称 C2 的疾病变化。若要纳入 C2 主证据，必须先在该队列按罗对应簇级逻辑检验身份，再判断是否有足够患者和共享克隆支持比较。5人符号翻转P=0.0625；等克隆权重4/5同向。',['results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/tables/T3A2_Kitagawa_Decomposition_Summary.csv']);

// Rebuild the clinical figure using all frozen C2 donor points; no new selection.
header(7,'心衰组整个 C2 的 CD127 蛋白较低','C2 n=25；C2b n=23');
removeCentral(7);
function dotChart(slide,pop,x,w,label){
 const d=evidence.clinical[pop];
 shapeText(slide,label,x,100,w,36,18,B,true,'Panel heading');
 shapeText(slide,`双侧精确 P = ${pop==='C2'?'0.0423':'0.00090'}（未校正）`,x,145,w,30,13,D);
 const donor=d.points.filter(v=>v.group==='Donor'),hf=d.points.filter(v=>v.group!=='Donor');
 const jitter=(arr,center)=>arr.map((_,i)=>chartNumber(center+((i%7)-3)*.027));
 const ch=slide.charts.add('scatter',{
  position:{left:x,top:184,width:w,height:320},hasLegend:false,
  series:[
   {name:'供体',xValues:jitter(donor,1),values:donor.map(z=>chartNumber(z.value)),marker:{symbol:'circle',size:6,fill:TEAL},line:{fill:'none',width:0}},
   {name:'心衰',xValues:jitter(hf,2),values:hf.map(z=>chartNumber(z.value)),marker:{symbol:'circle',size:6,fill:RED},line:{fill:'none',width:0}},
   {name:'供体中位数',xValues:[.8,1.2],values:[d.median_donor,d.median_donor].map(chartNumber),marker:{symbol:'none'},line:{fill:D,width:2}},
   {name:'心衰中位数',xValues:[1.8,2.2],values:[d.median_hf,d.median_hf].map(chartNumber),marker:{symbol:'none'},line:{fill:D,width:2}}
  ],scatterOptions:{style:'lineWithMarkers'},
  xAxis:{min:.5,max:2.5,majorUnit:1,tickLabelPosition:'none',majorGridlines:null,line:{fill:'#9CA3AF',width:1}},
  yAxis:{min:0,max:4,majorUnit:1,title:{text:'CD127 蛋白（CLR）',textStyle:{typeface:F,fontSize:'11pt'}},textStyle:{typeface:F,fontSize:'11pt'},majorGridlines:{fill:'#E2E8F0',width:.6}},
  chartFill:'#FFFFFF',plotAreaFill:'#FFFFFF'
 });
 shapeText(slide,`供体 n=${d.n_donor}`,x+w*.26-50,508,150,28,12,TEAL);
 shapeText(slide,`心衰 n=${d.n_hf}`,x+w*.70-50,508,150,28,12,RED);
 return ch;
}
dotChart(slides[7],'C2',68,700,'主要对象：完整 C2');
dotChart(slides[7],'C2b',820,380,'补充：C2 内部的 C2b');
footerSource(slides[7],'来源：冻结逐样本 C2/C2b 多模态表；每点 1 位供体，横线为中位数；精确秩和检验独立复核');
body(7,'整个 C2 的蛋白差异较弱，C2b 内差异更明显。C2 占 CD8 比例未检出三组差异（P=0.949）。\n同版纯化 C2 的 IL7R RNA 未见同步下降；不能仅凭蛋白变化推断生存能力，需要功能验证。');
notes(7,'主图来自冻结的 2,153 个 C2 的逐供体表。C2有效5供体/20心衰，未校正双侧精确秩和 P=0.0423489554；C2b有效4/19，P=0.0009034444。两图分母不同。整个 C2 的结果是探索性横断面线索，不替代独立验证。删除了旧入口C2 RNA P=0.034；同版纯化C2年龄性别校正HF对供体 IL7R logFC=0.4000，P=0.05557，FDR=0.38324。C2b RNA P=0.6877。RNA与蛋白身份和模型须分列。',[sourceTable,'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_within_C2pure_and_C2b_disease_DE.csv.gz']);

header(8,'围绕 C2，先统一身份，再检验位置与作用');
update('sh/9gzml0nq','已有 C2 证据与尚待连接的外部线索');
update('sh/ofq5svm5','已验证：C2 的多 marker 表型对应罗人源 TCF7hi 识别逻辑，26 份冠脉均检出。\n已验证：整个 C2 在心衰组 CD127 蛋白较低，C2b 提供内部细分的补充结果。\n待验证：空间早期样细胞与颈动脉共享克隆，是否确实属于同定义的 C2。',12);
update('sh/oza1gfyh','先完成：外部队列与 C2 的身份对齐');
update('sh/p0ji9kf2','固定冠脉 C2 名单及罗论文核心 marker。\n\n在外部 CD8 父群中核查 TCF7、CCR7、SELL、CD44 的簇级组合及样本支持。\n\n不能稳定对应时，保留“相关表型”标签。\n\n先提交对应证据与必要适配，再制定新名单和比较方案。',13);
update('sh/cnu1kzyd','随后验证：C2 的空间位置与维持功能');
update('sh/do3id4fy','多供体切片验证 C2 的局部位置，与病理分区做配对比较。\n\n联合 CD8、TCF7 及记忆、效应和排除标记，先验证面板是否能识别目标群。\n\n检验 C2 对 IL-7 的反应和存活/增殖，C2b 作为内部细分。\n\n进一步研究自我更新和效应细胞供给。',13);
update('sh/qlcjipgn','本轮只更新独立汇报与既有证据对齐。原对象、细胞名单、正式注释及所有旧结果保留。',10);
notes(8,'当前不是把外部细胞改个名字就算完成。需要先证明外部样本中可找到与 C2 对应的多 marker 状态。先冻结身份方案，识别时不使用区域标签或结果显著性；有必要的新阈值单独审定。多供体空间验证和 IL-7 功能实验均为计划。',['results/tables/C2_MAINLINE_20261205_v1/verified_evidence.json']);

// Page 10 answers the current question: feasible C2-focused regional comparisons,
// with completed identity checks separated from unperformed reassignment.
for(const e of records[9].elements)p.delete(e.id);
shapeText(slides[9],'把同一套 C2 定义带到区域比较中',54,25,1140,45,22,D,true,'Title');
const matrixRows=[
 ['本页组','当前对象','能否改为 C2／stem-like？'],
 ['第 2–4 页\n冠脉定位与定义','冻结 C2：2,153 个细胞','可以：同一批 C2 统一命名；保留原细胞与坐标。'],
 ['第 5–6 页\n空间区域与邻域','Any4 规则的早期样 CD8','具备核查条件：TCF7、CCR7、SELL、CD44 均在面板；\n先确认 C2 对应群，再重算分区比例和邻近距离。'],
 ['第 7 页\n稳定／不稳定斑块','共享克隆 CD8','有原始计数和样本标签；先按同一簇级逻辑找群，\n再查配对患者与克隆是否足够。原 GZMK P 值不能沿用。'],
 ['第 8 页\n心衰／供体','完整 C2，C2b 为补充','本轮已按完整 C2 展示：5 供体／20 心衰，P=0.0423。\nC2b 的更强差异仅代表内部细分，不能替代完整 C2。']
];
const xs=[54,252,555],ws=[190,295,670],ys=[103,154,246,369,492],hs=[45,85,116,116,100];
matrixRows.forEach((row,ri)=>row.forEach((t,ci)=>{
 const z=shapeText(slides[9],t,xs[ci]+10,ys[ri]+10,ws[ci]-20,hs[ri]-16,ri===0?13:12.5,ri===0?'#FFFFFF':D,ri===0||ci===0);
 z.fill=ri===0?B:(ri%2===0?'#F1F5F9':'#FFFFFF');
}));
shapeText(slides[9],'下一步：身份判定不使用区域标签；保持原病理分区与对照，再检验 C2 是否仍有差异。',64,621,1150,42,14,B,true);
shapeText(slides[9],'已有条件 ≠ 已完成外部 C2 重识别；不同数据集的簇编号无需都叫 C2。',64,670,1100,25,10,M);
shapeText(slides[9],'10 / 10',1170,691,70,20,10,M);
notes(9,'本轮只完成前10页身份核对及既有C2临床结果的重新展示。CosMx三例文件均覆盖罗人源四个核心marker，但缺LEF1/TRAC/TRDC等补充基因；有探针不保证能可靠分群。GSE330825原始计数本地齐备，原统计筛选为共享克隆CD8而非C2。外部细胞识别、C2新区域效应和新P值尚未计算。',['reports/C2主线汇报与定义对齐_20261205_v1/build/external_input_availability.json','scripts/run_cosmx_coronary_spatial_cd8_20261202.py','scripts/run_dir3a_gse330825_rarefied_tcr_20261202.py']);

// Keep backup findings as backup, fix RNA-version leakage in text/notes and numbering.
for(let i=10;i<20;i++){
 for(const e of records[i].elements){
  if(e.kind!=='textbox'||!e.text)continue;
  let t=e.text.replace(/Backup (\d+)\s*\/\s*10/g,'Backup $1 / 11');
  t=t.replace(/同期 IL7R RNA 略高 P=0\.034/g,'纯化 C2 的 IL7R RNA：P=0.056，FDR=0.383');
  t=t.replace(/但 IL7R RNA 略高 P=0\.034/g,'RNA 使用同版纯化 C2，未检出校正后差异');
  if(t!==e.text)update(e.id,t);
 }
 const note=slides[i].speakerNotes.text;
 slides[i].speakerNotes.text=String(note||'')+'\n\n本版定义边界：主研究对象为冠脉纯化 C2=2,153。C2b、外部逐细胞早期规则、外部共享克隆不自动等同 C2。旧入口 RNA P=0.034不用于本版C2蛋白与RNA配对解释。';
}
const backupSnap=await p.inspect({select:'$.slides[20].elements[*]',include:['id','kind','text','position']});
for(const e of backupSnap.records){
 if(e.kind==='textbox'&&e.text==='4 / 9')update(e.id,'Backup 11 / 11');
 if(e.kind==='textbox'&&e.text?.includes('新增蛋白细分'))update(e.id,'C2b 为 C2 内按 CD69/CD95 新增的蛋白细分（704）；主要对象仍为完整 C2（2,153）。\n未参与分组的 CD45RO 在 20/21 可比样本中更高，支持记忆相关表型；不单独证明抗原经历或自我更新。',11.5);
}
abBackup.speakerNotes.text='C2b 为本项目在 C2 内按 CD69/CD95 的蛋白细分，不是罗论文原定义。主研究对象仍为完整 C2。CD45RO支持记忆表型，不单独证明抗原经历或自我更新。\n来源：'+ROOT+'/results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_four_definitions_and_substate_benchmark.csv';
const overview=p.resolve(records[10].elements.find(e=>e.kind==='table').id);
overview.cells.set(1,3,'C2（2,153）为主要对象；完整 C2 CD127 蛋白偏低（5 供体 / 20 心衰，P=0.042）；C2b 为内部蛋白细分。');
overview.cells.set(6,3,'低密度或缺关键探针的数据不用于直接确认 C2；其他空间队列的适用性另行核查。');
const ledger=p.resolve(records[19].elements.find(e=>e.kind==='table').id);
ledger.cells.set(4,1,'完整 C2：5 供体 vs 20 心衰，CD127 蛋白 P=0.0423；补充 C2b：4 vs 19，P=0.00090。同版纯化 C2 的 IL7R RNA P=0.056、FDR=0.383。');
ledger.cells.set(4,2,'两种细胞范围及分母分列。RNA 未证实同步下降；尚未实测存活或 IL-7 应答，功能验证为下一阶段。');
for(let i=0;i<9;i++)for(const e of records[i].elements)if(e.kind==='textbox'&&/^\d+\s*\/\s*9$/.test(e.text||''))update(e.id,e.text.replace('/ 9','/ 10'));

// Match all imported font sizes to nearest half point, preserving families and layout.
// This avoids inherited 9.8/10.2-pt source sizes in the edited independent deck.
const finalSnap=await p.inspect({select:'$.slides[*].elements[?(@.kind == "textbox")]',include:['id','text','style']});
for(const e of finalSnap.records){
 if(e.style?.fontSize){
   const pt=Math.round(e.style.fontSize*0.75*2)/2;
   const o=p.resolve(e.id);o.text.fontSize=pt/0.75;
 }
}

await fs.mkdir(BUILD+'/previews',{recursive:true});
const candidate=BUILD+'/candidate.pptx';
await(await PresentationFile.exportPptx(p)).save(candidate);
for(let i=0;i<p.slides.items.length;i++){
 const blob=await p.export({slide:p.slides.items[i],format:'png',scale:1.25});
 await fs.writeFile(BUILD+`/previews/slide_${String(i+1).padStart(2,'0')}.png`,new Uint8Array(await blob.arrayBuffer()));
}
await fs.writeFile(BUILD+'/final_inspect.json',JSON.stringify((await p.inspect({select:'$.slides[*]',include:['id','index','title','elements.id','elements.kind','elements.text','elements.position','notes.text']})).records,null,2));
console.log('built candidate and rendered',p.slides.items.length,'slides');

if(process.argv.includes('--finalize')){
 const SKILL='C:/Users/CYZ20/.codex/plugins/cache/openai-primary-runtime/presentations/26.1130.10127/skills/presentations';
 const RUNTIME='C:/Program Files/WindowsApps/OpenAI.CodexPrimaryRuntime.v26-1130-87-0_26.1130.87.0_x64__3k8sg7r9htsxt/dependencies';
 process.env.RUNTIME_NODE_MODULES=RUNTIME+'/node/node_modules';
 const {finalizePresentation}=await import(pathToFileURL(SKILL+'/container_tools/artifact_tool_utils.mjs').href);
 const result=await finalizePresentation({
  workspaceDir:BASE,candidatePath:candidate,finalPath:BASE+'/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx',
  pythonExecutable:RUNTIME+'/python/python.exe',
  integrityValidatorPath:SKILL+'/container_tools/inspect_presentation_package_integrity.py',
  layoutValidatorPath:SKILL+'/container_tools/inspect_presentation_layout_geometry.py',
  sourcePresentationPath:input,sourceTemplatePath:input,
  requestedSlideCount:21,
  layoutArgs:['--expected-slide-size-emu','12191695,6858000','--cover-role','preserve'],
  fontPolicy:{basis:'reference',families:[F],referencePath:input,referenceSha256:evidence.source_files.ppt.sha256},
  requiredNativeChartOwnerSlides:[4,8],materializeLiteralChartWorkbooks:true,
  chartSources:{'ppt/slides/charts/chart1.xml':'Frozen M1_four_definitions_and_substate_benchmark.csv; RNA percent detection, C2 and GZMK reference; chart values rounded to 6 decimals',
   'ppt/slides/charts/chart2.xml':sourceTable+'; C2pure_ADT_IL7R.1; 25 donors; chart values rounded to 6 decimals, statistics use original precision',
   'ppt/slides/charts/chart3.xml':sourceTable+'; C2b_ADT_IL7R.1; 23 donors; chart values rounded to 6 decimals, statistics use original precision'},
  verifyArtifactToolImport:true,receiptPath:BUILD+'/validation.json'
 });
 console.log(JSON.stringify(result));
}
