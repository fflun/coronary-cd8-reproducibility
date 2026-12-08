import React from 'react';
import { EvidenceChart, DataComponent, DataTable, ReportSection, RichNarrative, SortableItem, SortableRegion, useDataApp } from '../../data-app-public.jsx';
const names={memory_progenitor_associated:'记忆/前体相关',effector_memory:'效应记忆',cytotoxic:'细胞毒',exhaustion_associated:'耗竭相关',cycling:'增殖'};
const blocks=['programs','candidates','sources','context','sensitivity','metadata'];
export function ReportContent(){
 const {snapshot,visible,appTitle,canEdit,mode,setAppTitle}=useDataApp();
 const rows=id=>snapshot.queries[id].rows;
 const layers=rows('layers'), programs=rows('programs');
 const bars=layers.map(r=>({...r,clusterLabel:'C'+r.cluster,A:r.A_strong_pattern_candidate,B:r.B_intermediate_pattern_candidate}));
 const programRows=layers.map(r=>{const a={cluster:'C'+r.cluster,n:r.n_core};programs.filter(x=>x.cluster===r.cluster).forEach(x=>a[x.program]=x.median_score);return a;});
 const sections=[
 {id:'programs',query:'programs',title:'冻结七群的程序中位数',text:'## 1. 五个 RNA 程序：描述状态，不重命名细胞\n\n25 个指定 marker 全部可评分。原 normalized-expression 按固定 core 基因均值/SD 标准化后等权平均，不是 AddModuleScore。跨程序大小不能当成绝对生物活性。C5 cycling 仍为状态叠加。',
  display:programRows,columns:[{field:'cluster',label:'群'},{field:'n',label:'细胞'},...Object.entries(names).map(([field,label])=>({field,label,renderCell:v=>Number(v).toFixed(2)}))]},
 {id:'candidates',query:'layers',title:'候选模式分散在既有群内',text:'## 2. 312 个 A/B 模式候选，不是 312 个 Tpex\n\n固定规则要求 memory 多基因信号、相对高分及低 GZMB/FGFBP2，按同 GSM 的 Q75/Q50 判定。A 中 64/90 来自 C1，A+B 中 155/312 来自 C1，但不把 C1 整群视为候选。普通 naive/Tcm、ordinary memory 与激活记忆仍是竞争解释；筛选 marker 的再次高表达只是内部一致性。',
  display:bars,spec:{type:'bar',x:'clusterLabel',y:'A',fields:['A','B'],legend:{labels:{A:'A 较强模式候选',B:'B 中间模式候选'}},valueDecimals:0,yLabel:'细胞数'}},
 {id:'sources',query:'sources',title:'逐 GSM 的 A+B 模式候选数',text:'## 3. 来源与深度限制仍在\n\nA 覆盖 10 个来源，A+B 覆盖 12 个；最大来源 GSM8029970 占 71/312（22.76%）。来源内分位规则本身影响分布，不能把多来源命中当独立验证。GSM 尚非已核患者键；memory 分数与 log-depth 的相关为 0.3554。\n\nC2/C3/C4 最大来源占比分别为 85.64%、66.01%、74.27%。C2 的 memory/effector 方向各仅 3/7 可比较来源一致；C3 effector-memory 上升为 6/6，C4 为 2/6。保留来源限制，不据此删群。',
  display:rows('sources'),spec:{type:'bar',x:'gsm',y:'n_A_plus_B',valueDecimals:0,yLabel:'A+B 细胞数',stackable:false}},
 {id:'context',query:'context',title:'三基因共检出仅作描述',text:'## 4. Tpex 相关语境：4 个观测，不是阳性名单\n\nTCF7、PDCD1、TOX 三者 RNA 共检出 4 个，其中 A/B 层内 2 个。这不等于 4 个 Tpex，未检出也不排除真实状态。连续分数没有阳性 cutoff；零检出因分位 ties 可能有非零分数，因此分数不是共表达概率。没有新增蛋白或功能认证。',
  display:rows('context'),columns:[{field:'cluster',label:'群'},{field:'n',label:'Core'},{field:'n_triple_detected',label:'三基因共检出'},{field:'n_triple_A_or_B',label:'其中 A/B'}]},
 {id:'sensitivity',query:'sensitivity',title:'Extended − core 中位变化',text:'## 5. Extended 敏感性：固定基线、嵌套集合\n\nCore 2,698 与 extended 4,088 使用同一基因均值/SD，共同细胞分数最大差为 0。总体中位位移较小，但未预定义等价界值，不能宣布正式等价或稀有候选稳定。Extended-only 1,390 未转移群标签、未筛新候选。',
  display:rows('sensitivity'),columns:[{field:'program',label:'程序',renderCell:v=>names[v]},{field:'max_abs_shift',label:'最大绝对位移',renderCell:v=>Number(v).toFixed(4)},{field:'median_shift',label:'来源中位位移',renderCell:v=>Number(v).toFixed(4)}]},
 {id:'metadata',query:'metadata',title:'元数据覆盖，不代替患者独立性',text:'## 6. 疾病比较停在准备阶段\n\n12 个 GSM 的症状标签为 6 对 6，两组都是颈动脉斑块患者，无症状不是健康对照。患者连接键、pooling、技术重复及处理批次未闭合。本轮没有症状检验、DE 或 pseudobulk。下一步仅建议先核实 source→患者/池/技术单位，再决定患者级比较能否执行。',
  display:rows('metadata'),columns:[{field:'field',label:'字段'},{field:'n_recorded_nonplaceholder',label:'有记录'},{field:'n_unknown_or_unconfirmed',label:'未知/未确认'}]}
 ];
 return <article className="report-content" aria-label="GSE253903 Phase C-D scientific report">
 <header className="report-hero"><h1 data-data-app-title contentEditable={canEdit&&mode==='edit'} suppressContentEditableWarning onBlur={canEdit&&mode==='edit'?(e)=>setAppTitle(e.currentTarget.textContent.trim()||appTitle):undefined}>{appTitle}</h1>
 <RichNarrative id="cd:lead" className="report-deck" value="Phase C–D 已完成。2,698 个冻结 CD8 core 中，获得 A 类 90、B 类 222 个 RNA 模式候选；支持探索性描述，不构成 stem-like 或 Tpex 身份认证。"/></header>
 <ReportSection id="cd-summary" queryId="layers" sourceRows={layers} title="范围" showHeading={false}><RichNarrative id="cd:summary" value="**入口与七群分区未改变。** 效应样模式 1,114、未决 1,252、C6 混合 RNA 解释 HOLD 20。C6 保留在 core，不因评分高而转为目标候选。未重跑 QC、标准化、UMAP 或聚类；未开展症状比较、冠脉合并或 Mouse 分析。"/></ReportSection>
 <SortableRegion id="cd:sections" authoredOrder={blocks.map(x=>'cd-'+x)} variant="stack" label="Phase C-D evidence" className="report-sortable-sections">
 {sections.map(s=>visible('cd-'+s.id)&&<SortableItem key={s.id} id={'cd-'+s.id} kind={s.spec?'chart':'table'} label={s.title}>
 <ReportSection id={'cd-'+s.id+'-notes'} queryId={s.query} sourceRows={rows(s.query)} title={s.title} showHeading={false}><RichNarrative id={'cd:'+s.id} value={s.text}/></ReportSection>
 {s.spec?<EvidenceChart id={'cd-'+s.id} queryId={s.query} title={s.title} rows={s.display} sourceRows={rows(s.query)} spec={s.spec} height={320}/>:
 <DataComponent id={'cd-'+s.id} queryId={s.query} kind="table" title={s.title} sourceRows={rows(s.query)} displayRows={s.display}><DataTable rows={s.display} columns={s.columns} searchable={false} caption={s.title}/></DataComponent>}
 </SortableItem>)}</SortableRegion>
 <RichNarrative id="cd:methods" value="## 方法与交付边界\n\n复用已核逐细胞 RNA 导出，原 RDS 未读取或改写。8 组科研图已以 PNG/PDF 留档；逐细胞表、阈值、基线、source-aware 表与代码均可追溯。探索层完成不代表 Tpex 身份通过；冠脉 127/473 和 Mouse 冻结结果不变。"/>
 </article>;
}
