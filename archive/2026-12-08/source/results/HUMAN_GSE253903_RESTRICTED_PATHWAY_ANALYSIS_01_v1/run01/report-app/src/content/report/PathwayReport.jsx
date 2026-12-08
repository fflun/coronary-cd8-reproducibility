import React from 'react';
import { DataComponent, EvidenceChart, ReportSection, RichNarrative, useDataApp } from '../../data-app-public.jsx';
export function PathwayReport(){
 const {snapshot,appTitle}=useDataApp();
 const rows=snapshot.queries['primary-pathways'].rows;
 return <article className="report-content" aria-label="受限通路分析报告">
  <header className="report-hero"><h1>{appTitle}</h1></header>
  <ReportSection id="pathway-summary" queryId="primary-pathways" title="主要结论" sourceRows={rows} showHeading={false}>
   <RichNarrative id="pathway-summary:body" value={'## 主要结论\n\nGSE253903的C1混合背景中，28项可检验Hallmark有4项达到主分析BH FDR<0.05，且均在7次逐患者剔除及深度敏感性中保持方向。只有MYC TARGETS V1在深度敏感性中仍达到FDR<0.05。\n\n这是固定853基因、7患者内候选—参照差异的方向性支持，不是Tpex身份、功能实验或疾病机制验证。'} />
  </ReportSection>
  <EvidenceChart id="pathway-nes" queryId="primary-pathways" title="4项主要Hallmark：正向为候选较高" rows={rows} sourceRows={rows} height={340} spec={{type:'horizontalBar',x:'pathway',y:'NES',valueDecimals:3,stackable:false,xLabel:'NES',colors:['#245982']}} />
  <DataComponent id="pathway-stability" queryId="primary-pathways" title="方向稳定不等于每次都显著" kind="table" sourceRows={rows} displayRows={rows}>
   <div style={{overflowX:'auto'}}><table data-reviewed-rows style={{width:'100%',fontSize:'14px',borderCollapse:'collapse'}}><thead><tr>{['Hallmark','主NES','主FDR','LOO同向','LOO显著','深度FDR'].map(x=><th key={x} style={{padding:10,textAlign:x==='Hallmark'?'left':'right'}}>{x}</th>)}</tr></thead><tbody>{rows.map(r=><tr key={r.pathway}>{[r.pathway,r.NES.toFixed(3),r.FDR.toFixed(4),`${r.LOO_same}/7`,`${r.LOO_FDR05}/7`,r.depth_FDR.toFixed(4)].map((v,j)=><td key={j} style={{padding:10,textAlign:j===0?'left':'right',borderTop:'1px solid var(--border)'}}>{v}</td>)}</tr>)}</tbody></table></div>
  </DataComponent>
  <ReportSection id="pathway-interpretation" queryId="primary-pathways" title="解释边界" sourceRows={rows} showHeading={false}>
   <RichNarrative id="pathway-interpretation:body" value={'## 以命中基因解释，而非照搬通路名称\n\nMYC TARGETS V1的leading edge富含核糖体、翻译与RNA处理相关基因；不能据此认定MYC功能或增殖能力提高，深度及RNA组成效应仍未排除。\n\nALLOGRAFT REJECTION、COMPLEMENT和INTERFERON GAMMA RESPONSE为负向。命中包括GZMA、CCL4、HLA相关分子及蛋白处理基因，不能写成移植排斥或补体功能受到抑制。三个负向集合共享部分leading-edge基因，不能当成三次独立验证。\n\nReactome与GO BP均保持次级探索地位；4个上调基因的ORA未获得稳定富集，统计能力不足，不代表上调程序不存在。'} />
  </ReportSection>
  <ReportSection id="pathway-methods" queryId="primary-pathways" title="方法与下一步" sourceRows={rows} showHeading={false}>
   <RichNarrative id="pathway-methods:body" value={'## 方法与停止边界\n\n固定143候选/467参照、7位患者及原配对DE；排序为sign(logFC)×sqrt(QLF)。MSigDB 2025.1.Hs，交集10–300基因，GSEApy 1.3.1 multilevel，每数据库独立BH。未重新拟合DE或读取表达矩阵。完整CSV、leading-edge、ORA与9组敏感性结果保存在正式项目证据包。\n\nGSE246315仅支持固定19基因模块在作者naive与GZMK效应记忆背景中的方向，不验证本次具体通路。本任务已完成计算并停止；下一步仅建议统筹验收和论文措辞整理，不自动开展任何新分析。'} />
  </ReportSection>
 </article>;
}
