from pathlib import Path
import json,html,re
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SEPARATION_DIAG_v1/run01';D=RUN/'remote';R=ROOT/'reports/罗论文分离原因诊断_20261023_v1'
g=pd.read_csv(D/'global_highdim_metrics.csv').set_index('space');u=pd.read_csv(D/'umap_metrics.csv');s=pd.read_csv(D/'adjacent_marker_summary.csv')
def mdtable(d):
 return '|'+ '|'.join(d.columns)+'|\n|'+'|'.join(['---']*len(d.columns))+'|\n'+'\n'.join('|'+ '|'.join(map(str,row))+'|' for row in d.itertuples(index=False,name=None))
us=u[u.kind=='global'][['id','cluster_silhouette','same_new_cluster','cosine_highdim_k20_recall']].copy()
for c in us.columns[1:]:us[c]=us[c].map(lambda x:f'{x:.4f}')
us.columns=['固定配置','二维轮廓系数','二维同簇k20比例','对应高维cosine k20保留率']
sm=s[['pair_id','cluster_a','cluster_b','matched_batches','matched_sources','non_ribo_mito_genes_passing','panel_genes_passing']].copy()
for c in ['cluster_a','cluster_b']:sm[c]=sm[c].str.replace('LUO_V1_','')
sm.columns=['配对','簇A','簇B','匹配批次','来源数','非核糖体/线粒体基因通过数','37个面板marker通过数']
report=f'''# 聚类为何相邻：受控诊断结果

2026-10-23 · LUO_SEPARATION_DIAG_v1/run01。环境模拟预检通过后完成真实计算；旧对象、旧图、旧标签均保留。先看[六组参数对照](../../results/figures/LUO_SEPARATION_DIAG_v1/01_六组固定UMAP对照.png)和[Harmony前后来源图](../../results/figures/LUO_SEPARATION_DIAG_v1/02_Harmony前后与来源.png)。

## 本次能给出的答案

**当前证据更支持：这套输入及特征表示下，多个CD8簇的边界本来就较弱；来源/样本差异明显影响上游邻居结构，UMAP参数再改变局部紧致度。未发现“某一个画图参数设错”能解释全部拥挤，也不能判定样本质量差。** Harmony确实改变很大，但本轮不支持把持续相邻单独归罪于Harmony；也未证明它没有损失任何生物信号。

**与罗论文不是零差别复现。** 数据队列和细胞入口不同；未报告参数由我们固定；软件版本不同；聚类与Harmony的实际顺序尚不知是否一致。对齐了LogNormalize、2,000HVG、30PC、Harmony、Python UMAP等已报告框架，不能把框架一致写成全部细节相同。逐条证据见[一致性核查](罗论文逐项一致性核查.md)。

## 哪一步影响了什么

|被检查的环节|已验证的结果|本轮可支持的判断|
|---|---|---|
|Harmony前后的高维结构|精确欧氏k20邻居重叠21.52%；同来源邻居99.10%→83.83%；同sample_batch邻居52.31%→8.12%|Harmony大幅重排了来源/样本相关结构；校正前的岛屿不能直接视作更清楚的细胞类型|
|固定13簇的高维几何|同簇近邻61.94%→77.53%；30维轮廓系数0.0281→0.0528|当前簇在Harmony空间更集中，但簇来自该Harmony图，存在选择偏向，不能据此宣布整合更正确|
|来源内部|五来源全部计算内部指标；四个n≥100来源独立重嵌入后，主要簇仍交错/相邻|不是仅因把五来源叠在一张图上才出现连续主体；单来源并未普遍恢复为13座孤岛|
|样本内部|49个sample_batch全保留；36个满足轮廓系数条件；Harmony前中位0.0467，后0.0534；21个升高、15个降低|样本内部的簇间几何分离也有限，方向不一致；不能说Harmony对每个样本都改善或都破坏|
|UMAP min.dist|固定n30，0.3→0.1→0：二维轮廓系数0.2582→0.3039→0.3363，同簇近邻79.73%→82.10%→83.61%|减少min.dist确实使簇更紧、部分边界/缝隙更明显，但主簇仍相接；标签与高维表达没有因此改变|
|UMAP邻居数|固定min.dist0.3，n15/n30/n50：二维轮廓系数0.2622/0.2582/0.2615|这三组邻居数改变布局，未带来主簇全面分离；没有证据支持继续为了空隙追加参数|
|相邻簇表达|八对均有全基因描述差异；C1−C3的37 marker面板仅SELL通过，C2−C5无面板基因通过|不同簇的可解释程度不同。相邻不等于完全相同；计算簇也不自动等于独立细胞类型|
|深度与生物信号保真|维度1与nFeature相关PCA0.652、Harmony0.540；36个非恒定marker中30个邻域表达差略增，6个下降|有需要警惕的深度关联和混合代价；不能只凭混得更匀确认无过校正，也不能凭这些关联认定质控失败|

因果范围：本轮隔离了“相同PCA是否经Harmony”和六个固定UMAP配置的影响，没有同时隔离HVG选择、PCA维数、Harmony强度、聚类resolution、QC入口或软件版本。因而可以定位已测试步骤的影响，不能给出一个涵盖所有潜在因素的唯一原因，或证明这些细胞在所有合理方法下都无法分开。

## 输入、环境和比较方法

固定父任务16,323个KEEP CD8细胞、13,777基因、13个新簇。五来源细胞数依次为GSE131778 282、GSE184073 382、GSE198750 2,281、GSE314596 13,330、GSE317680 48。GSE314596占81.66%，来源和组织/疾病/技术因素可能纠缠，不能把所有来源差异归为纯技术批次。49个sample_batch不是49个已确认的独立患者，含合池和未解析供者身份。

复用已验证任务环境，未升级共享环境。真实包加载、R稀疏计数样本聚合的独立手算验证、六组合成UMAP和双进程入口预检全部成功，预检未读真实RDS；正式R阶段只读取一次父RDS。实际R4.5.3、Seurat5.6.0、Harmony2.0.5、Python3.12.3、umap-learn0.5.12；更多依赖、路径、版本及源码哈希在[预检回执](../../results/LUO_SEPARATION_DIAG_v1/run01/remote/preflight.json)、[R环境](../../results/LUO_SEPARATION_DIAG_v1/run01/remote/R_environment.csv)和[配置](../../results/LUO_SEPARATION_DIAG_v1/run01/config.json)。

资源固定总4 CPU、24GiB地址空间上限。两UMAP进程各1个Numba/BLAS线程，指标计算最多4线程；R聚合与UMAP阶段顺序运行，避免嵌套超配及重复加载大对象。seed=20260827，cosine、500epochs、spectral初始化；没有事后挑种子或扩大参数网格。计算与预检exit均0；38个真实嵌入全部完成。

高维比较使用对应30维坐标的精确Euclidean k20，排除自己；小群k=min(20,n−1)。轮廓系数先排除少于5细胞的簇，剩余至少50细胞且至少两簇才计算，最多固定种子抽4,000细胞。该系数是当前标签的几何描述，非生物学真值或显著性检验。UMAP邻域保留率与其对应高维输入的cosine k20比较；不能把它与欧氏指标混为同一量。

四个来源、28个sample_batch的独立UMAP，均从同一全局PCA30取对应细胞后重新建立UMAP邻域/嵌入，没有跨样本Harmony，但也**没有在每个子集重选HVG和重算PCA**。这限定了“样本内部仍难分”的适用范围。GSE317680不足来源门槛100；21个样本低于样本门槛200未另画UMAP，仍保留数值表。13个sample_batch轮廓系数为NA；其中四个单细胞样本无邻居，引发NumPy空均值警告，已核对为定义上不可计算并保留NA，非计算失败或0值。

## 六组配置完整结果

{mdtable(us)}

基线重新运行与父任务UMAP的Procrustes差异约4.9×10⁻²⁹，可视为数值复现。所有图使用同一簇配色、点大小、透明度及固定随机绘图顺序，横纵轴等比例；每个嵌入独立定范围，不能直接比较绝对坐标距离。没有移动点坐标制造间距。min.dist=0只作为预定诊断之一，不被选作新主结果。

## 相邻簇marker检验到底说明什么

先按Harmony高维k20图的两方向跨簇邻居比例均值，冻结连接最强的八对，而非按看起来最容易解释的基因挑簇。RNA原始counts按sample_batch×cluster相加，再计算log2(CPM+1)；每个匹配批次两簇均至少10细胞，配对差A−B。描述筛选同时要求至少3个匹配批次、中位差绝对值≥0.5、同方向比例≥75%、至少一簇总体检出率≥10%。不做细胞级显著性检验，不称独立供者重复验证，也不做疾病差异分析。

{mdtable(sm)}

C1−C3：25个匹配批次，面板仅SELL达到条件；全基因中仍有685个非核糖体/线粒体基因通过。C2−C5：30个匹配批次，面板0个通过，但全基因319个通过，差异较大的基因包括HSPA2、ATF3、NR4A3等。这提示仅用经典状态marker不足以解释两簇的拆分，可能涉及状态/应激或技术相关变化；本轮没有进一步证实具体机制，也没有据此合并簇。

C0−C6的面板有10个基因通过，包括TCF7、IL7R、GZMB、NKG7等，说明靠近的簇可以仍有一致方向的表达差异。C1−C9及C0−C9的匹配批次全部来自GSE314596，不能扩写为跨来源重复证据。全部13,777基因的效应、检出率和方向一致性均保留，不能把数百个通过基因称作“数百个显著marker”。分簇和差异描述来自同一数据，含选择偏向；簇间深度差也需要纳入解释。

CD4虽在基因矩阵中，但当前输入的表达全为0，标准差为0，所以邻域标准化差异记NA；这不是CD4污染已排除的证明。绘图热图没有把NA伪造为有测量精度的差异。

原始依据：[相邻对](../../results/tables/LUO_SEPARATION_DIAG_v1/adjacent_pairs.csv)、[全部基因](../../results/tables/LUO_SEPARATION_DIAG_v1/adjacent_marker_all_genes.csv)、[每批次面板差值](../../results/tables/LUO_SEPARATION_DIAG_v1/adjacent_panel_by_batch.csv)、[深度摘要](../../results/tables/LUO_SEPARATION_DIAG_v1/adjacent_depth_summary.csv)。

## 文献带来的判断

其他研究使用MNN、CCA/tSNE、不同细胞层级、CITE-seq参考和TCR/实验等不同证据，不能抽出一个“通用拉开参数”。具体方法、公开代码入口和未取得的补充参数见[文献方法对照](文献方法对照.md)。罗论文PDF56还明确记录少量TCF7高表达细胞未能形成独立聚类；论文方法本身也不保证任何输入都产生孤岛。

## 已验证、待验证与下一步

**已验证**：环境链路、固定输入的全部对照计算、八对描述性marker对比、旧父对象前后SHA相同、基线UMAP复现、上述图表数值。本地85项远端导出逐文件SHA核验；父任务九项冻结导出在远端开始/收集及本地末次检查保持一致。24个图件为12张PNG和对应PDF，正式表格19份；最终核验另见交付回执。

**待验证**：作者原始执行顺序及未报告参数；Harmony是否对特定生物状态过校正；HVG/深度/应激对某些相邻簇的独立贡献；新13簇的正式生物学命名和跨独立供者支持。不能写成已经证明样本差、已消除批次或已证明13个真实离散状态。

**建议下一步进行什么（尚未执行）**：优先复核C1–C3、C2–C5这两对的全基因信号是否主要由深度、应激或可信状态差异支撑，再决定是否需要预定义的上游敏感性试验；保留现有主结果及全部六组对照。若要严格复现罗论文，应先明确要复现哪幅人源图及其对应输入，并取得作者调用或原代码，不能以现在不同的输入要求图形一模一样。本轮到此停止，不自动换聚类、合并簇或增加参数。
'''
(R/'诊断结论与方法.md').write_text(report,encoding='utf-8')

# Local report renderer for the constrained headings/paragraphs/tables used here.
def inline(t):
 t=html.escape(t)
 t=re.sub(r'\[([^\]]+)\]\(([^)]+)\)',lambda m:f'<a href="{m[2]}">{m[1]}</a>',t)
 t=re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',t)
 return re.sub(r'`([^`]+)`',r'<code>\1</code>',t)
def render_md(md):
 lines=md.splitlines();out=[];i=0
 while i<len(lines):
  line=lines[i].strip()
  if not line:i+=1;continue
  if line.startswith('|'):
   rows=[]
   while i<len(lines) and lines[i].strip().startswith('|'):
    cells=lines[i].strip().strip('|').split('|')
    if not all(re.fullmatch(r'[:\-\s]+',c) for c in cells):rows.append(cells)
    i+=1
   out.append('<div class="table"><table>'+''.join('<tr>'+''.join(f'<{("th" if n==0 else "td")}>{inline(c)}</{("th" if n==0 else "td")}>' for c in row)+'</tr>' for n,row in enumerate(rows))+'</table></div>');continue
  m=re.match(r'^(#{1,3}) (.*)',line)
  if m:out.append(f'<h{len(m[1])}>{inline(m[2])}</h{len(m[1])}>')
  else:out.append('<p>'+inline(line)+'</p>')
  i+=1
 return '\n'.join(out)
manifest=json.loads((R/'figure_manifest.json').read_text(encoding='utf-8'));figs=[x for x in manifest if x['path'].endswith('.png')]
cards=[]
for i,x in enumerate(figs):
 rel='../../results/figures/LUO_SEPARATION_DIAG_v1/'+Path(x['path']).name
 cards.append(f'<details id="figure{i+1}" {"open" if i<2 else ""}><summary>{html.escape(x["title"])}</summary><a href="{rel}"><img src="{rel}" alt="{html.escape(x["title"])}" loading="lazy"></a><p><a href="{rel[:-4]}.pdf">下载PDF</a> · <a href="{rel}">查看原尺寸PNG</a></p></details>')
css='body{font:17px/1.8 "Microsoft YaHei",sans-serif;color:#203047;background:#f4f6f8;margin:0}main{max-width:1280px;margin:auto;background:white;padding:30px 42px}h1{font-size:29px}h2{margin-top:36px;border-bottom:2px solid #d9e3ef;padding-bottom:8px}a{color:#2463a4}nav{padding:16px;background:#eaf1f8;border-radius:10px;position:sticky;top:0;z-index:2}img{display:block;width:100%;height:auto}table{border-collapse:collapse;font-size:15px;width:100%}th,td{border:1px solid #d6dfe8;padding:9px;text-align:left;vertical-align:top}th{background:#edf3f9}tr:nth-child(even){background:#fafbfc}.table{overflow:auto}details{border:1px solid #d5dfe9;border-radius:10px;margin:20px 0;padding:16px}summary{cursor:pointer;font-size:20px;font-weight:600}strong{color:#203f66}code{background:#eef2f5;padding:2px 5px} .lead{font-size:20px;background:#eff5fa;border-left:5px solid #356eaf;padding:20px} @media(max-width:700px){main{padding:15px}nav{position:static}}'
page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文分离原因诊断</title><style>'+css+'</style><main>'
page+='<h1>为什么这些CD8簇仍然相邻？</h1><nav><a href="#plots">对照图</a> · <a href="#findings">诊断结果</a> · <a href="#luo">是否严格一致</a> · <a href="#literature">其他论文与代码</a></nav>'
page+='<p class="lead">已完成先预检、再计算。Harmony明显重排样本相关结构；降低min.dist让簇更紧，但主簇仍相接。来源和样本内部也未恢复为完全分离的13座小岛。现有证据不能归结为单个参数错误或样本质量差。</p><p><strong>与罗论文不是“没有差别”：输入、筛选和未报告参数均存在差异。</strong> 旧结果全部保留，本轮未替换主图、标签或细胞集合。</p>'
page+='<section id="plots"><h2>全部图件（点击展开）</h2>'+''.join(cards)+'</section><section id="findings">'+render_md(report)+'</section>'
for anchor,file in [('luo','罗论文逐项一致性核查.md'),('literature','文献方法对照.md')]:page+=f'<section id="{anchor}">'+render_md((R/file).read_text(encoding='utf-8'))+'</section>'
page+='<p>记录：<a href="诊断结论与方法.md">结论Markdown</a> · <a href="交付核验回执.json">交付核验回执</a> · <a href="执行日志.md">执行日志</a></p></main></html>'
(R/'00_原因诊断与对照图.html').write_text(page,encoding='utf-8')
print('REPORT_WRITTEN')
