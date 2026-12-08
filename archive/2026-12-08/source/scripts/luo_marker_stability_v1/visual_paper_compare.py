"""Read-only comparison page using existing figures at their original aspect ratios."""
from pathlib import Path
import json,hashlib,html,os
from html.parser import HTMLParser
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/聚类紧密程度与论文原图对照_20261023_v1'
OUT.mkdir(exist_ok=False)
assets={
 'ours':'results/figures/LUO_UPSTREAM_RECOMPUTE_v1/07_新UMAP单图.png',
 'nine':'results/figures/LUO_UPSTREAM_SENSITIVITY_v1/03_各分支新簇着色.png',
 'luo3':'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_03.png',
 'luo11':'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_11.png',
 'luo12':'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_12.png',
 'luo18':'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_18.png',
}
manifest=[dict(path=v,sha256=hashlib.sha256((ROOT/v).read_bytes()).hexdigest(),bytes=(ROOT/v).stat().st_size) for v in assets.values()]
text='''# 我们的聚类是否比论文“太紧”——原图定向对照

2026-10-23。只读比较，未运行新聚类/UMAP、未改变注释、未修改任何旧结果。

结论：我们的中央主团块确实紧，颜色边界多、空隙少，作为展示13个相互独立亚群的图，说服力不足；但不能从这点判定方法错、样本差或所有簇都不可靠。与罗论文较分散的小鼠T/NK图相比，我们确实更紧；与罗论文的人颈动脉CD8相关图及其他人斑块T细胞图相比，“大团块内多个相邻区域，外围少数小岛”的形态并不罕见。这是对所列原图的目视判断，不是对所有文献的系统统计结论。

## 已验证：逐图观察

|图件|直接看到的形态|比较边界|
|---|---|---|
|我们Harmony30，13簇|C0/C1/C2/C3/C4/C5/C6等组成连续主团块；C7位于下方突出区域，仍与主体相连；C8/C11/C12等外围群更孤立|不是13个孤岛，也不是所有群毫无区分；C编号只属于该版|
|我们Harmony40/50|主团块依然连续；颜色和边界变化，并未全面拉开|50PC减少簇数不自动代表质量改善|
|我们SCT+来源RPCA30/40/50|局部区域或边缘突出程度改变，主体仍连接；17/19/18个簇未变成同等数量的独立岛|与sample_batch Harmony还存在整合单位、归一化和特征差异，不能只归因于RPCA|
|罗图3.3A/C，PDF40／正文24|多个T/NK大区更分散；CD8的naive、Tcf7hi、Tcf7lo局部仍相邻连接|小鼠T/NK含CD4、CD8、NK、DP等；不是人CD8-only的同级比较|
|罗图3.11A，PDF50／正文34|人颈动脉图0/1/2/3形成相邻主团块；4/5偏边缘，6/7/8等较分散|更接近当前人源谱系内展示，但血管床、队列和细胞入口不同|
|罗图3.12A，PDF51／正文35|人冠脉0/1/2连成大团；3等另成区域，少数小簇远离|局部比我们更有空隙，但同样不是九群完全分离；GSE196943不是本次五来源冻结输入|
|罗图3.18A，PDF59／正文43|全组织图大类分开；随后CD8五簇和归纳的三个状态主体仍连接|同一张图已说明全组织大类和CD8内部不能用同一空隙标准|
|Slysz等，JCI Insight 2023，图7A|GZMK+与GZMH+两群CD8（1/2）相邻连接；CD4等也在中心区域，B/NK等更独立|包括多类淋巴细胞，只有两个CD8标记类别；不能直接要求我们的13个计算簇达到它大类之间的空隙|

## 当前结果如何解释

“画面紧”已经确认；“紧到说明分析不合格”没有得到证实。要担心的是具体边界有没有可重复marker与样本支持，不能用图上空隙代替这项核查。我们目前支持的表述是：若干可重复表达程序位于连续的CD8主团块内，部分计算边界仍不稳定。不能把13个计算簇直接写成13种已确定的独立细胞类型，也不能把它们全部合成一个群。

最新已完成的稳定性审核支持保留TCF7/LEF1/CCR7群：三版共同核心1026细胞，H30 C7对其余12簇均有核心三基因的样本内差异。这是表达与内部重复支持，不要求二维上必须断开。约96%来自GSE314596，独立供体和跨来源重复仍不足。C1/C3、C4/C10、C9等边界则需保留不确定性。

过去的固定UMAP参数对照已显示，减小min.dist能改善视觉紧致度和部分缝隙，却没有让主团块全面断开。Harmony30/40/50与SCT/RPCA均仍有连续主体，所以目前不能把问题归结为一个画图参数；也不能由这些对照证明所有剩余连续性都是生物学。此前单来源/样本内部对照沿用全局PCA，未在每个子集重新选择特征，因此也不是最终排除上游限制的证据。

## 文献与范围

罗仁飞论文：本地87页原文及现有原图提取件，本轮重新目视图3.3、3.11、3.12、3.18；没有声称本轮再次全文重读。

Slysz等原始研究图7：https://insight.jci.org/articles/view/171359/figure/7 。本轮通过期刊图页与浏览器实际显示核对图7A。图7原图及图注对应颈动脉/股动脉淋巴细胞比较；不把图中B/NK分离当成CD8内部的分离。

Depuydt等（Circulation Research, 2020，DOI10.1161/CIRCRESAHA.120.316770）：https://pmc.ncbi.nlm.nih.gov/articles/PMC7641189/ 。本轮核对公开正文记录和既存全文导出：全组织展示为tSNE；CD8分析描述3个亚类，图在补充图V。未成功取得并目视该补充图，因此不对它的空隙大小作结论。

访问限制：若干PMC/期刊图页及PDF读取遇到验证码、403或超时；没有绕过，没有把检索摘要或图像搜索自动说明当成已目视图证据。只将实际看见的图纳入视觉判断。

没有作者源坐标、同一输入与完整参数，不能给出“比论文紧多少倍”的数字。这里保留原图比例，不拉伸、不移点、不重新嵌入；不同图的坐标范围、点密度和标注粒度不同，图上厘米和UMAP轴范围不可当作统一距离标尺。

待验证：C1/C3、C4/C10等边界中深度/来源/状态因素的相对贡献，GSE314596供体身份，以及目标群的独立来源重复。

建议下一步进行什么：先依据已完成的marker审核确定展示层级，用“主要表达状态 + 必要子状态”解释现有图；暂不继续以拉开全部簇为目的调参。本次未实施分组、改名、合并或任何新计算。
'''
(OUT/'原图比较结论.md').write_text(text,encoding='utf-8')
def rel(p):return os.path.relpath(ROOT/p,OUT).replace('\\','/')
def fig(key,title,caption):return f'<figure><h3>{html.escape(title)}</h3><a href="{rel(assets[key])}"><img src="{rel(assets[key])}" alt="{html.escape(title)}"></a><figcaption>{html.escape(caption)}</figcaption></figure>'
css='body{font-family:Microsoft YaHei,sans-serif;max-width:1450px;margin:30px auto;padding:0 24px;line-height:1.85;color:#173044;background:#f4f7f9}h1{font-size:28px}h2{margin-top:35px}a{color:#096a98}.pair{display:grid;grid-template-columns:1fr 1fr;gap:20px}figure{margin:0 0 20px;padding:18px;background:white;border:1px solid #dce5ec;border-radius:8px}img{width:100%;height:auto}figcaption{font-size:14px;color:#526a7b}.key{background:#e4f0f5;padding:20px;border-left:5px solid #267290}table{border-collapse:collapse;background:white}td,th{border:1px solid #ccd9e2;padding:12px;vertical-align:top}@media(max-width:900px){.pair{grid-template-columns:1fr}}'
body='<h1>我们的聚类是否比论文“太紧”？</h1><p>2026-10-23 · 原图目视比较 · 未重算、未改注释、旧结果保留</p><div class="key"><b>判断：我们的中央主团块确实紧，但没有证据把“紧”直接判成分析失败。</b><br>比罗的小鼠T/NK大类图更紧；与罗的人源CD8相关图、JCI的人斑块淋巴细胞图相比，主团块相连并非我们独有。重点应放在具体边界和marker支持。</div>'
body+='<h2>先看更接近的比较：人源冠脉</h2><div class="pair">'+fig('ours','我们：Harmony30／13个冻结计算簇','C7在主团块下方突出，仍相连；若干外围群较孤立。')+fig('luo12','罗图3.12：人冠脉／9簇','PDF51，正文35：0/1/2仍连成主体，3等更分开。注意：本图不是与我们相同输入。')+'</div>'
body+='<h2>罗的人源图也有连续主体</h2><div class="pair">'+fig('luo11','罗图3.11：人颈动脉','PDF50，正文34：0/1/2/3等在主团块相邻。')+fig('luo18','罗图3.18：全组织 → CD8五簇 → 三状态','PDF59，正文43：全组织大类分开，CD8内部主体仍连接。')+'</div>'
body+='<h2>为什么小鼠主图看起来分得更开</h2>'+fig('luo3','罗图3.3：小鼠T/NK层级','PDF40，正文24：包含CD4、CD8、NK、DP等不同大类；不能直接拿其大类空隙衡量我们CD8-only内部13簇。')
body+='<h2>其他论文：原图而非只看文字说明</h2><p><a href="https://insight.jci.org/articles/view/171359/figure/7">Slysz等，JCI Insight，图7原图与图注</a>：浏览器实际目视可见，GZMK+与GZMH+两个CD8区域（1/2）相邻连接；较独立的区域包括B/NK。它采用不同的细胞全集及更粗的CD8标注粒度，因此只作形态参考。</p><p>Depuydt等的CD8图位于补充图V，本轮未成功目视，不用它证明疏密。<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7641189/">原文</a>。</p>'
body+='<h2>我们九组图：问题并未因换上游而全部消失</h2>'+fig('nine','已完成的九组上游对照','各面板为原结果；编号只在面板内部有效。SCT/RPCA也仍有连续主体。')
body+='<h2>已验证、待验证与下一步</h2><p>已验证：本页原图的视觉形态；先前marker审核支持目标群稳定存在（1026个三版共同核心），但不要求它在二维上完全断开。约96%来自一个来源，独立供体/跨来源支持仍有限。</p><p>待验证：哪些较弱边界来自状态、来源或深度。不能把13簇直接写成13种确定的独立细胞类型，也不能因相连就全部合并。</p><p>建议下一步：按已有marker证据确定“主要状态 + 子状态”的展示层级，先不继续为把全部群拉开而调参。本次没有实施归并。</p>'
body+=f'<p><a href="原图比较结论.md">完整比较说明与范围</a> · <a href="{rel("reports/Harmony稳定marker与簇取舍核查_20261023_v1/00_核查结果入口.html")}">最新marker审核</a></p><p>本页原图以原始比例显示，可点击查看原尺寸；未移动点、未拉伸形状。图间绝对距离和点密度不是统一测量标尺。</p>'
(OUT/'00_原图并排比较.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>聚类紧密程度与论文原图对照</title><style>'+css+'</style><body>'+body+'</body></html>',encoding='utf-8')
for x in manifest:assert hashlib.sha256((ROOT/x['path']).read_bytes()).hexdigest()==x['sha256']
class Links(HTMLParser):
 def handle_starttag(self,tag,attrs):
  for k,v in attrs:
   if k in ['href','src'] and not v.startswith('https:'):assert (OUT/v).resolve().is_file()
Links().feed((OUT/'00_原图并排比较.html').read_text(encoding='utf-8'))
(OUT/'核查回执.json').write_text(json.dumps(dict(status='COMPLETE',existing_figure_hashes_unchanged=True,inputs=manifest,new_clustering=False,new_embedding=False,annotation_changes=False,visual_sources=['Luo 3.3/3.11/3.12/3.18','Current nine-branch PNG','Slysz JCI Insight Figure7A via actual browser screenshot'],external_unviewed=['Depuydt supplementary FigureV'],html_validation='local references checked; no claim of browser-render QA',scope='targeted comparison, not systematic literature review'),ensure_ascii=False,indent=2),encoding='utf-8')
print(str(OUT/'00_原图并排比较.html'))
