"""Build a source-linked report for the author-code run."""
from pathlib import Path
import hashlib
import html
import json
import os
import re
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01'
EXPORTS = RUN/'exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_AUTHOR_v1'
FIGURES = ROOT/'results/figures/LUO_GSE155512_AUTHOR_v1'
REPORT = ROOT/'reports/GSE155512三样本作者代码复现_20261113_v1'
cfg = json.loads((RUN/'config.json').read_text(encoding='utf-8'))
summary = json.loads((RUN/'assessment.json').read_text())
qc = json.loads((EXPORTS/'QC_receipt.json').read_text())
comparison = [
 ['输入','三份原GSE155512 UMI矩阵','图3.11合并GSE155512、GSE159677、GSE253903后分析CD8','完全一致','仅对收到脚本的三个输入一致；论文图3.11是更大输入及另一层级'],
 ['样本合并','004/005/006，orig.ident为原样本','论文说明三个颈动脉队列','完全一致','保留各原样本字段；三GSM是否对应不同患者依据GEO总体设计'],
 ['细胞QC','nFeature_RNA>200','论文通用QC与此人源段关系不完整','完全一致','与当前脚本的实际筛选一致；不能认定论文所有层级通用'],
 ['基因QC','合并对象gene total UMI>10','原文未给此人源步骤完整参数','必要适配','原脚本Matrix::rowSums(Seurat)经当前Assay5 counts接口恢复相同UMI求和'],
 ['线粒体/核糖体名单','计算percent_mito<0.2与percent_ribo>0.05，但未用于subset','原文未恢复对应最终执行名单','完全一致','复跑保留原实际执行行为；0.2是百分数0.2%，没有擅改20%'],
 ['双细胞','脚本未见检测算法或剔除调用','完整实际算法和输入未交代','尚未核实','仅输出污染/竞争谱系marker和QC证据，没有算法执行可称已检测'],
 ['归一化','NormalizeData当前默认LogNormalize/10000','PDF31写LogNormalize','完全一致','方法名称可核实；历史实际版本默认仍缺证据'],
 ['HVG','vst1500，loess .3，clip auto','PDF31通用方法写前2000','明确不同','代码与通用文字数值不同；可能涉及层级差异，最终对应待作者说明'],
 ['Scale与PCA','全基因Scale，PCA由1500HVG构建、50维','人源对应实际调用原文不完整','完全一致','按脚本显式步骤；当前接口和随机种子另行记录'],
 ['Harmony与邻居图','orig.ident，PCA50默认输入；图用Harmony10维/k20','作者原始版本与未写参数不完整','必要适配','保留显式调用，版本固定2.0.5；其默认不冒称作者历史有效值'],
 ['聚类','Louvain当前默认，resolution .5','人源原文未给此单队列参数','完全一致','显式resolution一致；版本影响默认另记录'],
 ['UMAP','PCA10输入，umap-learn，200轮/50邻居/min.dist .5','原文图3.11未给此完整单队列参数','完全一致','缺省reduction在当前运行命令确认pca；原脚本图聚类输入是harmony'],
 ['作者marker','原15基因按名称检索展示','表2.9为通用、以鼠符号为主；人3.11另有TCF7/CCR7/SELL/CD44等','完全一致','仅对脚本清单一致；原人源TCF7定义不等于这15基因面板'],
 ['论文marker补充','图3.11 TCF7/CCR7/SELL/CD44及NKG7/GZMK/CCL5、GZMB辅助展示','PDF48–50人颈动脉正文','必要适配','单列用于证据对照，未强制加入HVG或筛选细胞'],
 ['补充谱系marker','CD8B、TRAC、MS4A1、LST1、FCGR1A等项目面板','部分不属于原代码面板','必要适配','用途与来源分别记录，FCGR1和FCGR1A分别检索'],
 ['T/NK及CD8提取','该脚本终止于全组织对象和marker图','图3.11需CD8相关亚群重聚类、九计算簇到状态映射','作者未交代','本次不能把全组织结果叫CD8完整复现'],
 ['可重复性','固定seed20260827、当前已验证版本','作者seed及历史sessionInfo缺失','必要适配','完整实际调用、环境、SHA、版本及资源回执已保存'],
 ['样本marker统计','逐样本log2(CPM+1)差异方向与检出率','作者此脚本只有FeaturePlot','必要适配','项目补充描述证据；不是原文统计检验或病例层结论']]
df = pd.DataFrame(comparison,columns=['环节','实际复跑','论文对应','状态','解释与定位'])
df.to_csv(TABLES/'paper_author_execution_comparison.csv',index=False,encoding='utf-8-sig')
previous = pd.DataFrame([
    ['输入层级','原队列三样本全组织','多队列已筛选CD8','同为人源，但疾病、组织、入口范围与分析层级不同'],
    ['HVG/PCA','1500 / 50维','2000 / 30维','新收到的人源脚本补齐了此前缺失的显式设置'],
    ['图输入与分辨率','Harmony前10维 / .5','Harmony前30维 / .6','计算图与细分粒度不同'],
    ['UMAP输入','PCA前10维（原脚本省略reduction）','Harmony前30维','输入空间不同，不能归为仅换绘图样式'],
    ['UMAP邻居/min.dist/轮数','50 / .5 / 200','30 / .3 / 500','按各自冻结配置记录'],
    ['marker','作者15基因＋单列论文/项目补充','既有84基因证据面板','展示面板不是直接用于PCA的全部特征'],
],columns=['环节','本次作者人源脚本','此前H30适配','说明'])
previous.to_csv(TABLES/'previous_H30_comparison.csv',index=False,encoding='utf-8-sig')

def relative(path):
    return Path(os.path.relpath(path,REPORT)).as_posix()

def link(path,label):
    return '<a href="'+html.escape(relative(path))+'">'+html.escape(label)+'</a>'

def table(frame):
    return frame.to_html(index=False,border=0,float_format=lambda value:f'{value:.3f}')

def paragraphs(text):
    result = []
    for block in text.strip().split('\n\n'):
        if block.startswith('# '):result.append('<h2>'+html.escape(block[2:])+'</h2>')
        elif block.startswith('## '):result.append('<h3>'+html.escape(block[3:])+'</h3>')
        else:result.append('<p>'+html.escape(block).replace('\n','<br>')+'</p>')
    return ''.join(result)

body = '''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>GSE155512三样本作者代码复现</title><style>body{font:16px/1.75 "Microsoft YaHei",sans-serif;max-width:1350px;margin:30px auto;padding:20px;color:#173444;background:#f5f8fa}section{background:white;padding:20px;margin:22px 0;border-radius:8px}table{border-collapse:collapse;width:100%;font-size:13px;display:block;overflow:auto}th,td{padding:8px;border:1px solid #d6e0e6;text-align:left}img{width:100%}h1,h2,h3{color:#145a75}a{color:#08739b}</style>'''
body += '<h1>GSE155512三样本作者代码复现</h1><p>2026-11-13 · LUO_GSE155512_AUTHOR_v1/run01 · 三患者样本 · 原始UMI · 全组织层 · 独立结果</p>'
body += '<section>'+paragraphs((REPORT/'结果解释.md').read_text(encoding='utf-8'))+'</section>'
body += '<section><h2>论文、作者代码和实际执行逐项核对</h2>'+table(df)+'</section>'
body += '<section><h2>此前H30是否与这份新代码逐项一致</h2>'+table(previous)+'</section>'
body += '<section><h2>输入与细胞流转</h2>'+table(pd.DataFrame(cfg['samples']))+table(pd.read_csv(TABLES/'sample_QC_flow.csv'))+table(pd.read_csv(EXPORTS/'input_dimensions.csv'))+'</section>'
for path in sorted(FIGURES.glob('*.png')):
    body += '<section><h2>'+html.escape(path.stem)+'</h2><a href="'+relative(path)+'"><img src="'+relative(path)+'"></a>'+link(path.with_suffix('.pdf'),'PDF')+'</section>'
body += '<section><h2>各簇样本和QC支持</h2>'+table(pd.read_csv(TABLES/'cluster_sample_QC.csv',dtype={'largest_sample':str}))+'</section>'
body += '<section><h2>高维与UMAP输入诊断</h2>'+table(pd.read_csv(TABLES/'space_neighbor_summary.csv'))+table(pd.read_csv(TABLES/'depth_association.csv'))+'</section>'
body += '<section><h2>原代码及原论文证据</h2>'+link(RUN/'author_GSE155512.R','本次归档的作者脚本')+' · '+link(ROOT/'references/403007220014_罗仁飞_学位论文.pdf','原论文PDF')+' · '+link(REPORT/'设计与参数.md','计算前固定设计')+' · '+link(RUN/'config.json','冻结配置')+' · '+link(EXPORTS/'preflight.json','合成链路预检')+' · '+link(EXPORTS/'actual_UMAP_params.json','实际UMAP输入与参数')+'</section>'
body += '<section><h2>可检查表格与执行证据</h2><ul>'
for path in sorted(TABLES.glob('*')):
    body += '<li>'+link(path,path.name)+'</li>'
for path in [EXPORTS/'QC_receipt.json',EXPORTS/'done.json',EXPORTS/'scientific_R_versions.csv',EXPORTS/'scientific_sessionInfo.txt',EXPORTS/'download_complete.json',EXPORTS/'missing_markers.json']:
    body += '<li>'+link(path,path.name)+'</li>'
body += '</ul></section></html>'
target = REPORT/'00_三样本复现结果.html'
target.write_text(body,encoding='utf-8')
references = re.findall(r'(?:href|src)="([^"]+)"',body)
assert all((REPORT/html.unescape(item)).exists() for item in references)
for entry in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):
    assert hashlib.sha256(Path(entry['path']).read_bytes()).hexdigest()==entry['sha256']
for name,value in json.loads((RUN/'collection.json').read_text()).items():
    assert hashlib.sha256((EXPORTS/name).read_bytes()).hexdigest()==value,name
receipt = dict(status='COMPLETE',cells=summary['cells'],clusters=summary['clusters'],figures=6,links=len(references),input_hashes_unchanged=True,export_hashes_verified=True,local_R_marker_checks=summary['local_R_marker_checks'],visual_review='pending')
(RUN/'delivery_check.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
