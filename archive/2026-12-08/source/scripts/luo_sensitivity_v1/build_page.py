"""Local review page linking immutable comparison figures and evidence tables."""
from pathlib import Path
import json,html,os
from urllib.parse import quote
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'reports/上游PC与SCT_RPCA对照_20261023_v1';D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote';T=ROOT/'results/tables/LUO_UPSTREAM_SENSITIVITY_v1'
def rel(p):return quote(os.path.relpath(p,R).replace('\\','/'))
def link(p,label):return f'<a href="{rel(p)}">{html.escape(label)}</a>'
takeaways=json.loads((R/'结论要点.json').read_text(encoding='utf-8'))
parts=['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>固定细胞：上游PC与SCT/RPCA对照</title><style>body{font:17px/1.75 "Microsoft YaHei",sans-serif;margin:0;color:#203047;background:#f6f8fb}main{max-width:1320px;margin:auto;padding:36px 28px}h1{font-size:32px;line-height:1.4}h2{font-size:25px;margin-top:36px}p{max-width:1040px}a{color:#2563a0}nav{display:flex;flex-wrap:wrap;gap:10px}nav a{padding:5px 13px;background:white;border:1px solid #dbe3ed;border-radius:8px}section{background:white;padding:24px;margin:26px 0;border:1px solid #dbe3ed;border-radius:10px}img{width:100%;height:auto}table{border-collapse:collapse;white-space:nowrap;font-size:14px;width:100%}td,th{padding:9px 12px;border-bottom:1px solid #e1e7f0;text-align:right}th:first-child,td:first-child{text-align:left}.table{overflow-x:auto}.meta{color:#64748b;font-size:14px}.lead{font-size:22px;font-weight:600}.note{border-left:4px solid #6c8fb6;padding-left:16px}footer{font-size:14px;color:#64748b}</style><main><div class="meta">2026-10-23 · 独立版本 · 已有结果完整保留</div><h1>固定16,323个细胞，上游改变后是否更可信？</h1>']
parts.append('<p class="lead">'+html.escape(takeaways['lead'])+'</p>')
for p in takeaways['paragraphs']:parts.append('<p>'+html.escape(p)+'</p>')
parts.append('<p class="note">'+html.escape(takeaways['recommendation'])+'</p>')
parts.append('<nav><a href="#metrics">指标表</a>')
figs=[x for x in json.loads((R/'figure_manifest.json').read_text(encoding='utf-8')) if x['path'].endswith('.png')]
for i,x in enumerate(figs,1):parts.append(f'<a href="#fig{i}">图{i} · {html.escape(x["title"])}</a>')
parts.append('</nav><section id="metrics"><h2>同一批细胞的比较</h2><p>同来源近邻减少不一定都是好事；轮廓系数升高也不能独立证明新簇正确。marker数值按sample_batch汇总，不等于独立供者验证。</p>')
df=pd.read_csv(T/'branch_summary_metrics.csv')
names=['原Harmony30','重算Harmony30','Harmony40','Harmony50','来源Harmony30','LN＋来源RPCA30','SCT＋来源RPCA30','SCT＋来源RPCA40','SCT＋来源RPCA50']
cols=['branch','new_clusters','silhouette_original_labels','same_dataset','same_sample_batch','sample_profile_median','RNA_neighbor_difference']
tab=df[cols].copy();tab['branch']=names
for c in ['same_dataset','same_sample_batch']:tab[c]=tab[c].map(lambda x:f'{x:.1%}')
for c in ['silhouette_original_labels','sample_profile_median','RNA_neighbor_difference']:tab[c]=tab[c].map(lambda x:f'{x:.3f}')
tab.columns=['分支','簇数','旧标签高维轮廓','同来源近邻','同批次近邻','marker跨批次相关','marker邻域差异']
parts.append('<div class="table">'+tab.to_html(index=False,border=0)+'</div></section>')
captions=takeaways['figure_captions']
for i,x in enumerate(figs,1):
 p=Path(x['path']);parts.append(f'<section id="fig{i}"><h2>图{i} · {html.escape(x["title"])}</h2><p>{html.escape(captions[i-1])}</p><a href="{rel(p)}"><img loading="lazy" src="{rel(p)}" alt="{html.escape(x["title"])}"></a><p>{link(p,"打开完整PNG")} · {link(p.with_suffix(".pdf"),"下载PDF")}</p></section>')
parts.append('<section><h2>方法、核查与完整结果</h2><ul>')
links=[(R/'结论与证据.md','完整结论与证据边界'),(R/'分析设计与参数.md','九分支设计、所有关键参数及环境记录'),(R.parent/'罗论文分离原因诊断_20261023_v1/罗论文逐项一致性核查.md','与罗论文逐项对照：哪些明确不同、哪些未报告'),(R.parent/'陆瑶团队血管单细胞论文方法核查_20261023_v1/00_阅读入口.html','陆瑶团队相关文章阅读与方法来源'),(T/'branch_summary_metrics.csv','完整分支指标表'),(T/'within_group_metrics.csv','各来源及49批次结果'),(T/'marker_sample_effects.csv','45基因面板逐批次效应'),(T/'all_gene_cluster_sample_effects.csv.gz','全部基因的簇—其余细胞描述性效应'),(T/'cluster_support.csv','每簇的来源和样本支持'),(D/'config.json','冻结参数'),(D/'SCT_model_audit.json','SCT最终模型检查'),(D.parent/'validation_receipt.json','交付验证回执')]
for p,l in links:parts.append('<li>'+link(p,l)+'</li>')
parts.append('</ul><p>已验证：真实运行、固定细胞和输入保留、表格与图件。待验证：生物学身份、独立供者复现及最佳正式注释。建议不等于已启动下一项分析。</p></section><footer>LUO_UPSTREAM_SENSITIVITY_v1 / run01 · Seurat 5.6.0 / Harmony 2.0.5 / sctransform 0.4.3 / umap-learn 0.5.12 · seed 20260827。<br>原有分析和图件均未替换；新簇编号仅在各自分支有效。</footer></main></html>')
p=R/'00_对照结果入口.html';assert not p.exists();p.write_text(''.join(parts),encoding='utf-8');print(p)
