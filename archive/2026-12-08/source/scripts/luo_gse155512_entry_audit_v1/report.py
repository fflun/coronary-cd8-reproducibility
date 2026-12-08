"""Render the evidence review and a concrete, unexecuted reclustering plan."""
from pathlib import Path
import hashlib
import html
import json
import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01'
PARENT = ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
TABLES = ROOT/'results/tables/LUO_GSE155512_ENTRY_AUDIT_v1'
FIGURES = ROOT/'results/figures/LUO_GSE155512_ENTRY_AUDIT_v1'
REPORT = ROOT/'reports/GSE155512_CD8入口证据与重聚类方案_20261113_v1'
for folder in [FIGURES,REPORT]:
    folder.mkdir(parents=True,exist_ok=True)
summary = json.loads((RUN/'audit_done.json').read_text(encoding='utf-8'))
review = pd.read_csv(TABLES/'all727_cell_evidence_PREVIEW.csv.gz',dtype={'sample':str}).set_index('barcode')
counts = pd.read_csv(RUN/'expanded_marker_counts.csv.gz').set_index('barcode').loc[review.index]
flow = pd.read_csv(TABLES/'sample_entry_evidence_summary.csv',dtype={'sample':str})
embedding = pd.read_csv(PARENT/'embedding.csv').set_index('barcode')
raw = pd.read_csv(PARENT/'marker_counts.csv.gz').set_index('barcode')
availability = pd.read_csv(TABLES/'source_marker_availability.csv',dtype={'sample':str})
parent_hvg = set(pd.read_csv(PARENT/'HVG.csv').gene)
rules = json.loads((RUN/'candidate_rules_PROPOSAL.json').read_text(encoding='utf-8'))
parent_umap = json.loads((PARENT/'actual_UMAP_params.json').read_text(encoding='utf-8'))
versions = pd.read_csv(PARENT/'scientific_R_versions.csv').set_index('package').version

plan = dict(
    status='PLAN_ONLY_NOT_EXECUTED',
    recommended_stage='Recluster all 727 T/NK context cells first; use A115/B187 as reference labels only',
    scope='GSE155512 human carotid single-cohort adaptation; not the full three-cohort Figure3.11 reproduction',
    input=dict(cells=727,parent_cluster=6,parent_object='LUO_GSE155512_AUTHOR_v1/run01/author_alldata.rds',genes=17157,cell_order_source='expanded_marker_counts.csv.gz',new_QC_filter=False),
    upstream=dict(normalization='LogNormalize',scale_factor=10000,HVG_method='vst',HVG_n=1500,ScaleData='all retained genes',PCA_n=50,Harmony_batch='orig.ident',Harmony_dimensions=50,Harmony_version='2.0.5',Harmony_defaults='inherited pinned environment; automatic lambda, max_iter10',graph_reduction='harmony',graph_dimensions=10,k=20,cluster_algorithm='Louvain1',resolution=.5,seed=20260827),
    UMAP=[dict(name='author_call_transfer',reduction='pca',dimensions=10,neighbors=50,min_dist=.5,epochs=200,metric='cosine',spread=1),dict(name='same_graph_space_diagnostic',reduction='harmony',dimensions=10,neighbors=50,min_dist=.5,epochs=200,metric='cosine',spread=1)],
    candidate_manifests=dict(A_core=115,B_extended=187,B_minus_A=72,A_samples={'004':0,'005':63,'006':52},B_samples={'004':11,'005':101,'006':75},role='sensitivity/reference proposals, not an approved final CD8 entry'),
    evidence=['multi-marker lineage and raw UMI support with source availability','sample counts and same-sample paired marker direction','PCA to Harmony neighbor retention and old-coordinate comparison','CD4/CD8 and gamma-delta/NK-related boundaries','QC/depth associations and conflicting core coexpression','TCF7/LEF1/CCR7/SELL/CD44 state support after lineage review'],
    stop='deliver new T/NK clusters and cell-level CD8 entry evidence before any new final CD8 selection',
    missingness='RPE004 lacks CD8B, CCR7 and all three gamma-delta panel genes; MAIT-resolving genes and FOXP3 missing across matrices; keep unresolved status',
    resources=dict(upstream_CPU=4,upstream_GiB=24,parallel_UMAP_workers=2,per_UMAP_CPU=1,per_UMAP_GiB=4,UMAP_threads=1),
    environment='reuse pinned successful packages; synthetic subset/recompute/export adapter preflight before real refit',
    pinned_R_packages={name:versions.loc[name] for name in ['base','Seurat','SeuratObject','harmony','Matrix']},
    UMAP_inherited_parameters=parent_umap,
    implementation_receipts=['LUO_GSE155512_AUTHOR_v1/run01/exports/actual_UMAP_params.json','LUO_GSE155512_AUTHOR_v1/run01/exports/scientific_sessionInfo.txt'],
    decisions_needed=['approve the proposed 727-cell T/NK method transfer and paired UMAP input-space diagnostic before new fitting','CD8 A/B thresholds and candidate identities remain proposals; resolve after context clustering'],
    no_target_island_or_cluster_count=True,
)
(REPORT/'独立重聚类方案.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2),encoding='utf-8')

text = '''# 727个T/NK相关细胞的CD8入口核查

本次逐细胞核查了77个基因，原矩阵仅提取必要行，原输入前后SHA一致。42,030项已有marker计数与新提取非缺失值逐项相等。合成读取及分类优先级测试通过。当前交付是证据与方案，未启动新的聚类。

## 有多少细胞支持CD8

727细胞中，612个至少检出两个核心T基因，319个同时具有上述T证据及至少一个CD8A/B检出。199个同时检出CD8A和CD8B，146个只检出其中一个，382个在可测CD8基因中没有检出。RPE004缺失CD8B，不能把这些零检出解释成完整的CD8阴性判定。这些数字描述RNA支持，并非最终的CD8身份数量。

CD4 RNA在90个细胞检出，其中67个仅1 UMI、16个2 UMI、7个3 UMI。γδ相关基因在234个细胞有检出，26个检出至少两个相关基因；单γδ基因阳性的208个中，124个总共只有1 UMI。T弱而有NK相关组合信号的58个、MAIT相关KLRB1/ZBTB16共表达的8个、异谱系核心共表达的11个均作复核标记。上述标记相互重叠，不能相加作为剔除数，不能直接认定污染或双细胞。

11个异谱系标记包括9个ACTA2/MYH11/TAGLN组合、1个内皮组合、1个髓系组合。标记只说明共表达，无法区分背景RNA、低水平内源表达和双细胞。没有运行双细胞算法或按这些标记删除细胞。

## 两份入口候选预览

A核心候选115个，要求至少两个核心T基因及CD8A/B双基因检出，并暂避开已观测到的CD4、γδ、MAIT相关或异谱系信号。RPE004/005/006分别0/63/52。它是较窄的敏感性对照，双CD8要求会遗漏RNA掉失的真实CD8，且没有覆盖RPE004。

B扩展候选187个，包含A并加入至少三个核心T基因加一个CD8A或CD8B检出的72个细胞，使用同样的已观测冲突筛查。三个样本分别11/101/75。RPE004的11个只有单CD8和T证据，CD8B及γδ面板缺失使其身份仍有限制，保留为扩展候选。

其余540个继续保留待定或其他谱系复核。A/B未包含的细胞中仍有112个TCF7 RNA阳性，其中82个缺少CD8A/B检出，24个带CD4信号，41个带γδ信号，组间有重叠。不能因为TCF7阳性就直接恢复，也不能把这些细胞当作已经排除。所有727细胞均保留在证据表和建议的T/NK上下文分支中。

这套分级是本项目提出的保守RNA证据规则。罗论文人源章节没有交代相同的逐细胞阈值，不能称为作者原门。CD4或单γδ RNA零检出条件可能造成漏选，这也是先做全727上下文重聚类、而不是立即把115或187作为最终入口的原因。

## 关键输入限制

本次范围限于这727个T/NK相关细胞，没有筛查父对象其余8,140个细胞，不能据此判断父级T/NK识别是否漏选，也不能称为全组织到CD8的完整筛选复现。

RPE004的CD8B、CCR7、TRDC、TRGC1、TRGC2原本不在矩阵中，33个细胞的这些状态只能记为无法评估。TRAV1-2、SLC4A10、IL23R及FOXP3在三个矩阵均缺失，MAIT及Treg边界无法充分排查。KLRB1单基因并不用于认定MAIT，CD4的低UMI检出也不直接认定为CD4混入。当前材料只有转录组，缺乏匹配蛋白和受体证据。

原全组织1500HVG包含CD3D/E、CD4、CD8A/B等谱系基因，但没有TCF7、LEF1和CCR7。它们在RNA证据中存在，尚未进入原PCA。下一层应在T/NK内部重新选择HVG、PCA与邻居图，不强制插入这些marker，也不预设它们会被重新选中。

## 建议的独立重聚类方案

先固定全部727个细胞，从原父对象17157基因counts重新开始，不追加QC删细胞。按人源GSE155512上游显式参数迁移到T/NK层，LogNormalize10000、vst1500HVG、全基因Scale、PCA50、orig.ident Harmony、Harmony前10维/k20图、Louvain resolution0.5、seed20260827。这里新增了T/NK子层，属于明确记录的方法迁移。

同一新上游生成两张固定参数UMAP，一张延续收到脚本的PCA10输入，一张改用与新邻居图一致的Harmony10作为空间诊断。两者均50邻居、min.dist0.5、200轮、cosine、spread1。后一张是探索性适配，簇标签不随这两种UMAP切换而改变。

上游4CPU/24GiB，两张UMAP最多并行2个worker，各1CPU/4GiB且单线程。复用已验证环境，先用合成数据验证新增subset和重算适配接口。新结果按细胞条码映射回本次全部727证据，检查CD4/CD8、γδ/NK边界、多marker、样本重复支持及深度关联。

停止点为新T/NK簇及逐细胞CD8入口证据交付。A115/B187先作参考标签及后续敏感性候选，不直接进入正式CD8分析。待上下文结果支持具体选入名单后，再固定CD8入口并决定是否进行A/B独立CD8对照。不以论文9簇、图上空隙或目标TCF7比例作为验收目标。

## 已验证与未决项

已验证包括727个条码、逐细胞计数、逐样本基因可用性、RNA证据组合与候选名单。待验证包括真实谱系、MAIT/Treg或γδ边界、共表达来源及TCF7相关状态功能。计划中的727独立重聚类及后续CD8计算尚未执行。

项目AGENTS.md要求科学定义、阈值及核心方法的未决选择提交具体裁决。本次已将候选名单及完整参数做成可审阅结果。新增T/NK层及Harmony输入UMAP的运行需要对上述方案作出明确裁决，作者没有交代的人源门槛继续保留为缺失项。
'''
(REPORT/'核查结论与方案.md').write_text(text,encoding='utf-8')

plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':10})
def save(figure,name):
    figure.text(.01,-.025,'GSE155512 · RPE004/005/006 · 727 T/NK context cells · LUO_GSE155512_ENTRY_AUDIT_v1 · 2026-11-13 · RNA evidence preview',fontsize=7,color='#555555')
    figure.savefig(FIGURES/(name+'.png'),dpi=170,bbox_inches='tight')
    figure.savefig(FIGURES/(name+'.pdf'),bbox_inches='tight')
    plt.close(figure)

fig,axes = plt.subplots(1,2,figsize=(14,5.5))
samples = ['004','005','006']
groups = [('A核心候选',review.A_core_candidate,'#176fa0'),('B新增候选',review.B_extended_candidate&~review.A_core_candidate,'#35a588'),('其余待定/复核',~review.B_extended_candidate,'#c6c6c6')]
bottom = np.zeros(3)
for name,mask,color in groups:
    heights = np.array([int((mask&review['sample'].eq(sample)).sum()) for sample in samples])
    axes[0].bar(samples,heights,bottom=bottom,label=name,color=color)
    for i,value in enumerate(heights):
        if value:axes[0].text(i,bottom[i]+value/2,str(value),ha='center',va='center',fontsize=9)
    bottom += heights
axes[0].set_title('互斥的A/B候选与其余细胞');axes[0].set_ylabel('细胞数');axes[0].legend(fontsize=8)
flags = [('CD4信号','CD4_RNA_detected'),('多γδ基因','GD_multigene'),('NK样/T弱','NK_like_T_weak'),('MAIT相关','MAIT_related_coexpression'),('异谱系共表达','competing_core_flag')]
axes[1].barh([name for name,_ in flags],[int(review[field].sum()) for _,field in flags],color='#d58953')
axes[1].set_title('RNA复核标记，组间可重叠');axes[1].set_xlabel('细胞数')
fig.tight_layout();save(fig,'01_候选流转与重叠证据')

xy = embedding[['umap_1','umap_2']].to_numpy()
selected = embedding.loc[review.index,['umap_1','umap_2']]
fig,axes = plt.subplots(1,2,figsize=(13,5.5))
for panel,axis in enumerate(axes):
    if panel == 0:
        axis.scatter(xy[:,0],xy[:,1],s=2,c='#dddddd',rasterized=True)
    for name,mask,color in reversed(groups):
        points = selected.loc[mask]
        axis.scatter(points.umap_1,points.umap_2,s=7,c=color,label=name,rasterized=True)
    axis.set_xticks([]);axis.set_yticks([]);axis.set_xlabel('原UMAP1');axis.set_ylabel('原UMAP2');axis.set_aspect('equal',adjustable='box')
axes[0].set_title('原全组织坐标定位')
low = selected.min();high = selected.max();margin = (high-low)*.12
axes[1].set_xlim(low.iloc[0]-margin.iloc[0],high.iloc[0]+margin.iloc[0]);axes[1].set_ylim(low.iloc[1]-margin.iloc[1],high.iloc[1]+margin.iloc[1])
axes[1].set_title('全部727细胞的同坐标放大')
handles,labels = axes[1].get_legend_handles_labels()
axes[1].legend(handles[::-1],labels[::-1],loc='upper left',bbox_to_anchor=(1.01,1),fontsize=8)
fig.suptitle('仅叠加证据预览标签，坐标来自已完成的全组织分析');fig.tight_layout();save(fig,'02_原坐标证据定位')

genes = ['CD3D','CD3E','TRAC','CD2','LCK','BCL11B','CD8A','CD8B','CD4','TRDC','TRGC1','TRGC2','KLRD1','GNLY','FCER1G','KLRB1','ZBTB16','TCF7','LEF1','CCR7','SELL','IL7R']
order = review.sort_values(['category','sample','T_hits','CD8_hits']).index
matrix = np.log1p(counts.loc[order,genes].div(raw.loc[order,'library_size'],axis=0)*1e4).T
cmap = plt.get_cmap('viridis').copy();cmap.set_bad('#b8b8b8')
fig = plt.figure(figsize=(16,10.2))
grid = fig.add_gridspec(3,1,height_ratios=[.18,.18,8],hspace=.03)
category_axis,sample_axis,axis = [fig.add_subplot(grid[i]) for i in range(3)]
artist = axis.imshow(np.ma.masked_invalid(matrix.to_numpy()),aspect='auto',cmap=cmap,vmin=0,vmax=5,interpolation='nearest')
axis.set_yticks(range(len(genes)),genes);axis.set_xlabel('727细胞，按证据类别与样本排序');axis.set_ylabel('RNA基因')
ordered_categories = review.loc[order,'category']
categories = list(ordered_categories.unique())
category_colors = [plt.get_cmap('tab10')(i) for i in range(len(categories))]
category_axis.imshow([[categories.index(value) for value in ordered_categories]],aspect='auto',cmap=ListedColormap(category_colors),vmin=0,vmax=len(categories)-1,interpolation='nearest')
sample_colors = ['#8dd3c7','#fdb462','#80b1d3']
sample_axis.imshow([[samples.index(value) for value in review.loc[order,'sample']]],aspect='auto',cmap=ListedColormap(sample_colors),vmin=0,vmax=2,interpolation='nearest')
for strip,label in [(category_axis,'证据类别'),(sample_axis,'样本')]:
    strip.set_xticks([]);strip.set_yticks([]);strip.set_ylabel(label,rotation=0,ha='right',va='center',fontsize=8)
category_axis.set_title('log1p(CP10k)共表达 · 灰色为原输入无基因行 · 色深不作入口阈值')
for category in categories:
    positions = np.flatnonzero(ordered_categories.to_numpy()==category)
    axis.axvline(positions[0]-.5,color='white',lw=.7)
axis.set_xticks([])
legend_handles = [Patch(color=color,label=category) for category,color in zip(categories,category_colors)]
legend_handles += [Patch(color=color,label='RPE'+sample) for sample,color in zip(samples,sample_colors)]
fig.legend(handles=legend_handles,loc='lower center',bbox_to_anchor=(.48,.018),ncol=4,fontsize=8,frameon=False)
fig.subplots_adjust(left=.09,right=.88,top=.94,bottom=.18)
colorbar_axis = fig.add_axes([.90,.32,.018,.48])
fig.colorbar(artist,cax=colorbar_axis,label='log1p(CP10k)')
save(fig,'03_逐细胞共表达与缺失')

def relative(path):
    return Path(os.path.relpath(path,REPORT)).as_posix()
def link(path,label):
    return '<a href="'+html.escape(relative(path))+'">'+html.escape(label)+'</a>'
def table(frame):
    return frame.to_html(index=False,border=0,float_format=lambda value:f'{value:.3f}')
def paragraphs(value):
    blocks=[]
    for block in value.split('\n\n'):
        if block.startswith('# '):blocks.append('<h2>'+html.escape(block[2:])+'</h2>')
        elif block.startswith('## '):blocks.append('<h3>'+html.escape(block[3:])+'</h3>')
        else:blocks.append('<p>'+html.escape(block).replace('\n','<br>')+'</p>')
    return ''.join(blocks)
body = '''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>GSE155512 CD8入口证据与重聚类方案</title><style>body{max-width:1350px;margin:30px auto;padding:20px;font:16px/1.75 Microsoft YaHei;color:#173444;background:#f4f7f9}section{background:white;padding:20px;margin:20px 0;border-radius:8px}table{border-collapse:collapse;font-size:13px;width:100%;display:block;overflow:auto}td,th{border:1px solid #d8e0e6;padding:7px;text-align:left}img{width:100%}h1,h2,h3{color:#15627e}a{color:#087398}select{padding:7px;margin:10px}</style><h1>727个T/NK相关细胞的CD8选入证据</h1><p>2026-11-13 · GSE155512 · 三份患者样本 · RNA计数与可用性核查 · 候选预览及方案</p>'''
body += '<section><h2>每样本证据与候选数</h2>'+table(flow)+'</section>'
body += '<section>'+paragraphs(text)+'</section>'
for path in sorted(FIGURES.glob('*.png')):
    body += '<section><h2>'+html.escape(path.stem)+'</h2><a href="'+relative(path)+'"><img src="'+relative(path)+'"></a>'+link(path.with_suffix('.pdf'),'PDF')+'</section>'
columns = ['sample','category','T_hits','CD8_hits','UMI_CD8A','UMI_CD8B','UMI_CD4','GD_hits','GD_available_genes','competing_modules','UMI_TCF7','nCount_RNA']
cells = review[columns].reset_index()
body += '<section><h2>逐细胞浏览</h2><p>空白UMI为原输入不可测。类别按优先级互斥显示，完整重叠标记见下载表。</p><select id="sample"><option value="">全部样本</option>'+''.join('<option>'+sample+'</option>' for sample in samples)+'</select><select id="category"><option value="">全部类别</option>'+''.join('<option>'+html.escape(category)+'</option>' for category in sorted(review.category.unique()))+'</select><div id="cells">'+table(cells)+'</div></section>'
body += '<section><h2>方案、名单和核验依据</h2><ul>'
for path in [REPORT/'独立重聚类方案.json',REPORT/'核查结论与方案.md',RUN/'candidate_rules_PROPOSAL.json',RUN/'audit_done.json',RUN/'extraction_done.json',PARENT/'actual_UMAP_params.json',PARENT/'scientific_sessionInfo.txt',PARENT/'scientific_R_versions.csv',ROOT/'AGENTS.md',*sorted(TABLES.glob('*'))]:
    body += '<li>'+link(path,path.name)+'</li>'
body += '</ul></section><script>function filterRows(){const sample=document.getElementById("sample").value;const category=document.getElementById("category").value;for(const row of document.querySelectorAll("#cells tbody tr")){const cells=row.querySelectorAll("td");row.hidden=(sample&&cells[1].textContent!==sample)||(category&&cells[2].textContent!==category)}}document.getElementById("sample").addEventListener("change",filterRows);document.getElementById("category").addEventListener("change",filterRows);</script></html>'
target = REPORT/'00_CD8入口证据与方案.html';target.write_text(body,encoding='utf-8')
references = re.findall(r'(?:href|src)="([^"]+)"',body)
assert all((REPORT/html.unescape(reference)).exists() for reference in references)
for name,digest in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')).items():
    assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
receipt = dict(status='AUDIT_AND_PLAN_COMPLETE',cells=727,A_core=115,B_extended=187,links=len(references),input_hashes_unchanged=True,source_count_values_verified=summary['shared_count_values_verified'],new_fit=False,new_entry_applied=False,visual_review='pending',project_status_changed=False)
(RUN/'delivery_check.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
