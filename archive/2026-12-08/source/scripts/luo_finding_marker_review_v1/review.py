"""Read-only recheck of Luo human finding strategy, marker coverage and figures."""
from pathlib import Path
import sys,json,hashlib,re
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
import pymupdf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
P=ROOT/'reports/罗论文寻找方式与Marker再核查_20261114_v1'
T=ROOT/'results/tables/LUO_FINDING_MARKER_REVIEW_v1'
F=ROOT/'results/figures/LUO_FINDING_MARKER_REVIEW_v1'
for p in [P,T,F]:p.mkdir(parents=True,exist_ok=True)
assert not (P/'核查回执.json').exists() or '--layout-fix' in sys.argv,'Existing review protected'
if (P/'核查回执.json').exists() and not (P/'首次布局核验.json').exists():
 (P/'首次布局核验.json').write_bytes((P/'核查回执.json').read_bytes())
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';N=R/'remote'
pdf=ROOT/'references/403007220014_罗仁飞_学位论文.pdf'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
assert sha(pdf)=='a78aec5518e0b0bcfda885fe3297b63a724f19bf17dad0b5ac69f21d74bf15f8'
sources=[pdf,R/'config.json',R/'selected_features.csv',R/'h30_pipeline_source.R',
 N/'MINUS642_umap.csv.gz',N/'MINUS642_fixed_detected.csv.gz',N/'MINUS642_fixed_sum.csv.gz',N/'MINUS642_fixed_units.csv',
 ROOT/'scripts/audit/freeze_cd8_entry_reviewed_v1.R',
 ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/author_GSE155512.R',
 ROOT/'references/罗论文用户提供代码_20261025_v1/unpacked/代码数据/干CD8.R',
 ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'AGENTS.md']
before={str(p.relative_to(ROOT)):sha(p) for p in sources}
doc=pymupdf.open(pdf)
text='\n\n'.join(f'PDF {i}; printed {i-16}\n'+doc[i-1].get_text() for i in [31,40,48,49,50,51,58,59])
(P/'本轮直接提取原文.txt').write_text(text,encoding='utf-8')

contexts={
 'Fig3.11_core_memory':'TCF7 CCR7 SELL CD44',
 'Fig3.11_core_effector':'NKG7 GZMK CCL5 CD44 SELL CCR7',
 'Fig3.11_visual_panel':'CD3E CD8A CCR7 CD44 TCF7 SELL NKG7 PRF1 GZMB GZMK IFNG CCL5 PDCD1 TIGIT CTLA4 LAG3 HAVCR2 TOX',
 'Fig3.12_visual_panel':'CD3E CD8A GZMK GZMB CD4 TCF7 IFNG PDCD1 SELL CD44 TOX CD69',
 'Fig3.18_state_definition':'TCF7 CD44 SELL GZMK PRF1',
 'Fig3.18_auxiliary_DE':'LEF1 TPT1 AIF1',
 'Fig3.18_visual_panel':'CD3E CD4 CD8A TCF7 CD44 SELL NKG7 PRF1 GZMK IFNG TNF CCL5 PDCD1 TIGIT CTLA4 LAG3 HAVCR2 TOX',
 'Mouse_naive_contrast_only':'SELL CCR7 CD44',
 'Mouse_Tcf7hi_contrast_only':'TCF7 CD44 NKG7 SELL CCR7 IL7R'}
genes=set(pd.read_csv(R/'selected_features.csv').gene);panel=set(j(R/'config.json')['panel'])
hvg=pd.read_csv(ROOT/'results/tables/LUO_ENTRY_FIXED_v1/paper_panel_HVG_entry_effects.csv').set_index('gene')
fullh={a:set(pd.read_csv((ROOT/'results/LUO_MAPPING_FIXED_v1/run01/remote/MAPPED_hvg.csv') if a=='BASE' else N/f'{a}_hvg.csv').gene) for a in ['BASE','MINUS642','PLUS6']}
rows=[]
for context,gg in contexts.items():
 for gene in gg.split():rows.append({'context':context,'gene':gene,'in_fixed14275':gene in genes,'in_current_diagnostic_panel':gene in panel,**{a+'_HVG':gene in hh for a,hh in fullh.items()}})
coverage=pd.DataFrame(rows);coverage.to_csv(T/'human_paper_marker_current_coverage.csv',index=False,encoding='utf-8-sig')
missing=sorted(set(coverage.loc[~coverage.in_current_diagnostic_panel,'gene']))
assert missing==['CD69','TNF'] and coverage.in_fixed14275.all()
units=pd.read_csv(N/'MINUS642_fixed_units.csv')
ag=pd.read_csv(N/'MINUS642_fixed_sum.csv.gz').set_index('gene')
de=pd.read_csv(N/'MINUS642_fixed_detected.csv.gz').set_index('gene')
supp=[]
for row in units.itertuples():
 for gene in missing:supp.append({'gene':gene,'sample_batch':row.sample_batch,'old_H30':row.cluster,'cells':int(row.cells),'detected_cells':int(de.loc[gene,row.unit]),'detected_pct':float(100*de.loc[gene,row.unit]/row.cells),'sum_counts':int(ag.loc[gene,row.unit]),'log2_CPM_plus1':float(np.log2(1+ag.loc[gene,row.unit]/row.library_size*1e6))})
pd.DataFrame(supp).to_csv(T/'CD69_TNF_existing_counts_descriptive.csv',index=False,encoding='utf-8-sig')

font=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':font.get_name(),'axes.unicode_minus':False,'svg.fonttype':'none'})
def clip(page,box,name):
 p=doc[page-1]; w,h=p.rect.width,p.rect.height
 pix=p.get_pixmap(matrix=pymupdf.Matrix(3,3),clip=pymupdf.Rect(box[0]*w,box[1]*h,box[2]*w,box[3]*h),alpha=False)
 target=F/name;pix.save(target)
 return np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.height,pix.width,pix.n)
fig,axs=plt.subplots(2,2,figsize=(14,11));fig.subplots_adjust(top=.87,bottom=.13,hspace=.25,wspace=.12)
items=[(50,(.165,.132,.837,.296),'Fig3_11_A_original.png','罗图3.11：人颈动脉CD8相关亚群\n三个来源分面；主要簇彼此相接'),
 (51,(.15,.16,.43,.387),'Fig3_12_A_original.png','罗图3.12：人冠脉CD8相关亚群\n大块内部相接，也有外围分离区域'),
 (59,(.421,.136,.845,.257),'Fig3_18_CD8_original.png','罗图3.18：PVAT的CD8层\n5个计算簇归纳为3种状态，主体仍相接')]
for ax,(page,box,name,title) in zip(axs.flat,items):
 ax.imshow(clip(page,box,name));ax.set_title(title,fontsize=13,pad=12);ax.axis('off')
z=pd.read_csv(N/'MINUS642_umap.csv.gz');ax=axs[1,1]
cols=[c for c in z.columns if 'UMAP' in c.upper() or c.lower().startswith('luoumap')]
assert len(cols)==2,cols
old='old_cluster';assert old in z
labels=sorted(z[old].unique(),key=lambda x:int(x.split('C')[-1]))
palette=plt.get_cmap('tab20')
for label in labels:
 q=z[z[old]==label];i=int(label.split('C')[-1]);ax.scatter(q[cols[0]],q[cols[1]],s=1.2,color=palette(i),alpha=.7,linewidths=0)
 xy=q[cols].median();ax.text(xy.iloc[0],xy.iloc[1],f'C{i}',fontsize=8,ha='center',bbox={'facecolor':'white','alpha':.65,'edgecolor':'none','pad':1})
ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2');ax.spines[['top','right']].set_visible(False)
ax.set_title('本项目：GSE314596，暂排642后12,688细胞\n沿旧H30标签着色；中央相接，部分外围群分离',fontsize=13,pad=12)
fig.suptitle('同为CD8相关层级：原论文也不是每个簇都独立成岛',fontsize=20,y=.97)
fig.text(.06,.055,'原图直接渲染自论文PDF50/51/59页，未修改点位；右下使用已完成坐标，无旋转或重新拟合。\n不同组织、队列及着色定义；颜色和簇号不对应，形状对照不构成跨数据的定量优劣。\n本项目为14275基因/H30/26 sample_batch；只读核查 v1，2026-11-14。',fontsize=10,color='#45576b')
fig.savefig(F/'同层级原图与当前图.png',dpi=180,bbox_inches='tight');fig.savefig(F/'同层级原图与当前图.svg',bbox_inches='tight');plt.close(fig)

table=coverage[coverage.context.isin(['Fig3.11_core_memory','Fig3.12_visual_panel','Fig3.18_state_definition','Fig3.18_auxiliary_DE'])].copy()
table.to_csv(T/'selected_marker_checks.csv',index=False,encoding='utf-8-sig')
report='''# 罗论文寻找方式、Marker与分离外观再核查

2026-11-14；只读核查，复用已完成数据与回执。未连接服务器、未重新聚类、未修改正式细胞或项目状态。

## 核实结论

1. 论文对应人源核心marker在当前14,275基因中全部存在，已进入诊断面板；TCF7/CCR7/SELL等也进入高变基因。不能归因为没使用这些marker。
2. 完整图示面板并非100%相同：人冠脉图3.12的CD69和PVAT图3.18的TNF未进入这轮固定诊断面板。二者仍存在于计数基因空间，且三版都进入HVG。这是展示/核查覆盖缺口，不是这两基因被从计算输入删除。本轮从已有聚合计数补出描述性表，不改HVG或正式结果。
3. 细胞寻找方式和入口规则并非完全相同。论文图3.11先整合三个颈动脉队列，再提取CD8A相关“亚群”重聚类；正文未给出逐细胞阈值。我们的旧入口按父T簇和逐细胞组合门筛选，核心簇允许CD8A/B均未检出但T证据支持的细胞，排除CD4 RNA检出者；后续642蛋白候选复核是项目适配。不能称作者同一入口。
4. 原图也有紧密结构：图3.11主体簇连成一片，部分小群分离；图3.12大块内部相接，另有分离群；图3.18左图是全组织大类，中/右才是CD8层，5个计算簇归为3状态，主体仍连接。此结论来自直接查看原图，不证明我们的结构与论文定量同等。
5. 本轮固定基因、参数的入口对照没有带来普遍分离。基因映射修正也没有普遍改善。主来源C7/C9的记忆/效应表达方向仍有样本支持；中央每个细簇是否独立可靠尚不能确定。

## “按marker寻找”实际分为三件事

|用途|罗论文／代码|我们的实际行为|判定|
|---|---|---|---|
|识别T和CD8入口|人源正文给CD8A相关亚群，但不公布完整逐细胞门；小鼠按已注释类别提取|旧父T簇加组合RNA规则；另蛋白边界核查|明确不同／作者未交代|
|发现簇|FindVariableFeatures后PCA/邻居图/聚类；人源脚本1500HVG|当前H30用2000HVG/30PC，marker面板用于导出，不传给PCA|共同采用HVG聚类，但参数明确不同|
|命名TCF7高状态|人颈动脉TCF7/CCR7/SELL/CD44；PVAT另有GZMK/PRF1状态和LEF1/TPT1/AIF1辅助证据|核心组合已覆盖；额外区分naive、效应、耗竭和混入|核心覆盖，必要适配；不等于身份已证实|

CD44、CD8A/CD8B等没有入选当前HVG，不等于未检测或被丢弃。HVG来自各自数据变异度，不应为追求岛状图强制把marker当作唯一聚类特征。原作者也没有给出同一份可跨数据强制使用的HVG名单。

## 论文分部证据

- PDF31（印刷15）：通用方法用2000HVG，结合标记基因及表达注释；表含小鼠符号，不能直接当人源固定门。
- PDF40（印刷24）：小鼠有两个TCF7较高群；naive为Sell/Ccr7阳性、Cd44阴性；Tcf7hi兼有Cd44/Nkg7和Sell/Ccr7/Il7r。应作为naive鉴别参照，不能宣称就是人冠脉已验证标准。
- PDF48–50（印刷32–34）：图3.11，三个颈动脉队列，CD8A相关亚群重聚类9簇；TCF7较高群同时有CCR7/SELL/CD44。35.7%是作者观察值，不是可套用阈值。
- PDF49/51：图3.12冠脉以GZMK/GZMB效应状态为主，未见明显TCF7记忆群；不能强制要求我们的不同冠脉数据重现完全相同组成。
- PDF58–59：图3.18的PVAT先CD3E/NKG7识别TNK，再CD8重聚类5簇归3状态；不能把左侧全组织岛与我们的CD8细分比较。

## 已证实的执行差别

- scripts/audit/freeze_cd8_entry_reviewed_v1.R:39–62：项目旧入口组合门；论文人源正文没有同样规则。
- 已提供GSE155512.R:67–78：1500HVG/PCA50、Harmony10建图，UMAP调用省略reduction；已有实际运行回执确认当前环境使用PCA10。该脚本仅是全组织终点，不能将参数冒称图3.11最终CD8参数。
- 小鼠干CD8.R:13–25：按已有类型提取并沿用坐标，另有矩形坐标门；完整最终生物学依据未给，不能套用我们细胞。
- 本轮H30函数:18–44：2000HVG/PCA30/Harmony30/SNN/Louvain0.6，UMAP由Harmony30计算。marker面板在pipeline.R导出阶段使用，没有以marker强行重建空间。

## 为什么我们还紧密：证据到哪一步

已验证：我们原图的部分细分边界确实较混；原论文同层级也有相连结构；细胞入口与部分方法不同；核心marker没有整体漏用；补498映射行、暂排642及补6都未带来普遍改善。

新增线索：补入6后，2000HVG共有1999，PCA近邻97.94%重叠、Harmony71.52%，分区12→11。表明这次微小入口扰动在Harmony后更明显，但没有固定PCA的独立对照，不能据此判定Harmony错误或过校正。

仍待验证：整合优化、深度/污染、未决身份、真实连续状态的相对贡献，以及细分簇是否能跨样本稳定重现。不能把差异归因为“数据库太大”或“细胞本来没差异”，也不能宣称与作者同一方法同一输入却失败。

建议下一步：固定细胞及PCA输入检验Harmony/图聚类稳定性；同时补齐对应人源图最终入口名单与对象。不是继续按图空隙删细胞。本轮没有启动该下一阶段。
'''
(P/'核查结论.md').write_text(report,encoding='utf-8')
core=coverage[coverage.context.isin(['Fig3.11_core_memory','Fig3.11_core_effector','Fig3.18_state_definition','Fig3.18_auxiliary_DE'])]
assert core.in_fixed14275.all() and core.in_current_diagnostic_panel.all()
html='''<!doctype html><html lang="zh"><meta charset="utf-8"><title>罗论文寻找方式与Marker再核查</title><style>body{max-width:1200px;margin:40px auto;padding:0 24px;font:17px/1.75 "Microsoft YaHei",sans-serif;color:#193247}h1{font-size:29px}img{width:100%}table{border-collapse:collapse;font-size:14px}td,th{padding:6px 10px;border:1px solid #cbd7df}pre{white-space:pre-wrap;font:16px/1.7 "Microsoft YaHei"}a{color:#086b86}.lead{background:#eaf5f4;padding:20px}</style>
<h1>核心marker已覆盖；寻找规则尚未完全一致；原论文的人源CD8也有相连结构</h1>
<p class="lead">直接回看原图发现：图3.11、3.12和3.18的CD8层，并非每簇都独立成岛。我们的部分外围群已分离，中央细分仍较混。核心marker缺失不能解释此结果；完整入口与方法对应仍有缺口。</p>
<img src="../../results/figures/LUO_FINDING_MARKER_REVIEW_v1/同层级原图与当前图.png" alt="同层级原图与当前图">
<p><a href="../../references/403007220014_罗仁飞_学位论文.pdf">原论文PDF</a> · <a href="核查结论.md">完整核查结论</a> · <a href="../../results/tables/LUO_FINDING_MARKER_REVIEW_v1/human_paper_marker_current_coverage.csv">逐基因覆盖核对</a> · <a href="../../results/tables/LUO_FINDING_MARKER_REVIEW_v1/CD69_TNF_existing_counts_descriptive.csv">CD69/TNF补充描述</a> · <a href="../固定基因空间_CD4CD8入口对照_20261114_v1/00_固定基因空间入口对照.html">本轮入口对照</a></p>'''
import html as h
html+='<h2>当前覆盖抽表</h2>'+table.to_html(index=False)+'<h2>证据与限制</h2><pre>'+h.escape(report)+'</pre></html>'
(P/'00_寻找方式与Marker核查.html').write_text(html,encoding='utf-8')
assert all(sha(ROOT/k)==v for k,v in before.items())
links=re.findall(r'(?:href|src)="([^"]+)"',html);assert all((P/x).exists() for x in links)
receipt={'status':'NUMERIC_AND_LINK_CHECK_PASS_VISUAL_PENDING','scientific_refit':False,'server_connected':False,'formal_changed':False,'status_files_changed':False,'core_rows':len(core),'core_all_present_and_in_panel':True,'all_paper_genes_in14275':True,'diagnostic_panel_omissions':missing,'omissions_HVG':{g:{a:g in hh for a,hh in fullh.items()} for g in missing},'sources_sha':before,'pdf_crops':'Direct PDF rendering only; relative clip rectangles recorded in review.py','output_files':[str(p.relative_to(ROOT)) for d in [P,T,F] for p in d.iterdir() if p.is_file()]}
(P/'核查回执.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:receipt[k] for k in ['core_rows','core_all_present_and_in_panel','diagnostic_panel_omissions','omissions_HVG']},ensure_ascii=False))
