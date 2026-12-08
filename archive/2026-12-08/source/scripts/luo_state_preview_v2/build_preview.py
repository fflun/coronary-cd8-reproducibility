"""Frozen-export state preview; no upstream calculation or Seurat writes."""
from pathlib import Path
import json, hashlib, io, sys, os, html, shutil
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects
from note_html import render_note

ROOT=Path(__file__).resolve().parents[2]
TAG='LUO_STATE_ANNOTATION_PREVIEW_v2'
RUN=ROOT/'results'/TAG/'run01'
T=ROOT/'results/tables'/TAG
F=ROOT/'results/figures'/TAG
R=ROOT/'reports/第三步状态分层与论文对照_20261026_v1'
OLD=ROOT/'results/tables/LUO_STATE_ANNOTATION_PREVIEW_v1'
D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'
LIT=ROOT/'reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/sources'
assert not RUN.exists(), 'Never overwrite a prior run'
for p in [RUN,T,F]:p.mkdir(parents=True,exist_ok=False)
font=Path('C:/Windows/Fonts/msyh.ttc')
font_manager.fontManager.addfont(str(font))
plt.rcParams.update({'font.family':font_manager.FontProperties(fname=str(font)).get_name(),'axes.unicode_minus':False,'font.size':10,'pdf.fonttype':42})

# Test this exact merge/export/plot chain before loading study exports.
a=pd.DataFrame({'barcode':['a','b'],'cluster':['x','y']})
b=pd.DataFrame({'cluster':['x','y'],'state':['M','U']})
z=a.merge(b,validate='many_to_one')
assert z.state.tolist()==['M','U']
s=io.StringIO();z.to_csv(s,index=False);assert pd.read_csv(io.StringIO(s.getvalue())).equals(z)
fig,ax=plt.subplots();ax.scatter([0,1],[1,0]);ax.set_title('合成预检');fig.savefig(RUN/'synthetic_preflight.png');plt.close(fig)
(RUN/'environment_preflight.json').write_text(json.dumps(dict(status='PASS',synthetic_only=True,python=sys.version,pandas=pd.__version__,numpy=np.__version__,matplotlib=matplotlib.__version__,new_dependencies=False,server_access=False),ensure_ascii=False,indent=2),encoding='utf-8')

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
images=[
 (ROOT/'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_18.png','罗论文图3.18：全组织到CD8五簇及三状态，CD8主体仍相连',''),
 (LIT/'PMC10521807_supplementary/atv-43-1867-g004.jpg','2023 ATVB 图4：T/NK范围，多大类区域确实分开','https://pubmed.ncbi.nlm.nih.gov/37589134/'),
 (LIT/'PMC12372736_supplementary/cir-152-537-g003.jpg','2025 Circulation 图3：T/NK亚群，并有蛋白检测','https://pubmed.ncbi.nlm.nih.gov/40552421/'),
 (LIT/'PMC13544581_supplementary/cir-154-909-g001.webp','2026 Circulation 图1：B/I面板单核-巨噬细胞亚群相连','https://pubmed.ncbi.nlm.nih.gov/42549511/')]
inputs=list(OLD.glob('*.csv'))+[D/'embeddings/H_sample30_original.csv',D/'labels/H_sample30_original.csv',D/'cell_context.csv']
inputs += [ROOT/'reports/代表样本独立上游对照_20261026_v1/结论与证据.md',ROOT/'reports/聚类入口记忆群核查_20261026_v1/核查结论.md',ROOT/'reports/作者代码参数独立重跑_20261025_v1/结果与参数说明.md',ROOT/'reports/罗论文代码归档与流程核查_20261025_v1/流程核查与结论.md',LIT/'PMC10521807.xml',LIT/'PMC12372736_supplementary/cir-152-537-s001.txt',LIT/'PMC13544581_supplementary/cir-154-909-s004.txt']+[x[0] for x in images]
manifest=[dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size) for p in inputs]
(RUN/'scientific_input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
admin=RUN/'administrative_before';admin.mkdir()
for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
 if (ROOT/name).exists():shutil.copy2(ROOT/name,admin/name)

m=pd.read_csv(OLD/'13簇_主要状态与细分状态_预览.csv',keep_default_na=False)
p=pd.read_csv(OLD/'逐细胞_仅预览映射_不写回对象.csv',keep_default_na=False)
u=pd.read_csv(D/'embeddings/H_sample30_original.csv')
labels=pd.read_csv(D/'labels/H_sample30_original.csv')
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False)
stats=pd.read_csv(OLD/'45marker_表达与既有样本支持.csv')
assert len(p)==16323 and p.barcode.is_unique and len(m)==13
assert p.barcode.equals(u.barcode) and p.barcode.equals(ctx.barcode)
assert p.original_H30_cluster.equals(labels.cluster.str.replace('LUO_V1_','',regex=False))
assert p[['dataset','sample_batch']].equals(ctx[['dataset','sample_batch']])
original=p.copy(deep=True)
names={'M1':'TCF7高／记忆归巢富集','M2':'记忆伴效应边界（待定）','M3':'效应相关宽状态','U':'基础状态未定（非单一群）'}
colors={'M1':'#2868b2','M2':'#ca872a','M3':'#559381','U':'#a6abb2'}
m['preview_major_state']=m.preview_major_code.map(names)
m.loc[m.preview_major_code=='M3','preview_major_english']='Broad effector-associated state'
m['step3_disposition']=['保留应激子状态','与C3共享宽状态，暂不正式合并','与C5共享宽状态，暂不正式合并','与C1共享宽状态；MS4A1线索待核','来源相关未定，暂不命名','与C2共享宽状态，暂不正式合并','保留HLA-II/活化子状态','优先保留记忆归巢状态；精确身份待定','优先保留强细胞毒状态','保留边界候选，独立身份待验证','弱边界未定，暂不命名','保留增殖叠加程序','保留IFN叠加程序']
assert m.H30_cluster.tolist()==[f'C{i}' for i in range(13)]
m['new_evidence_note']='代表样本独立上游主体仍相连；不能据此逐簇认证或全部合并'
m.loc[m.H30_cluster=='C7','new_evidence_note']='4个主来源sample_batch独立上游支持三基因记忆程序；非跨队列/功能认证'
m.loc[m.H30_cluster=='C9','new_evidence_note']='5个可评估样本中4个C7/C9边界在Harmony后减弱；不支持其为普遍拥挤唯一原因'
p['preview_major_state']=p.preview_major_code.map(names)
p['preview_version']=TAG
p['formal_annotation_changed']=False
p['UMAP1']=u.UMAP1;p['UMAP2']=u.UMAP2
def save(df,name):df.to_csv(T/name,index=False,encoding='utf-8-sig')
save(m,'13簇_更新注释与证据.csv');save(p,'16323细胞_独立预览_原坐标.csv')
save(stats,'marker证据_复用既有结果.csv')
main=m.groupby(['preview_major_code','preview_major_state'],sort=False).agg(cells=('cells','sum'),original_clusters=('H30_cluster',lambda x:';'.join(x))).reset_index()
save(main,'主要显示层_计数.csv')
save(p.groupby(['dataset','sample_batch','preview_major_code']).size().rename('cells').reset_index(),'样本构成_仅描述.csv')
changes=pd.DataFrame([['M3名称','效应相关（TCF7lo侧候选）','效应相关宽状态','撤去整层与论文TCF7lo身份的过强对应'],['C7解释','跨PC记忆轴稳定','增加4个主来源样本独立上游支持','不升级为功能干细胞样'],['C9解释','跨PC弱稳定边界','增加局部Harmony影响证据','仍不合并或认证过渡阶段']],columns=['项目','初版','本版','含义'])
save(changes,'相对初版的修订.csv')
methods=pd.DataFrame([
 ['罗论文图3.18','人PVAT CD8','5计算簇归3状态；主体相连','完整图对应脚本/入口未唯一确定','借鉴分层；不把13簇强制归3个已认证类型','本地学位论文PDF59'],
 ['罗提供代码可见分支','小鼠T/NK父对象及子集','3000HVG；PCA/Harmony50；图25维；r1.2/7.5；UMAP15/.2/200和30/.3/200','最终执行顺序、输入对象、最终图分支、完整环境','已在人冻结CD8独立适配重跑；不是完全复现','本地脱敏代码归档'],
 ['Sun2023 ATVB图4','主要小鼠T/NK，含CD4/CD8/NK等','LogNormalize；30PC；锚点整合与Harmony均被提及','主聚类HVG数、最终整合分支、UMAP完整参数','比我们细胞范围更宽；不能用大类空隙要求CD8内部','https://pubmed.ncbi.nlm.nih.gov/37589134/'],
 ['Sun2025 Circulation图3','小鼠移植T/NK','HVG2000；40PC；r0.4；报告周期回归','明确整合函数、子集全上游和完整UMAP','周期回归未自动适配；不能凭图决定删掉周期信号','https://pubmed.ncbi.nlm.nih.gov/40552421/'],
 ['Wu2026 Circulation图1B','人单核/巨噬细胞','SCT；PCA50；RPCA；提取髓系后同流程重聚类','整合层身份、实际dims、最终resolution及UMAP完整参数','图B/I仍相连；RPCA不是保证孤岛的方法','https://pubmed.ncbi.nlm.nih.gov/42549511/']
 ],columns=['研究与图','细胞范围','已报告或代码可见','未确定参数','对本项目的含义','来源'])
save(methods,'论文图件与方法对照.csv')

order=np.random.default_rng(20260827).permutation(len(p))
cs=p.original_H30_cluster
palette=dict(zip(m.H30_cluster,['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2','#A8A235','#68B3C7','#B85B45','#517A50','#BF94B8','#7B6345','#587B9E','#CF9E57']))
foot='16,323冻结细胞 / H30原坐标｜仅描述、无新DE或合簇｜sample_batch≠独立供体｜2026-10-26 v2'
def finish(fig,name,bottom=.10):
 fig.text(.02,.015,foot,fontsize=8,color='#536271')
 fig.tight_layout(rect=[0,bottom,1,.93])
 for ext in ['png','pdf']:fig.savefig(F/(name+'.'+ext),dpi=170,bbox_inches='tight')
 plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(15,8.5))
for ax,which in zip(axs,['原13个计算簇','主要状态预览（不是重新聚类）']):
 col=cs.map(palette) if which.startswith('原') else p.preview_major_code.map(colors)
 ax.scatter(u.UMAP1.iloc[order],u.UMAP2.iloc[order],s=2,c=col.iloc[order],alpha=.7,linewidths=0,rasterized=True)
 for c in m.H30_cluster:
  xy=u.loc[cs==c,['UMAP1','UMAP2']].median()
  ax.text(*xy,c,fontsize=9,ha='center',weight='bold',path_effects=[patheffects.withStroke(linewidth=2,foreground='white')])
 ax.set(title=which,xlabel='UMAP 1',ylabel='UMAP 2',aspect='equal')
 ax.spines[['top','right']].set_visible(False)
handles=[plt.Line2D([],[],marker='o',linestyle='',color=colors[k],label=f'{k} {names[k]}') for k in names]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.04),ncol=2,frameon=False)
fig.suptitle('主要状态与原簇同坐标对照：没有移动点、没有人为制造空隙',fontsize=16)
finish(fig,'01_主要状态与原簇',.13)

genes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','GZMK','NKG7','GZMB','PRF1','HLA-DRA','FOS','JUN','MKI67','TOP2A','IFIT1','ISG15','MS4A1']
co=['C7','C9','C1','C3','C0','C5','C2','C6','C8','C4','C10','C11','C12']
mu=stats.pivot(index='cluster',columns='gene',values='mean_lognorm').loc[co,genes]
pc=stats.pivot(index='cluster',columns='gene',values='pct_detected').loc[co,genes]
z=((mu-mu.mean())/mu.std(ddof=0).replace(0,np.nan)).fillna(0).clip(-2,2)
short=['记忆归巢','记忆伴效应边界','GZMK-I','GZMK-II','GZMK/应激','IL7R/毒性-较低响应','IL7R/毒性-较高响应','HLA-II/活化','强细胞毒','来源相关未定','弱边界未定','增殖（基础未定）','IFN（基础未定）']
fig,ax=plt.subplots(figsize=(14,8))
for i,c in enumerate(co):im=ax.scatter(range(len(genes)),[i]*len(genes),s=130*pc.loc[c],c=z.loc[c],cmap='RdBu_r',vmin=-2,vmax=2,edgecolors='none')
ax.set(xticks=range(len(genes)),xticklabels=genes,yticks=range(13),yticklabels=[f'{c} {s}' for c,s in zip(co,short)],ylim=(12.6,-.6))
ax.tick_params(axis='x',rotation=55);ax.grid(axis='y',alpha=.15)
fig.colorbar(im,ax=ax,label='各基因跨簇标准化均值（±2截断）')
for q in [.1,.5,1]:ax.scatter([],[],s=130*q,c='#73808a',label=f'检出{q:.0%}')
ax.legend(loc='lower center',bbox_to_anchor=(.5,-.26),ncol=3,frameon=False)
fig.suptitle('细分状态保留证据：记忆、效应及叠加程序',fontsize=16)
finish(fig,'02_细分状态marker',.17)

review=m.set_index('H30_cluster').loc[co]
fig,axs=plt.subplots(1,3,figsize=(14,7.8),sharey=True)
vals=[100*review.core_fraction_original,review.matched_batches,100*review.dominant_source_fraction]
for ax,v,title in zip(axs,vals,['30/40/50 PC共同核心（%）','合格配对sample_batch数','最大来源占比（%）']):
 ax.barh(range(13),v,color=review.preview_major_code.map(colors))
 for i,a in enumerate(v):ax.text(a+.8,i,f'{a:.1f}' if '%' in title else str(int(a)),va='center',fontsize=9)
 ax.set(title=title,yticks=range(13),yticklabels=co);ax.set_xlim(0,max(v)*1.2);ax.spines[['top','right']].set_visible(False)
axs[0].invert_yaxis()
fig.suptitle('跨PC稳定不等于跨队列重复：同时看样本与来源',fontsize=16)
fig.text(.02,.065,'C7与C9几乎都来自GSE314596；配对批次是既有描述性对照单位。柱长不是综合质量评分。',fontsize=10)
finish(fig,'03_稳定性与样本支持',.12)

def rel(p):return os.path.relpath(p,R).replace('\\','/')
def link(p,title):return '<a href="'+html.escape(rel(p),quote=True)+'">'+html.escape(title)+'</a>'
def table(df):return '<div class="scroll">'+df.to_html(index=False,border=0,escape=True,float_format=lambda v:f'{v:.3f}')+'</div>'
def figure(p,title):return '<figure><figcaption>'+html.escape(title)+'</figcaption><a href="'+rel(p)+'"><img src="'+rel(p)+'" alt="'+html.escape(title,quote=True)+'"></a></figure>'
body='<h1>第三步：状态分层与论文原图对照</h1><p class="note">独立预览 v2 · 保留16,323细胞、13个原簇与原UMAP坐标 · 不修改正式注释</p>'
body+='<p><b>主体仍然相连，不应据此判定数据坏了。</b>已完成的样本独立上游对照不支持Harmony是唯一或主要解释；当前更需要验证弱边界与技术因素，而不是继续追求全部成岛。</p>'
body+='<h2>本版状态方案</h2>'+table(main)
for f in sorted(F.glob('*.png')):body+=figure(f,f.stem)+link(f.with_suffix('.pdf'),'矢量PDF')
body+='<h2>逐簇证据与处置</h2>'+table(m[['H30_cluster','cells','preview_fine_state','stable_panel','matched_batches','matched_sources','core_fraction_original','dominant_source_fraction','step3_disposition','new_evidence_note']].rename(columns={'H30_cluster':'原簇','cells':'细胞数','preview_fine_state':'细分状态提案','stable_panel':'跨PC稳定marker','matched_batches':'配对批次','matched_sources':'配对来源','core_fraction_original':'共同核心比例','dominant_source_fraction':'最大来源比例','step3_disposition':'建议','new_evidence_note':'补充证据'}))
body+='<h2>相对初版更新</h2>'+table(changes)
body+='<h2>论文原图：按原比例显示，可点击放大</h2><p>图间尺度、点径、细胞全集不统一，不能用空白面积直接排名。以下均为现有原图，不是重新绘制或生成。</p>'
for f,title,url in images:
 body+=figure(f,title)
 if url:body+='<p><a href="'+url+'">论文PubMed记录</a></p>'
body+='<h2>方法对照与缺失参数</h2>'+table(methods)
body+='<h2>完整结论与边界</h2>'+render_note((R/'结论与注释方案.md').read_text(encoding='utf-8'))
body+='<h2>下载与已完成证据</h2><ul>'
for f in sorted(T.glob('*.csv')):body+='<li>'+link(f,f.stem)+'</li>'
for f,title in [(R/'结论与注释方案.md','结论原文'),(RUN/'environment_preflight.json','环境合成预检'),(RUN/'scientific_input_manifest.json','科学输入保全清单'),(ROOT/'reports/代表样本独立上游对照_20261026_v1/00_对照结果.html','第二步：独立上游24图'),(ROOT/'reports/聚类入口记忆群核查_20261026_v1/00_入口核查结果.html','第一步：入口审核'),(ROOT/'reports/作者代码参数独立重跑_20261025_v1/00_新旧UMAP对照.html','作者参数独立重跑'),(ROOT/'reports/陆瑶团队血管单细胞论文方法核查_20261023_v1/00_阅读入口.html','同团队论文完整核查档案')]:body+='<li>'+link(f,title)+'</li>'
body+='</ul>'
css='body{font-family:Microsoft YaHei,sans-serif;max-width:1360px;margin:30px auto;padding:0 24px;line-height:1.8;color:#21394a;background:#f4f7f9}figure{background:white;padding:18px;margin:24px 0}img{max-width:100%;height:auto;display:block;margin:auto}figcaption{font-weight:bold;margin:10px 0}.note{background:#e3eef7;padding:18px;border-left:5px solid #2868b2}table{border-collapse:collapse;background:white;font-size:13px}td,th{border:1px solid #ccd6df;padding:9px;min-width:75px;text-align:left}.scroll{overflow:auto}a{color:#155f9a}h2{margin-top:40px}'
entry=R/'00_状态分层与论文对照.html'
entry.write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>第三步独立预览</title><style>'+css+'</style><body>'+body+'</body></html>',encoding='utf-8')
assert p.barcode.equals(original.barcode) and p.original_H30_cluster.equals(original.original_H30_cluster)
assert p.preview_major_code.equals(original.preview_major_code)
assert np.array_equal(p[['UMAP1','UMAP2']].values,u[['UMAP1','UMAP2']].values)
assert m.cells.sum()==16323 and main.cells.sum()==16323
for row in manifest:assert sha(ROOT/row['path'])==row['sha256']
import re
for target in re.findall(r'(?:src|href)="([^"]+)"',entry.read_text(encoding='utf-8')):
 if not target.startswith('https://'):assert (R/html.unescape(target)).resolve().exists(),target
receipt=dict(status='GENERATED_PENDING_VISUAL_QA',cells=16323,clusters=13,display_layers=4,figures_png=3,figures_pdf=3,scientific_input_hashes_unchanged=True,cell_membership_and_coordinates_exact=True,formal_annotation_changed=False,new_upstream=False,new_expression_gates=False,original_preview_preserved=True,script_sha256=sha(Path(__file__)))
(RUN/'verification.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=True))
