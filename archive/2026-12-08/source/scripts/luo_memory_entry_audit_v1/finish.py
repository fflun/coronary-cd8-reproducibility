from pathlib import Path
import os,json,hashlib,sys,html
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_MEMORY_ENTRY_AUDIT_v1/run01'
TAB=ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1';FIG=ROOT/'results/figures/LUO_MEMORY_ENTRY_AUDIT_v1'
REP=ROOT/'reports/聚类入口记忆群核查_20261026_v1'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def writej(p,z):p.write_text(json.dumps(z,ensure_ascii=False,indent=2),encoding='utf-8')
FIG.mkdir(exist_ok=False,parents=True)
font=Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():font_manager.fontManager.addfont(str(font));plt.rcParams['font.family']=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams['axes.unicode_minus']=False
f=pd.read_csv(TAB/'focus_RNA_ADT_cell_evidence.csv.gz',keep_default_na=False,low_memory=False)
r=pd.read_csv(TAB/'ADT_sample_reference_quantiles.csv');s=pd.read_csv(TAB/'focus_ADT_by_sample.csv')
q=pd.read_csv(TAB/'focus_reasons.csv')
# Complementary review table: retain original competing-lineage reasons rather than treating as rescue.
review=f[f.CD8_entry_reviewed_v1.eq('HOLD')&f.relative_CD8_protein_support].copy()
review['interpretation']='relative_ADT_pattern_for_review_only; original HOLD preserved; doublet/ambient unresolved'
review.to_csv(TAB/'all_HOLD_relative_ADT_review_NOT_recovered.csv.gz',index=False,encoding='utf-8-sig')
matching=[]
for cl in [5,12]:
 z=s[s.cluster.eq(cl)&s.audit_bucket.eq('clean_T_CD8_both_undetected')&s.n.ge(10)]
 matching.append(dict(early_cluster=cl,evaluable_sample_clusters=len(z),cells=int(z.n.sum()),CD8_protein_closer_CD4_reference=int((z['CD8A.1_minus_CD4_reference_median'].abs()<z['CD8A.1_minus_CD8_reference_median'].abs()).sum()),CD4_protein_closer_CD4_reference=int((z['CD4.1_minus_CD4_reference_median'].abs()<z['CD4.1_minus_CD8_reference_median'].abs()).sum())))
pd.DataFrame(matching).to_csv(TAB/'sample_median_reference_comparison.csv',index=False)
keys=['KEEP','clean_T_CD8_both_undetected','competing_RNA_signal','clean_insufficient_T','clean_T_CD8_support_insufficient','hard_exclude']
labels=['保留','T证据足/CD8双未检出','竞争谱系RNA信号','T证据不足','其他CD8支持不足','既有排除']
colors=['#278577','#e6a33c','#737da6','#adb5bd','#d6c7a9','#444b55']
fig,ax=plt.subplots(figsize=(11,4.7));left=np.zeros(2)
for k,lab,c in zip(keys,labels,colors):
 vals=np.array([q.loc[q.cluster.eq(cl)&q.audit_bucket.eq(k),'n'].sum() for cl in [5,12]])
 ax.barh([0,1],vals,left=left,color=c,label=lab)
 for y,n,l in zip([0,1],vals,left):
  if n>=100:ax.text(l+n/2,y,str(n),ha='center',va='center',fontsize=10,color='white' if k in ['KEEP','competing_RNA_signal'] else 'black')
 left+=vals
ax.set_yticks([0,1],['早期5群 Naive/Tcm\n3927个细胞','早期12群 混合记忆\n957个细胞']);ax.invert_yaxis();ax.set_xlabel('细胞数（5个来源，原入口决定）')
ax.set_title('低保留率的原因需要拆开：待定不等于漏掉的CD8',loc='left',pad=15)
ax.legend(loc='upper left',bbox_to_anchor=(0,-.23),ncol=3,frameon=False,fontsize=9);ax.spines[['top','right']].set_visible(False)
fig.text(.02,.02,'来源：冻结T图谱入口及逐细胞RNA证据；描述计数，无统计检验；2026-10-26 / v1',fontsize=8)
fig.subplots_adjust(left=.19,bottom=.29,right=.98,top=.84)
fig.savefig(FIG/'01_入口原因.png',dpi=170);fig.savefig(FIG/'01_入口原因.pdf');plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(13,5.8),sharex=True)
group_specs=[('CD4参照',None,None,'CD4','#8b8f98'),('CD8参照',None,None,'CD8','#278577'),('5群保留',5,'KEEP',None,'#278577'),('5群待定\nCD8 RNA双未检出',5,'clean_T_CD8_both_undetected',None,'#e6a33c'),('12群保留',12,'KEEP',None,'#278577'),('12群待定\nCD8 RNA双未检出',12,'clean_T_CD8_both_undetected',None,'#e6a33c')]
for ax,g,title in zip(axes,['CD8A.1','CD4.1'],['CD8蛋白','CD4蛋白']):
 tick=[]
 for j,(label,cl,b,typ,c) in enumerate(group_specs):
  if typ:vals=r.loc[r.reference_evaluable,f'{typ}_{g}_q50'].to_numpy()
  else:vals=s.loc[s.cluster.eq(cl)&s.audit_bucket.eq(b)&s.n.ge(10),g+'_median_CLR'].to_numpy()
  # Deterministic display offsets, no inference or selection.
  offset=np.linspace(-.13,.13,len(vals))
  ax.scatter(j+offset,vals,c=c,s=24,alpha=.75)
  if len(vals):ax.plot([j-.23,j+.23],[np.median(vals)]*2,color='#202a35',lw=2)
  tick.append(label+'\nn='+str(len(vals)))
 ax.set_xticks(range(6),tick,fontsize=8);ax.set_title(title,loc='left');ax.set_ylabel('样本内蛋白CLR中位数');ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.18)
fig.suptitle('主来源的待定群整体更接近CD4参照，而非大量隐匿的CD8',x=.05,ha='left',fontsize=14)
fig.text(.05,.035,'GSE314596；每点=1个sample_batch内该群中位数，群内≥10细胞；参照每组≥20细胞。\n两种抗体各自比较，不直接比较跨抗体绝对强度；非同型CLR(270项)，无阳性门/无P值；2026-10-26 / v1。',fontsize=9)
fig.subplots_adjust(left=.06,right=.98,top=.85,bottom=.28,wspace=.2)
fig.savefig(FIG/'02_样本内蛋白对照.png',dpi=170);fig.savefig(FIG/'02_样本内蛋白对照.pdf');plt.close(fig)
before=json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8'));assert all(sha(ROOT/z['path'])==z['sha256'] for z in before)
assert len(f)==4355 and f.barcode.is_unique and len(review)==54
assert review.CD8_entry_reviewed_v1.eq('HOLD').all() and int(f.priority_review_only.sum())==3
assert np.array_equal(f.priority_review_only,(f.audit_bucket.eq('clean_T_CD8_both_undetected')&f.naive_memory_hits.ge(2)&f.relative_CD8_protein_support))
assert len(r)==26 and r.reference_evaluable.all() and r.reference_direction_ok.all()
summary={'status':'AUDIT_COMPLETE_WITH_IDENTITY_LIMITATIONS','date':'2026-10-26','focus_cells':4884,'focus_KEEP':1001,'focus_HOLD':3859,'focus_DROP':24,'focus_ADT_matched':4355,'focus_without_ADT_this_audit':529,'HOLD_with_ADT':int(f.CD8_entry_reviewed_v1.eq('HOLD').sum()),'clean_double_undetected_ADT_cells':1858,'strict_priority_review':3,'all_HOLD_relative_ADT_review':len(review),'relative_ADT_review_buckets':review.audit_bucket.value_counts().to_dict(),'sample_median_comparison':matching,'formal_changes':0,'input_unchanged':True,'not_run':['independent upstream reclustering','new formal annotation','doublet recomputation','rescue or new cell membership'],'technical_notes':['pandas mixed percent_mt field parsed with explicit numeric coercion; missing values retained','Windows SSH client cleanup crash after complete JSON and remote exit0; reconciled, no export replay'],'versions':{'matplotlib':matplotlib.__version__}}
writej(RUN/'audit_complete.json',summary)
text='''# 第一步结果：记忆群低保留率，是否说明漏掉大量CD8？

2026-10-26｜只读核查完成，身份仍有待验证项。未改正式细胞名单、注释或旧结果；未启动第二步独立聚类或第三步状态整理。

## 结论

主来源蛋白证据不支持“早期Naive/Tcm低保留率主要意味着大量记忆CD8被漏选”这一解释。RNA中的CD4未检出不等于真实CD4阴性：在早期5/12群的CD8A/B RNA双未检出待定细胞中，蛋白整体更接近CD4参照。前一次核查把低保留率列为优先怀疑点是合理的，但不能继续把这种怀疑当作漏选已经成立。

这也不证明入口完美、其他来源质量合格，或UMAP紧密的唯一原因已经找到。这里只完成两个早期记忆群的入口证据审核。

## 已验证：入口执行与保留原因

49783个早期T图谱细胞的既有入口决定全部可准确复现，未发现这一入口转换中的barcode错配或规则执行错误；这不覆盖更早的原始质控正确性。早期5群和12群共4884个细胞：KEEP 1001、HOLD 3859、DROP 24。

HOLD互斥分解：2036个无原规则竞争谱系门槛触发、T证据至少2、CD8A/B均未检出；1487个触发竞争谱系门槛；324个无竞争门槛触发但T证据不足；12个其他CD8支持不足。这里“无竞争信号”仅指未达到原RNA规则，不代表真实谱系阴性。

早期5群1738个干净双未检出细胞仍有TCF7/LEF1/CCR7等记忆信号；这些程序也可存在于CD4记忆细胞，不能用记忆marker反向认证CD8。检测深度差异存在：早期5群在16个可配对样本内，HOLD相对KEEP的UMI中位数差的中位数为-1126，检测基因数差为-237.25。早期12群仅3个可配对样本，相应差为+562.5和+103.5。因此不能统一归结为待定细胞测序深度低。

![入口原因](../../results/figures/LUO_MEMORY_ENTRY_AUDIT_v1/01_入口原因.png)

## 已验证：主来源的蛋白改变了判断

复用作者对象既有蛋白缓存，逐键匹配41401个GSE314596 T图谱细胞，样本全部一致。其中重点记忆群4355个有蛋白配对（占4884的89.2%），其余529个来自其他来源，本轮未获得对应蛋白证据。

无竞争门槛触发且CD8 RNA双未检出的2036个待定细胞中，1858个来自GSE314596，可以作蛋白核查：

|早期群与状态|细胞数|CD8A蛋白CLR中位数|CD4蛋白CLR中位数|
|---|---:|---:|---:|
|5群KEEP|739|2.979|0|
|5群HOLD，T证据足/CD8 RNA双未检出|1643|0|2.200|
|12群KEEP|184|3.205|0|
|12群HOLD，T证据足/CD8 RNA双未检出|215|0|2.474|

同一抗体跨组比较，不能跨抗体直接比绝对值；0是计数/CLR的观测值，不是经流式门认定的阴性。26个样本均有足够的内部CD4/CD8参照（每种至少20细胞），两个参照的CD4/CD8蛋白中位数方向均符合预期。

分样本看，早期5群21/21个可评估样本、12群4/4个可评估样本，其待定群的CD8和CD4蛋白中位数都更靠近CD4参照。可评估要求目标群≥10细胞；两群的样本可能重叠，不能合称25位患者。这个判断来自群体/样本分布，不能逐一判定1858个都是CD4。

![蛋白对照](../../results/figures/LUO_MEMORY_ENTRY_AUDIT_v1/02_样本内蛋白对照.png)

## 需要保留的例外与缺口

预先固定的严格相对蛋白筛查发现3个优先复核细胞，分布在3个样本（早期5群2个、12群1个）：原HOLD、T证据和记忆程序支持、CD8 RNA双未检出，且蛋白符合相对CD8参照条件。3个的作者标签均为TCells，均未触发既有高nFeature/低复杂度标记，但这些不替代双细胞核查。其中12群细胞只有IL7R/LTB等记忆支持，不可称TCF7高表达干细胞样。

同样的相对蛋白条件用于所有HOLD，另有46个保留竞争谱系RNA信号、5个T/CD8支持不足，合计54个需人工解释的RNA-蛋白不一致细胞，名单完整保留。46个不能自动当成环境RNA污染而忽略冲突；也可能涉及混合细胞或真实谱系边界。54个不是恢复名单，3个更不是“漏选总数”。这个严格筛查在当前923个KEEP记忆细胞中也仅194个命中，具有明显选择性，未命中不能证明不是CD8。

其他来源529个重点细胞（其中178个为干净CD8 RNA双未检出待定）本轮没有匹配蛋白证据。作者TCells标签仅提供大类支持；重点群还有19个作者非T标签记录（17个HOLD、2个KEEP），已在逐细胞表保留冲突，不能单凭任一标签裁决。CD8B抗体未提供，不补成0。缓存不包含待定细胞的完整双细胞分数链路，本次未重跑双细胞、环境RNA校正或TCR分析。

## 下一步判断

不建议把HOLD记忆群整体加回来。现有蛋白证据支持维持正式入口，保留54个相对蛋白证据不一致细胞的审核记录，3个清晰优先项仍需完整谱系/双细胞证据才可决定是否恢复。

第一步已经把“大量记忆CD8因为RNA漏检而被漏选”从主要怀疑降为尚有少量例外及来源缺口的问题。是否需要第二步独立样本上游对照，仍按用户后续安排；本次没有启动。

## 方法、文件与执行范围

- 所有旧科学输入前后SHA一致；49783个入口决定一致；41401个蛋白键及样本一致；原ADT data的CLR重构最大绝对差2.44e-15；缓存哈希前后一致。
- Python/R合成预检均通过；蛋白从原counts一次计算非同型CLR，270项分母；未修改核心算法或建立正式蛋白阳性门。未做疾病比较或P值推断。
- 技术记录：原percent_mt列混合缺失表示，按显式数值解析保留缺失。远端提取正常结束，本地SSH在收尾时异常退出；完整JSON和远端exit0已核实，无重复提取。记录位于本轮logs。
- [核查范围与预先固定方法](核查范围与方法.md)
- [逐细胞RNA证据](../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/focus_cell_evidence.csv.gz)
- [逐细胞RNA与蛋白证据](../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/focus_RNA_ADT_cell_evidence.csv.gz)
- [3个严格优先复核项，非恢复名单](../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/priority_review_NOT_recovered_cells.csv)
- [54个HOLD相对蛋白审核项，非恢复名单](../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/all_HOLD_relative_ADT_review_NOT_recovered.csv.gz)
- [分样本蛋白参照](../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/ADT_sample_reference_quantiles.csv)

证据等级：上述人数、匹配、RNA/蛋白分布已验证；待定细胞的最终谱系、双细胞状态及对UMAP拥挤的因果贡献待验证；第二步独立上游计算和第三步主要状态整理仍是计划。
'''
(REP/'核查结论.md').write_text(text,encoding='utf-8')
# Simple standalone entry with direct evidence links; no network assets.
links=[('详细结论','核查结论.md'),('范围与方法','核查范围与方法.md'),('3个优先复核项','../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/priority_review_NOT_recovered_cells.csv'),('全部54个相对蛋白审核项','../../results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/all_HOLD_relative_ADT_review_NOT_recovered.csv.gz')]
page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>记忆群入口核查</title><style>body{font:17px/1.7 "Microsoft YaHei",sans-serif;max-width:1100px;margin:40px auto;padding:0 24px;color:#263238;background:#fafbfc}h1{font-size:30px}img{max-width:100%;background:white}a{color:#076c86}section{background:white;padding:20px;border-radius:12px;margin:20px 0}.note{color:#59666e}</style><h1>第一步完成：记忆群入口核查</h1><p class="note">2026-10-26 · 独立只读结果 · 正式名单与旧图未变</p><section><b>蛋白证据不支持“大量记忆CD8被漏选”是低保留率的主要解释。</b><p>主来源中，CD8 RNA双未检出的待定群整体更接近CD4蛋白参照。不能仅靠TCF7、LEF1、CCR7等记忆信号判定它们属于CD8。</p><p>仍保留3个严格优先复核项；包括其他原因在内共有54个相对蛋白证据审核项。它们均未恢复，不能当作漏选总数。其他来源529个细胞的蛋白证据仍缺。</p></section>'
for name in ['01_入口原因','02_样本内蛋白对照']:page+=f'<img src="../../results/figures/LUO_MEMORY_ENTRY_AUDIT_v1/{name}.png" alt="{name}">'
page+='<section><b>结果与证据</b><ul>'+''.join(f'<li><a href="{u}">{html.escape(l)}</a></li>' for l,u in links)+'</ul><p>未启动第二步独立上游重跑、第三步状态注释，也未修改正式细胞入口。</p></section></html>'
(REP/'00_入口核查结果.html').write_text(page,encoding='utf-8')
manifest=[]
for base in [TAB,FIG,REP]:
 for p in base.iterdir():
  if p.is_file():manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
writej(RUN/'delivery_manifest.json',manifest)
print(json.dumps(summary,ensure_ascii=False,indent=2))
