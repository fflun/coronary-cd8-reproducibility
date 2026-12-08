"""Issue independent, scope-qualified annotations and evidence report; preserve old labels."""
from pathlib import Path
import sys,os,json,hashlib,re,html,shutil
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':11,'svg.fonttype':'none'})
R=ROOT/'results/LUO_B5_ADJUDICATION_v1/run01';T=ROOT/'results/tables/LUO_B5_ADJUDICATION_v1'
P=ROOT/'reports/B5_CD8身份与naive边界审定_20261115_v1'
F=ROOT/'results/figures/LUO_B5_ADJUDICATION_v1';F.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
assert json.loads((R/'analysis_complete.json').read_text())['status']=='EVIDENCE_ANALYSIS_COMPLETE'
assert not (R/'delivery_complete.json').exists()
x=pd.read_csv(T/'B5_all_evidence.csv.gz',low_memory=False).set_index('barcode')
nohold=x.identity_evidence_supported&~x.existing_scrublet_audit_high
assert len(x)==829 and nohold.sum()==807
name='TCF7hi CD8 T（罗人源stem-like转录定义）'
plotname='TCF7hi CD8 T'
out=x[['dataset','sample_batch','BASE_cluster','H30','review_disposition','author_cell_type',
 'identity_evidence_supported','prior_identity_hold','relative_CD8_protein_review','source_label_discrepant',
 'recovered_scrublet_score','existing_scrublet_audit_high']].copy()
out['annotation_decision']=np.select([nohold,x.prior_identity_hold&x.existing_scrublet_audit_high,x.prior_identity_hold],
 ['NAMED_TRANSCRIPTOMIC_STATE','HOLD_IDENTITY_AND_QC','HOLD_CD8_IDENTITY'],default='HOLD_QC_AUDIT_RISK')
out['independent_annotation']=np.where(nohold,name,'待定T细胞（本轮不授予stem-like名称）')
out['recommended_plot_label']=np.where(nohold,plotname,'B5待定')
out['annotation_level']='Luo human Fig3.11 cluster-level transcriptomic definition; migrated to coronary dataset'
out['naive_boundary_adjudication']='NAIVE_EARLY_MEMORY_BIASED_NOT_RESOLVED_FROM_STEMLIKE'
out['specific_stemlike_identity_established']=False
out['functional_stemness_established']=False
out['new_CD8_entry_gate']=False
out['annotation_version']='LUO_B5_ADJUDICATION_v1/run01'
out['formal_atlas_replaced']=False
out['reason']=np.select([nohold,x.prior_identity_hold&x.existing_scrublet_audit_high,x.prior_identity_hold],
 ['Existing multigene CD8 entry plus RNA/previous ADT evidence; current cluster matches Luo human TCF7hi transcriptional description; naive alternative remains.',
  'CD8 identity unresolved and prior Scrublet audit score >0.2; not a certified doublet.',
  'CD8A/B RNA undetected; prior multimarker protein review not sufficient to resolve identity.'],
 default='Prior Scrublet audit score >0.2; conservative independent naming hold, not a confirmed doublet or deletion.')
out.to_csv(T/'B5_independent_annotation_829.csv',encoding='utf-8-sig')
out[nohold].to_csv(T/'named_TCF7hi_CD8_807.csv',encoding='utf-8-sig')
out[~nohold].to_csv(T/'held_identity_or_QC_22.csv',encoding='utf-8-sig')
flow=out.groupby(['sample_batch','annotation_decision']).size().rename('cells').reset_index()
flow.to_csv(T/'annotation_flow_by_sample.csv',index=False)
counts=out.annotation_decision.value_counts().to_dict()
assert counts=={'NAMED_TRANSCRIPTOMIC_STATE':807,'HOLD_CD8_IDENTITY':11,'HOLD_QC_AUDIT_RISK':10,'HOLD_IDENTITY_AND_QC':1}
cases=pd.read_csv(T/'B5_specific_review_cases.csv',low_memory=False).set_index('barcode')
cases=cases.rename(columns={'reason':'previous_review_reason'}).join(out[['annotation_decision','independent_annotation','reason']],validate='one_to_one')
cases['case_review_note']='Existing QC flag retained as uncertainty; no automatic doublet certification.'
cases.loc[cases.prior_identity_hold,'case_review_note']='RNA T evidence retained. CD8 RNA absent; protein patterns range from no CD8 detection to partial CD8 signal or CD4/CD8 co-signal. Existing screen is not a negative identity test; unresolved, no RNA>0 hard exclusion applied to the object.'
cases.loc[cases.legacy_T_lineage_hits.lt(2)&~cases.prior_identity_hold,'case_review_note']='Sparse CD3D/CD3E/TRAC RNA assessed with CD3G, CD3 protein, CD8 RNA/protein and parent T/NK context. These are supportive working identities, not a new universal gate.'
cases.loc[cases.source_label_discrepant,'case_review_note']='Source Fibroblast1 label conflicts with CD3D/CD3G/TRAC and CD8B RNA, CD3/TCR/CD8 protein and parent T context; COL1A1/MYH11/LYZ/LST1 panel not coherent for fibroblast/myeloid identity. Retain supported CD8 working identity; source label preserved; no genotype/doublet certainty claim.'
cases.to_csv(T/'specific_cases_adjudicated.csv',encoding='utf-8-sig')
z=pd.read_csv(T/'state_marker_summary.csv'); core=z[(z.group=='B5_identity_supported_no_QC_flag')&z.feature.isin(['TCF7','CCR7','SELL','CD44'])]
u=pd.read_csv(T/'state_sample_evidence.csv'); valid=u[(u.group=='B5_identity_supported_no_QC_flag')&u.cells.ge(10)&u.feature.eq('TCF7')]
assert len(valid)==19
pairs=pd.read_csv(T/'sample_paired_evidence.csv')
q=pairs[(pairs.target=='B5_identity_supported_no_QC_flag')&(pairs.reference=='B6_boundary')]
summary=pd.read_csv(T/'sample_paired_summary.csv')
s=summary[(summary.target=='B5_identity_supported_no_QC_flag')&(summary.reference=='B6_boundary')]
assert s.samples.eq(17).all()
def save(fig,n):
 fig.savefig(F/(n+'.png'),dpi=150,bbox_inches='tight',facecolor='white')
 fig.savefig(F/(n+'.svg'),bbox_inches='tight',facecolor='white');plt.close(fig)
# Existing UMAP is only a membership locator, never re-fitted or used as a selection criterion.
um=pd.read_csv(ROOT/'results/PROJECT_CD8_STABILITY_v1/run01/remote/BASE_labels_umap.csv.gz').set_index('barcode')
cols=[k for k in um if 'UMAP' in k.upper()]
assert len(cols)==2,cols
fig,ax=plt.subplots(figsize=(10,6.5))
ax.scatter(um[cols[0]],um[cols[1]],s=2,color='#d5dce3',rasterized=True)
for mask,col,lab in [(nohold,'#087f8c','TCF7hi工作注释 807'),(~nohold,'#d46a1e','身份或QC待定 22')]:
 y=um.loc[x.index[mask]];ax.scatter(y[cols[0]],y[cols[1]],s=12,color=col,label=lab,rasterized=True)
ax.set(xlabel='原BASE UMAP 1',ylabel='原BASE UMAP 2',title='B5审定名单在原坐标中的位置')
ax.legend(frameon=False,markerscale=2);ax.spines[['top','right']].set_visible(False)
fig.text(.1,-.02,'GSE314596；原12,688细胞坐标全部复用。807为罗人源转录定义的工作注释，naïve边界仍未解析；\n22仅从本轮命名名单暂缓，未从旧对象删除。名称不代表功能性干性或每细胞共表达全部marker。v1/run01。',fontsize=9)
save(fig,'01_existing_UMAP_annotation_overlay')
fig,axes=plt.subplots(1,3,figsize=(14,4.8))
for ax,f,title in zip(axes,['CLR_CD45RA','CLR_CD45RO','ADT_CLR_CD95'],['CD45RA：16/17样本较高','CD45RO：17/17样本较低','CD95：16/17样本较低']):
 w=q[q.feature.eq(f)];ax.scatter(w.value_reference,w.value_B5,s=28,color='#087f8c')
 lim=max(w.value_reference.max(),w.value_B5.max())*1.08;ax.plot([0,lim],[0,lim],'--',color='#aab4bf');ax.set_xlim(0,lim);ax.set_ylim(0,lim)
 ax.set(xlabel='B6：样本内蛋白中位CLR',ylabel='807名单：样本内蛋白中位CLR',title=title)
 ax.spines[['top','right']].set_visible(False)
fig.suptitle('naïve／早期记忆偏向仍需保留在解释中',fontsize=17,y=1.04)
fig.text(.05,-.07,'每点同一sample_batch；两侧各≥10细胞，17个配对样本。B6是邻近混合边界，不是经认证的纯naïve或Tscm对照。\n比较同一抗体的连续表达，不设置新阳性门；CD95属于补充排查，不是罗图3.11的原始硬阈值。GSE314596，v1/run01。',fontsize=9)
fig.tight_layout();save(fig,'02_naive_boundary_paired_protein')

decision={
 'status':'ADJUDICATION_COMPLETE_WITH_LIMITS','date':'2026-11-15','counts':counts,
 'working_annotation':name,'recommended_plot_label':plotname,'named_cells':807,
 'scope':'human Fig3.11-like transcriptomic state, current H30 B5 membership; not an author-parameter re-fit',
 'identity_result':'817 have retained RNA/previous ADT CD8 evidence; 12 unresolved. Eleven prior QC risk flags overlap one identity hold; named list omits union22 conservatively.',
 'naive_boundary_result':'Naive/early-memory-biased; no credible pure-naive reference and no validated boundary separating specific stemlike cells. No binary single-cell naive/stemlike cut manufactured.',
 'specific_stemlike_identity':'NOT_ESTABLISHED','functional_stemness':'NOT_ESTABLISHED',
 'full_match_claim':'NOT_MADE','independent_working_annotation_only':True,
 'named_samples_ge10':19,'B5_B6_paired_samples':17,
 'scientific_adaptations':['Existing >0.2 Scrublet audit flag used only for conservative naming hold, not author doublet call or object deletion.',
 'Luo carotid expression definition applied to coronary data; naive/early-memory ambiguity retained.',
 'Additional CD45RA/RO/CD95/ADT evidence is separate from Luo core markers, no new protein positivity gate.'],
 'external_primary_reference':{'title':'Gattinoni et al. A human memory T cell subset with stem cell-like properties','url':'https://www.nature.com/articles/nm.2446','doi':'10.1038/nm.2446','access_date':'2026-11-15','role':'Only supports distinction of classic human Tscm from naive-like phenotype; does not replace Luo Fig3.11 definition or create a new gate.'},
 'technical_repair':'Initial analyze.py parse failed before execution due to an unclosed parenthesis; syntax fixed and local workflow completed once. Report join then found a pre-existing reason field; preserved it as previous_review_reason and resumed rendering only. No scientific rerun or remote connection.'}
dump(R/'adjudication_decision.json',decision)
txt=f'''# B5 CD8身份与naïve边界：独立审定结果

2026-11-15；LUO_B5_ADJUDICATION_v1/run01。用户授权完成两项审定，符合对应论文定义的命名。旧对象、旧图及正式注释不替换。

## 本次可采用的名称

807个细胞在独立表中命名为 **{name}**，图上短名为 **{plotname}**。这个名称限于罗图3.11的群体转录特征；其亚状态注明 **naïve／早期记忆偏向，具体边界未定**。没有认证807个都是已经排除naïve的特异stem-like/Tscm/Tpex，也未宣称每个细胞共同表达四个marker。

这一工作注释与“纯stem-like名单”是两个问题。人源图3.11没有发布可机械执行的全套逐细胞阈值；按其群体表达描述，B5具有对应性。新增审定证据仍不足以把naïve与特异stem-like切成可信的两份名单，不能将此写成“全部鉴别标准均已通过”。如果要求严格排除naïve后才统计stem-like，其名单仍未建立，不能把807直接当该终点计数。

## 第一项：CD8身份审定

|处理|细胞数|依据|
|---|---:|---|
|独立TCF7hi转录型工作注释|807|保留原多marker入口，补核CD8 RNA或既有蛋白支持，未触发下列待定项|
|仅CD8身份待定|11|CD8A/B RNA均未检出，已有蛋白与父T背景仍不足以确定CD8|
|仅QC风险待定|10|既有Scrublet审计高分，保守暂缓本轮命名；不等同确证双细胞|
|身份与QC同时待定|1|以上两项重叠|
|合计|829|807＋22，均仍保留在原对象|

原12个身份待定者逐一保留了蛋白与同样本参考分布，未简单以CD8 RNA未检出删除。部分细胞有CD8蛋白支持，但RNA缺失、蛋白较弱或混合信号尚不能充分定性。8个T谱系三基因计数较稀疏的细胞另核CD3G、CD3蛋白、TCR与父T背景，保留为支持的工作身份。源作者标为Fibroblast1的一例有CD3D/CD3G/TRAC、CD8B及TCR/CD3/CD8蛋白证据，未见面板中的一致纤维细胞程序，保留CD8工作身份，并保全原标签冲突记录。

**修复了旧导出缺列问题**：父层表的B5 Scrublet分数829个均为空，另一旧导出仅保留11个高分。已从原始metadata逐条恢复829个分数，与既有恢复附表逐值相同；原高分标记保持一致。没有重新运行Scrublet，没有把空值当低风险。0.2是既有审计敏感性线，不是罗原法双细胞阈值；本次仅作独立命名的保守待定标记。

## 第二项：naïve／早期记忆边界审定

807名单的核心RNA检出率：TCF7 68.5%、CCR7 77.1%、SELL 73.6%、CD44 67.0%。19个样本各≥10细胞。核心表达仍支持罗人源TCF7hi描述，但非特异干性证明。

与B6在17个同样本内、每侧≥10细胞比较：

- CCR7/SELL/LEF1在17/17较高，TCF7在15/17较高；NKG7/GZMK/CCL5在17/17较低。
- CD45RA蛋白在16/17较高，CD45RO在17/17较低，CD95在16/17较低。
- CD44 RNA在14/17较低，但并非阴性；CD44蛋白多数样本中位数相同，不能设置一个未经验证的0/非0门强行分群。
- 既有naïve归巢程序在17/17较高，记忆维持程序方向混合（9高8低）；它们是项目补充程序，并非作者原始UCell基因集，未冒称已复现作者功能评分。

这些证据支持naïve／早期记忆偏向，不能将B5独立认证为已排除naïve的特异stem-like群。B6本身是混合边界，不是纯naïve金标准；这里的样本配对也不是疾病统计。CD45RA/RO/CD95比较均使用相同抗体在相同样本内的连续值，没有新阳性阈值。

补充原始文献：[Gattinoni等，Nature Medicine 2011](https://www.nature.com/articles/nm.2446)将经典人Tscm与naïve样表型结合的记忆标志及功能证据相联系。这里只借助它约束解释；不将其CD95标准冒称罗图3.11的规则，不因当前CD95相对低便宣布每个细胞为naïve。

## 论文依据与当前差别

罗原论文印刷24页区分小鼠naïve与Tcf7hi，32–34页的人源颈动脉部分按CD8背景、TCF7及CCR7/SELL/CD44表达描述对应群，52页说明功能验证不足。当前B5仍是GSE314596冠脉H30对照簇。此次完成的是对应定义的独立注释与边界审定，不是更改上游参数或作者完整流程复现。

## 交付与后续用途

- [829个细胞完整独立注释](../../results/tables/LUO_B5_ADJUDICATION_v1/B5_independent_annotation_829.csv)
- [807个TCF7hi工作注释名单](../../results/tables/LUO_B5_ADJUDICATION_v1/named_TCF7hi_CD8_807.csv)
- [22个待定者及原因](../../results/tables/LUO_B5_ADJUDICATION_v1/held_identity_or_QC_22.csv)
- [逐样本流转](../../results/tables/LUO_B5_ADJUDICATION_v1/annotation_flow_by_sample.csv)
- [具体疑点逐条审定](../../results/tables/LUO_B5_ADJUDICATION_v1/specific_cases_adjudicated.csv)
- [样本内marker、蛋白与程序对照](../../results/tables/LUO_B5_ADJUDICATION_v1/sample_paired_summary.csv)
- [审定决策与解释范围](../../results/LUO_B5_ADJUDICATION_v1/run01/adjudication_decision.json)

建议下一步：在项目图件和方法中使用“TCF7hi CD8 T”主标签，注明罗人源stem-like转录定义及naïve边界；后续比较首先针对这个可复核的转录状态。特异stem-like终点保持未建立，不将本次工作名单直接替换旧A/B研究终点，也不为得到单独岛状图继续删细胞。
'''
(P/'审定结论与命名范围.md').write_text(txt,encoding='utf-8')
table=out.annotation_decision.value_counts().rename_axis('审定结果').reset_index(name='细胞数').to_html(index=False,border=0)
ct=core[['feature','detected_pct']].rename(columns={'feature':'核心marker','detected_pct':'807名单RNA检出率%'}).round(1).to_html(index=False,border=0)
body=f'''<!doctype html><html lang="zh"><meta charset="utf-8"><title>B5身份与naïve边界审定</title><style>body{{max-width:1100px;margin:34px auto;padding:0 24px;font:17px/1.75 "Microsoft YaHei",sans-serif;color:#193247}}h1{{font-size:28px}}h2{{font-size:22px}}img{{width:100%}}table{{border-collapse:collapse}}td,th{{padding:6px 12px;border:1px solid #d6dee7}}.lead{{padding:20px;background:#e7f3f2;border-left:5px solid #087f8c}}.note{{padding:18px;background:#fff3e7}}a{{color:#08758b}}</style>
<h1>B5：CD8身份与naïve边界审定</h1><p>2026-11-15 · GSE314596 · LUO_B5_ADJUDICATION_v1/run01</p>
<div class="lead"><b>807个：{name}</b><br>限于罗人源群体转录定义；亚状态保留naïve／早期记忆偏向。22个身份或QC风险待定。</div>
<div class="note"><b>尚未建立排除naïve后的特异stem-like名单。</b>工作注释不等于经典Tscm、Tpex或功能性干性已认证；所有旧对象、正式名单和注释保留。</div>
<h2>CD8身份与QC</h2>{table}<p>817个有保留的CD8 RNA／既有蛋白支持；12个身份待定。11个既有Scrublet高分风险与身份待定重叠1个，保守暂缓其本轮命名。未删细胞，未新设双细胞阈值。</p>
<img src="../../results/figures/LUO_B5_ADJUDICATION_v1/01_existing_UMAP_annotation_overlay.png">
<h2>论文核心表达仍支持对应TCF7hi群</h2>{ct}<p>807名单有19个样本各≥10细胞。marker是群体表达证据，不要求每个细胞共同检出全部基因，也不据此认证干性功能。</p>
<h2>naïve边界的实际审定结果</h2><p>17个样本内与B6对照：CD45RA在16个较高、CD45RO在17个较低、CD95在16个较低。支持naïve／早期记忆偏向。B6不是纯naïve金标准；不以未经校准的蛋白0/非0门硬拆状态。</p>
<img src="../../results/figures/LUO_B5_ADJUDICATION_v1/02_naive_boundary_paired_protein.png">
<p><a href="审定结论与命名范围.md">完整审定、文献与命名范围</a> · <a href="../../results/tables/LUO_B5_ADJUDICATION_v1/B5_independent_annotation_829.csv">829逐细胞注释</a> · <a href="../../results/tables/LUO_B5_ADJUDICATION_v1/named_TCF7hi_CD8_807.csv">807工作名单</a> · <a href="../../results/tables/LUO_B5_ADJUDICATION_v1/held_identity_or_QC_22.csv">22待定名单</a> · <a href="../../results/tables/LUO_B5_ADJUDICATION_v1/sample_paired_summary.csv">样本证据</a></p>
<p>修复记录：原始Scrublet分数829个逐键恢复，已有高分标记不变；没有重跑算法或重做UMAP。</p></html>'''
(P/'00_审定结果与独立注释.html').write_text(body,encoding='utf-8')
manifest=json.loads((R/'input_manifest.json').read_text())
assert all(sha(ROOT/v['path'])==v['sha256'] for v in manifest.values())
for target in re.findall(r'(?:src|href)="([^"]+)"',body):assert (P/target).exists(),target
for target in re.findall(r'\]\(([^)]+)\)',txt):
 if not target.startswith('http'):assert (P/target).exists(),target
print(json.dumps({'stage':'DELIVERY_RENDERED','counts':counts,'report':str(P/'00_审定结果与独立注释.html'),'inputs_unchanged':True},ensure_ascii=False))
