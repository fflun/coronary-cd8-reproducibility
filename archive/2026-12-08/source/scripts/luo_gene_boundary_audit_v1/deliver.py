"""Render the completed, read-only audit; no matrices or cell decisions are changed."""
from pathlib import Path
import sys, json, hashlib, html, re, os
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
R=ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01'
T=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1'
P=ROOT/'reports/基因ID与父TNK_CD4CD8边界核查_20261114_v1'
F=ROOT/'results/figures/LUO_GENE_BOUNDARY_AUDIT_v1'
F.mkdir(parents=True,exist_ok=True)
font_manager.fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'svg.fonttype':'none','savefig.facecolor':'white'})
def read(name):return pd.read_csv(T/name,low_memory=False)
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
g=load(R/'gene_summary.json');b=load(R/'boundary_summary.json');s=load(R/'supplement_summary.json')
x=read('all_source_gene_ID_audit.csv.gz').fillna('')
c=read('gene_ID_conflicts.csv').fillna('')
cells=read('all55719_RNA_ADT_boundary_evidence.csv.gz')
paired=read('C7_C9_protein_paired_samples.csv')
support=read('C7_C9_protein_sample_support.csv')
recovered=read('potential_recovered_main_source_rows_NOT_APPLIED.csv')
coverage=read('paper_marker_gene_ID_coverage.csv')

# Review-friendly export. These are audit dispositions, never cell/gene mutations.
status_labels={'original_ID_supported':'原始ID支持','unique_symbol_candidate_only':'仅名称唯一候选','ambiguous_symbol':'名称多义','ID_symbol_conflict':'原始ID与名称不一致','original_ID_collision':'原始ID冲突','unresolved':'尚未解析'}
cn=c.copy()
cn['审阅处理']=np.select([cn.one_to_one_candidate,cn.status.eq('ID_symbol_conflict'),cn.within_source_same_ID_rows.gt(1)],['原始ID已消歧，可保留为候选；尚未应用','待核原始注释版本；暂不改名','同源多行对应同一ID；暂不合并'],default='冲突待核；暂不改名')
cn['status']=cn.status.map(status_labels)
cn=cn.rename(columns={'dataset':'来源','source_symbol':'原矩阵行名','original_ids':'原始ID','original_id_file':'原始ID证据文件','original_id_available':'有原始ID','candidate_HGNC_IDs':'候选HGNC_ID','candidate_count':'候选数量','status':'映射状态','chosen_HGNC_ID':'选定候选HGNC_ID','approved_symbol':'HGNC标准名候选','HGNC_Ensembl_ID':'HGNC_Ensembl_ID','match_type':'名称依据','issues':'冲突类型','in_exact_common':'在原共有基因中','within_source_same_ID_rows':'同来源指向该ID的行数','one_to_one_candidate':'可作一对一候选'})
cn.to_csv(T/'基因ID与同义名冲突清单_中文.csv',index=False,encoding='utf-8-sig')
qc=[]
for group,mask in [('旧KEEP中642候选',cells.previous_642),('旧KEEP其余细胞',cells.old_entry.eq('KEEP')&~cells.previous_642)]:
 z=cells[mask]
 qc.append({'group':group,'cells':len(z),'ADT_cells':int(z.has_ADT.sum()),'shared_UMI_median':z.total_counts_shared.median(),'shared_detected_genes_median':z.genes_detected_shared.median(),'existing_mt_available':int(z['QC_percent.mt'].notna().sum()),'existing_mt_median':z['QC_percent.mt'].median(),'existing_scrublet_available':int(z.QC_scrublet_score.notna().sum()),'existing_scrublet_median':z.QC_scrublet_score.median()})
pd.DataFrame(qc).to_csv(T/'existing_QC_descriptive_context.csv',index=False)
rna_pairs=[];rna_profiles=[]
paper_genes=['TCF7','CCR7','SELL','CD44','NKG7','GZMK','GZMB','CCL5','IL7R','LEF1','LTB','MAL']
for k in [7,9]:
 z=cells[cells.old_entry.eq('KEEP')&cells.H30.eq(k)]
 for gene in paper_genes:
  rna_profiles.append({'H30':f'C{k}','gene':gene,'cells':len(z),'detected_cells':int(z['RNAcounts_'+gene].gt(0).sum()),'detected_pct':float(z['RNAcounts_'+gene].gt(0).mean()*100)})
for sample,z in cells[cells.old_entry.eq('KEEP')&cells.H30.isin([7,9])].groupby('sample_batch'):
 u=z[z.H30.eq(7)];v=z[z.H30.eq(9)]
 if min(len(u),len(v))<10:continue
 for gene in paper_genes:
  up=u['RNAcounts_'+gene].gt(0).mean()*100;vp=v['RNAcounts_'+gene].gt(0).mean()*100
  rna_pairs.append({'sample_batch':sample,'dataset':z.dataset.iloc[0],'gene':gene,'n_C7':len(u),'n_C9':len(v),'detected_pct_C7':float(up),'detected_pct_C9':float(vp),'delta_pct_points':float(up-vp)})
rp=pd.DataFrame(rna_profiles);rs=pd.DataFrame(rna_pairs)
rp.to_csv(T/'C7_C9_RNA_marker_detection.csv',index=False)
rs.to_csv(T/'C7_C9_RNA_marker_by_sample.csv',index=False)
rd=rp.pivot(index='gene',columns='H30',values='detected_pct').reindex(paper_genes)
rna_directions=rs.groupby('gene').agg(
 samples=('sample_batch','size'),
 C7_higher=('delta_pct_points',lambda v:int((v>0).sum())),
 C9_higher=('delta_pct_points',lambda v:int((v<0).sum())),
 ties=('delta_pct_points',lambda v:int((v==0).sum()))
)
rd=rd.join(rna_directions).reset_index()
rd.to_csv(T/'C7_C9_RNA_marker_sample_support.csv',index=False)

def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight')
 fig.savefig(F/(name+'.svg'),bbox_inches='tight')
 plt.close(fig)

order=['GSE314596','GSE131778','GSE198750','GSE317680','GSE184073']
cats=['原始ID支持','仅名称候选','冲突/尚未解析']
values=[]
for ds in order:
 q=x[x.dataset.eq(ds)]
 values.append([int((q.one_to_one_candidate&q.status.eq('original_ID_supported')).sum()),int((q.one_to_one_candidate&q.status.ne('original_ID_supported')).sum()),int((~q.one_to_one_candidate).sum())])
fig,ax=plt.subplots(figsize=(11,4.8));left=np.zeros(len(order))
for k,col in enumerate(['#167d9a','#8dc7c7','#d9dee5']):
 v=np.array(values)[:,k];ax.barh(np.arange(5),v,left=left,label=cats[k],color=col,height=.65)
 for j in range(5):
  if v[j]>2600:ax.text(left[j]+v[j]/2,j,f'{v[j]:,}',ha='center',va='center',fontsize=10,color='white' if k==0 else '#243444')
 left+=v
for j,ds in enumerate(order):ax.text(left[j]+300,j,f'原始ID可追溯 {g["source_original_ID_coverage"][ds]:,} 行',va='center',fontsize=9)
ax.set_yticks(range(5),order);ax.invert_yaxis();ax.set_xlim(0,44000);ax.set_xlabel('源矩阵 feature 行数（跨来源重复计数，不是独立基因总数）')
ax.set_title('基因名称相同，不代表原始ID已经核实',loc='left',fontsize=15,pad=19)
ax.legend(ncol=3,frameon=False,loc='lower center',bbox_to_anchor=(.48,-.37))
fig.text(.13,-.02,'来源：五个既有父对象及原始 features；HGNC 2026-09-09快照。未改名、合并或删除。v1/run01',fontsize=9,color='#526477')
save(fig,'01_gene_ID_evidence')

a=cells[cells.has_ADT];h=a[a.human_cluster.eq(3)]
fig,axs=plt.subplots(1,2,figsize=(11,5.5),sharex=True,sharey=True)
panels=[(a,a[a.previous_642],f'父T/NK：{len(a):,} 个有蛋白细胞','旧入口内642个复核候选','#db7a32'),(h,h[h.old_entry.eq('KEEP')],f'父层 H3：{len(h):,} 个有蛋白细胞','其中旧KEEP成员','#277caa')]
for ax,(base,fg,title,label,col) in zip(axs,panels):
 ax.scatter(base['CLR_CD8A.1'],base['CLR_CD4.1'],s=3,color='#a6b2bc',alpha=.18,rasterized=True)
 ax.scatter(fg['CLR_CD8A.1'],fg['CLR_CD4.1'],s=6,color=col,alpha=.55,label=f'{label}（{len(fg):,}）',rasterized=True)
 ax.set_title(title,fontsize=12);ax.set_xlabel('CD8A 蛋白 CLR');ax.set_xlim(-.15,7.5);ax.set_ylim(-.15,6.5);ax.legend(loc='upper right',frameon=False,fontsize=8)
axs[0].set_ylabel('CD4 蛋白 CLR')
fig.suptitle('父层同时查看CD4与CD8A，不能按记忆程序整簇收进CD8',fontsize=15,y=1.03)
fig.text(.12,-.04,'每点一个细胞；GSE314596、26个 sample_batch；复用原CLR与既有642标签，无新增阳性阈值。\n灰点为对应父层背景；旧KEEP是历史入口，并非本图确认的最终身份。其他来源缺ADT。v1/run01',fontsize=9,color='#526477')
fig.tight_layout();save(fig,'02_parent_CD4_CD8_protein')

fig,axs=plt.subplots(2,3,figsize=(11,8.4))
for ax,prot in zip(axs.flat,['CD45RA','CD45RO','CD44.1','CCR7.1','SELL.1','CD8A.1']):
 z=paired[paired.protein.eq(prot)];u=support[support.protein.eq(prot)].iloc[0]
 top=max(z.median_C7.max(),z.median_C9.max(),.4)*1.12
 ax.plot([0,top],[0,top],ls='--',lw=1,color='#99a5b1')
 colors=np.where(z.delta>0,'#167d9a',np.where(z.delta<0,'#b06d3b','#929ca8'))
 ax.scatter(z.median_C9,z.median_C7,s=45,c=colors,edgecolor='white',linewidth=.6,alpha=.85)
 ax.set_xlim(-top*.035,top);ax.set_ylim(-top*.035,top);ax.set_aspect('equal')
 ax.set_title(prot.replace('.1',''),fontweight='bold');ax.set_xlabel('C9：样本内中位CLR');ax.set_ylabel('C7：样本内中位CLR')
 if prot in ['CCR7.1','SELL.1']:
  ax.text(.97,.04,f'C7较高 {int(u.C7_higher)} / C9较高 {int(u.C9_higher)}\n相同 {int(u.ties)}；共15个样本',transform=ax.transAxes,va='bottom',ha='right',fontsize=8.5)
 else:
  ax.text(.03,.96,f'C7较高 {int(u.C7_higher)} / C9较高 {int(u.C9_higher)}\n相同 {int(u.ties)}；共15个样本',transform=ax.transAxes,va='top',fontsize=8.5)
fig.suptitle('C7 / C9：按同一样本、同一抗体比较',fontsize=16,y=1.02)
fig.tight_layout(pad=1.8)
fig.text(.08,-.025,'旧H30簇号；GSE314596。每点为一个 sample_batch，每侧至少10个细胞；相同数值可能重叠。\n虚线表示相等；各面板尺度独立，不能跨抗体比较CLR绝对值。本图是描述性证据，无新增状态阈值。v1/run01',fontsize=9,color='#526477')
save(fig,'03_C7_C9_sample_protein')

def table(df):return df.to_html(index=False,escape=True,border=0,classes='data',float_format=lambda v:f'{v:.3f}')
def link(path,label):return f'<a href="{html.escape(os.path.relpath(path,P).replace(os.sep,"/"))}">{html.escape(label)}</a>'
def img(name):return f'<img src="../../results/figures/LUO_GENE_BOUNDARY_AUDIT_v1/{name}.png" alt="{name}">'
source_rows=x.groupby('dataset').agg(源矩阵行数=('source_symbol','size'),原始ID可追溯行=('original_id_available','sum'),可作一对一候选行=('one_to_one_candidate','sum')).reindex(order).reset_index().rename(columns={'dataset':'来源'})
support_cn=support[support.protein.isin(['CD45RA','CD45RO','CD44.1','CCR7.1','SELL.1','CD8A.1'])].rename(columns={'protein':'抗体','samples':'配对样本数','median_delta':'中位差_C7减C9','C7_higher':'C7较高样本','C9_higher':'C9较高样本','ties':'相同样本'})
example=recovered.sort_values('total_UMI',ascending=False).head(8)[['source_symbol','approved_symbol','GSE131778_observed_symbol','GSE198750_observed_symbol','total_UMI']].rename(columns={'source_symbol':'主来源原名','approved_symbol':'HGNC候选名','GSE131778_observed_symbol':'GSE131778名称','GSE198750_observed_symbol':'GSE198750名称','total_UMI':'主来源固定CD8中UMI'})
out_n=int(sum(b['outside_KEEP_hits_by_old_status'].values()))
resolved=int(c.one_to_one_candidate.sum())
gene_pct=g['potential_recovered_UMI']/g['lost_main_UMI']*100
input_pct=g['potential_recovered_UMI']/g['all_main_UMI']*100
paper=(P/'论文定义与裁决边界.md').read_text(encoding='utf-8')
# Keep the exact paper/code comparison readable without requiring a Markdown viewer.
paper_rows=[]
for line in paper.splitlines():
 if line.startswith('|') and not line.startswith('|---'):paper_rows.append([z.strip() for z in line.strip('|').split('|')])
paper_df=pd.DataFrame(paper_rows[1:],columns=paper_rows[0])
document=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>基因ID与父T/NK的CD4/CD8边界核查</title>
<style>body{{font:16px/1.75 "Microsoft YaHei",sans-serif;margin:0;background:#f0f4f7;color:#203346}}main{{max-width:1170px;margin:auto;padding:38px 30px 70px;background:white}}h1{{font-size:29px;line-height:1.4}}h2{{font-size:23px;margin-top:42px;border-left:5px solid #167d9a;padding-left:13px}}h3{{font-size:18px}}p{{margin:15px 0}}a{{color:#086e92;text-decoration:none}}a:hover{{text-decoration:underline}}.meta,.note{{color:#596d80;font-size:14px}}.lead{{background:#eaf5f7;padding:20px 25px;border-radius:10px}}.caution{{background:#fff4e9;padding:15px 22px;border-left:4px solid #db7a32}}.grid{{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:25px 0}}.card{{background:#f3f7fa;padding:18px;border-radius:8px}}.card b{{display:block;font-size:29px;color:#167d9a}}img{{width:100%;height:auto;margin:20px 0}}table{{border-collapse:collapse;width:100%;font-size:13px;line-height:1.65;margin:20px 0}}th,td{{text-align:left;border-bottom:1px solid #dbe4eb;padding:10px 11px;vertical-align:top}}th{{background:#eaf1f6}}.scroll{{overflow-x:auto}}li{{margin:6px 0}}details{{border:1px solid #dbe4eb;padding:16px;margin:20px 0}}summary{{cursor:pointer;font-weight:bold}}code{{font-size:13px}}@media(max-width:760px){{main{{padding:25px 16px}}.grid{{grid-template-columns:repeat(2,1fr)}}}}@media print{{body{{background:white}}main{{max-width:none;padding:0}}details{{display:block}}a{{color:#203346}}}}</style>
<main><div class="meta">2026-11-14 · LUO_GENE_BOUNDARY_AUDIT_v1/run01 · 只读审计已完成</div>
<h1>先查清基因身份与细胞入口，再解释UMAP紧密</h1>
<div class="lead"><strong>已验证：</strong>基因命名不一致确实造成部分共有基因损失；父T/NK中也存在需要逐细胞复核的CD4/CD8边界。<br><strong>尚不能确定：</strong>这两项各自对原UMAP紧密程度的贡献。此次没有改名、合并基因、重新筛细胞或调整UMAP。<br><strong>复现声明：</strong>本次是“按罗论文分部分核查＋既有数据补充证据审计”，不是作者完整人源流程复刻。</div>
<div class="grid"><div class="card"><b>121,925</b>五来源feature行审查</div><div class="card"><b>2,938</b>冲突/需说明行，含已消歧</div><div class="card"><b>55,719</b>父T/NK逐细胞复核</div><div class="card"><b>45,820</b>有匹配蛋白证据的细胞</div></div>
<p>{link(T/'基因ID与同义名冲突清单_中文.csv','下载：完整冲突清单（中文列名）')}　·　{link(T/'potential_recovered_main_source_rows_NOT_APPLIED.csv','下载：498行恢复候选（未应用）')}　·　{link(P/'论文定义与裁决边界.md','论文与代码逐项对照说明')}</p>
<h2>1. 基因ID与同义名冲突清单</h2>
<p>五个源Seurat对象均未保留可用的原始Ensembl列。已从项目现存features文件，为GSE198750和GSE184073的<strong>41,616行</strong>恢复原始ID证据；另外三个来源仍主要依赖名称，不能冒充原始ID已核实。仅对指定源目录作有边界检索；GSE317680的作者genes文件只有名称，也不能补齐ID。</p>
{img('01_gene_ID_evidence')}{table(source_rows)}
<p>清单中<strong>{len(c):,}行</strong>有名称多义、原始ID/名称不一致或源内多行对应同一ID等问题。其中<strong>{resolved:,}行</strong>已有原始ID消歧、可列为一对一候选，<strong>{len(c)-resolved:,}行</strong>仍不满足自动一对一映射条件。分类有交叉：源内同一ID对应多行涉及<strong>474行</strong>；原始ID与名称指向不一致有<strong>18行</strong>。后者也可能反映注释版本变化，不能直接定性为计数错误。</p>
<p>另有<strong>26,687行</strong>尚未唯一指向HGNC记录，其中包括未收录转录本、名称多义等；“尚未解析”不等于无效基因，更不是删除名单。当前使用项目已冻结的HGNC快照（文件日期2026-09-09，获取日期2026-09-11），不是罗论文的历史比对参考。字段含义见<a href="https://www.genenames.org/help/statistics-and-downloads/">HGNC官方说明</a>。</p>
<h3>名称问题确实损失了什么</h3>
<p>主来源GSE314596有<strong>498行</strong>未进入原按名称求交集的基因空间，但目前可列为五来源一对一名称/ID候选；其中494行在固定13,330个主来源CD8细胞中有表达。它们合计<strong>1,162,172 UMI</strong>，占此前丢失1,615,628 UMI的<strong>{gene_pct:.1f}%</strong>，占原56,026,100 UMI的<strong>{input_pct:.2f}%</strong>。这是聚合计数比例，不是每细胞中位比例，也不能换算成“恢复71.9%的细胞区分能力”。</p>
{table(example)}
<div class="caution">以上498行是恢复候选，尚未改动矩阵。投影得到的13,766个共有HGNC ID也不是可直接替换的最终基因集：原13,777个共有名称中有509行在本轮保守条件下需暂缓核实，不能为了这个投影数字将它们删掉。</div>
<p><strong>没有发现核心入口marker整体丢失：</strong>CD3D、CD3E、TRAC、CD8A、CD8B、CD4、TCF7、LEF1、CCR7、SELL、IL7R、CD44在五源和原共有空间中均存在，且在本次快照中有唯一名称候选。它们在两个来源还有原始ID支持，另外三个来源仍是名称证据。补充MAIT排查基因TRAV1-2在GSE131778、GSE317680源对象本身就没有，不能靠同义名转换找回。</p>
<p>{link(T/'all_source_gene_ID_audit.csv.gz','全部121,925行证据')} · {link(T/'unresolved_genes.csv.gz','尚未唯一解析的行')} · {link(T/'paper_marker_gene_ID_coverage.csv','论文核心/naïve/补充marker逐来源覆盖')} · {link(T/'original_feature_ID_files.csv','原始features证据和哈希')}</p>
<h2>2. 从父T/NK重新检查CD4/CD8边界</h2>
<p>逐条码连回55,719个父T/NK细胞、既有两个人源/小鼠迁移分支的新簇、49,783个原T细胞入口记录及RNA面板。旧RNA规则的4类marker命中数全部重现。45,820个细胞有可用ADT，全部来自GSE314596；其余9,899个保留为蛋白未知。CD8B蛋白通道不存在，不能把不存在当阴性。</p>
{img('02_parent_CD4_CD8_protein')}
<div class="scroll"><table><tr><th>复核对象</th><th>直接证据</th><th>本轮可作出的判断</th></tr>
<tr><td>旧16,323个KEEP内的642候选</td><td>同一既有条件和名单完全重现，26个样本；其中611个CD8A/B RNA均未检出，CD4蛋白中位CLR 2.51、CD8A中位0。</td><td>CD4偏向混入值得重点审阅；642是已存在的敏感性名单，不是本轮新排除，也不能称642个全部功能确证CD4。</td></tr>
<tr><td>旧KEEP中1,711个CD8A/B RNA双未检出者</td><td>1,301个有ADT，410个无ADT；其中611属既有642，55个命中此前严格CD8蛋白复核条件，另635个有ADT但未命中该条件。</td><td>RNA未检出不能整批删除；未过严格蛋白参照也不等于CD8阴性。不同证据分开审阅。</td></tr>
<tr><td>旧KEEP之外的{out_n:,}个蛋白复核信号</td><td>HOLD 813、DROP 272、HOLD_MAIT 94、旧NK上下文59。59个旧NK信号中17个同时有既有γδ RNA组合。</td><td>只提示可复核漏选/边界，不是{out_n:,}个新增CD8；必须看T标志、γδ/MAIT/NK及父簇。6个已批准的独立新增候选已重现，授权不变。</td></tr>
<tr><td>父层H3 / M5</td><td>H3全簇5,603、M5全簇4,110；都包含CD4与CD8证据，整个有ADT部分的CD4中位CLR分别2.10/1.93，CD8A中位均0。</td><td>记忆程序群不等于CD8群，不可整簇选入。H与M是不同分支簇号，通过条码对应，不按同编号认同群。</td></tr>
<tr><td>CD4与CD8 RNA共检出</td><td>父层523个：DROP 251、HOLD 228、HOLD_MAIT 34、旧NK上下文10；旧KEEP为0受既有入口规则影响。</td><td>检测到两者不等于真双阳性，也不等于doublet。罗的小鼠图有DP/Mix T，不能把我们的CD4 RNA排除规则说成作者统一门。</td></tr></table></div>
<p class="note">“严格CD8蛋白复核条件”复用此前同样本RNA参照分布：CD8A≥参照中位、CD4≤参照Q75、CD3D≥参照Q25，并要求参考数和方向有效。它在旧KEEP的13,330个有ADT细胞中仅命中3,975个（29.8%），是审阅信号，不是有足够召回率的排除规则；参考来自RNA标签，亦非独立金标准。</p>
<p>旧642与旧KEEP其余细胞的共享空间UMI中位为3,554与3,605，检出基因中位1,298.5与1,300；这些聚合描述没有显示642只是统一的低深度尾部，但不能替代样本内验证。原Scrublet分数仅覆盖45,820个细胞；导出doublet_call仅1,323个有值、其余缺失，<strong>不能把缺列或缺值解释为已全部通过双细胞检测</strong>。本轮保留可用分数，不重跑检测、不新设阈值。</p>
<p>{link(T/'all55719_RNA_ADT_boundary_evidence.csv.gz','55,719个细胞RNA/蛋白/原QC与边界证据')} · {link(T/'sample_boundary_flow.csv','逐样本边界数量')} · {link(T/'TNK_cluster_RNA_protein_evidence.csv','每个父簇多marker证据')} · {link(T/'TNK_cluster_sample_protein_evidence.csv','父簇×样本蛋白证据')} · {link(T/'RNA_CD4_CD8_codetection_by_sample.csv','RNA双检出逐样本分布')}</p>
<h2>3. C7与C9：先确认CD8，再讨论TCF7高状态</h2>
<p>这里的C7/C9固定指<strong>旧H30</strong>，不会把它们直接等同于新分支同编号簇。C7有1,108个细胞、5来源/38个sample_batch，C9有377个、3来源/29个sample_batch；蛋白可比较细胞分别1,060和372，均来自GSE314596。在每侧至少10个细胞的15个共同样本中：</p>
{img('03_C7_C9_sample_protein')}{table(support_cn)}
<p><strong>稳定的状态差异存在：</strong>C7的CD45RA在15/15个样本高于C9，CD45RO在15/15个样本低于C9；CCR7、SELL也较偏向C7。但CD44没有稳定的C7升高方向：1个样本C7较高、4个C9较高、10个中位相同。零中位数不等于所有细胞阴性；C7仍有CD45RO检测信号，不能把它直接写成“CD45RO阴性群”。</p>
<p><strong>RNA支持不能遗漏：</strong>C7的TCF7/CCR7/SELL/CD44检出率分别为64.4%/70.4%/68.9%/67.7%，具有人颈动脉TCF7高群的一部分记忆转录特征；C9的GZMK/NKG7/CCL5检出率为96.3%/82.8%/99.5%，更偏效应程序。CCR7/SELL在15/15个可比较样本偏C7，NKG7/GZMK在15/15个偏C9。<strong>这支持两群有可重复的状态差异，不等于已证实干细胞功能。</strong>作者没有规定CD44必须高于C9；因此本次蛋白比较不能单独否定C7符合部分人源TCF7高群特征。</p>
<p><strong>按论文应保留naïve/早期记忆的替代解释：</strong>罗的小鼠naïve和Tcf7hi都可以有Tcf7/Ccr7/Sell；作者还用Cd44及效应特征区分。人颈动脉和PVAT的TCF7高群也有CD44/SELL等组合支持。CD45RA/RO是本项目补充证据，不是罗人源门。当前不能仅凭TCF7/LEF1/CCR7给C7认证stem-like或Tpex，也不能仅凭C9的CD45RO较高认定它就是作者的stem-like。</p>
<details open><summary>同时核查RNA：论文marker与补充排查分开解释</summary><p>下表C7/C9列为全群RNA检出比例（%）；方向统计用同样本每侧至少10个细胞。TCF7/CCR7/SELL/CD44及效应基因对应人源段落，IL7R用于小鼠naïve/记忆对照，LEF1对应PVAT补充，LTB/MAL为本项目补充排查。检出率不是独立表达量检验，也不作新的选入门。</p>{table(rd.rename(columns={'gene':'基因','C7':'C7检出率%','C9':'C9检出率%','samples':'可比较样本','C7_higher':'C7检出率较高','C9_higher':'C9检出率较高','ties':'相同'}))}<p>{link(T/'C7_C9_RNA_marker_by_sample.csv','下载逐样本RNA检出率')}；不能把跨组织marker拼成作者原始入口。</p></details>
<p>身份与状态是两次判断：C7内18个、C9内17个命中原642候选，仍须保留身份审阅标签。TCR蛋白已补出，但未用counts&gt;0作γδ或αβ阳性门；有背景信号且没有本轮批准的分型阈值。</p>
<p>{link(T/'C7_C9_protein_paired_samples.csv','15个样本的逐抗体原始配对摘要')} · {link(T/'additional_protein_key_group_profiles.csv','CD44/CD45RO/TCR补充概况')} · {link(T/'additional_TCR_memory_protein_cell_evidence.csv.gz','补充逐细胞蛋白证据')} · {link(T/'key_group_boundary_evidence.csv','重点群边界摘要')}</p>
<h2>4. 逐项回到罗原论文和作者代码</h2>
<p>组织上主要参照人冠脉图3.12；人颈动脉图3.11、PVAT图3.18和小鼠主实验各自保留来源。原PDF页码与印刷页码分别注明。下表属于此次基因与边界核查范围，不把不同部分拼成完整原流程。</p>
<div class="scroll">{table(paper_df)}</div>
<p class="caution">原表确有需要作者澄清的不一致：PDF31表2.9的Cd8T行写“Cd8d”，同表其他行写“Cd8b”，小鼠代码写“Cd8b1”。已核原图，不能默默改成一个人源marker并声称严格照抄。{link(R/'paper_PDF31.png','查看原PDF31页影像')}</p>
<h2>5. 什么已完成，什么仍不能确定</h2>
<ul><li><strong>已验证：</strong>五来源基因行、两来源原始ID、冲突分类、论文核心marker覆盖、父T/NK逐细胞连接、旧入口RNA规则重现、642与6个既有候选复核、补充CD44/CD45RO/TCR、C7/C9按样本比较。</li>
<li><strong>待验证：</strong>三个来源的原始基因ID及比对版本；论文各个人源图最终父/CD8对象、条码和完整选择映射；CD4偏向细胞与共检出细胞的最终身份；基因名称损失和入口差异各自造成多少高维边界改变。</li>
<li><strong>尚未实施：</strong>498行候选应用、任何多对一合并、细胞名单更改、正式注释更改、下一轮上游或UMAP。此前已授权15,687独立对照的状态不受本轮影响。</li></ul>
<p><strong>明确回答：</strong>此次证据支持“共有基因命名损失和CD4/CD8入口差异确实存在”；但尚不能确定它们是否是紧密结构的主要原因，不能据此预设Harmony错误、数据无用或状态天然不可分。</p>
<p><strong>建议下一步进行什么：</strong>先审定一对一基因映射候选与需暂缓冲突，随后在同一批细胞上对照修正前后基因空间，并同步完成父T/NK中CD4/CD8待定细胞的多证据裁决；验收仍以样本内marker、高维边界和样本重复支持为准。</p>
<h2>6. 环境、完整性与交付文件</h2>
<p>真实服务器已通过合成数据预检，再读取既有对象；R 4.5.3、Seurat 5.6.0、Matrix 1.7.4。五个源对象顺序读取、前后SHA一致；基因元数据阶段预算4 CPU/96 GiB。补充ADT为2 CPU/12 GiB，复用原279通道缓存及原270通道CLR分母；匹配45,820个条码，旧通道最大数值差5.33×10⁻¹⁵。没有升级共享环境，没有启动新队列。</p>
<p>补充蛋白导出首次因压缩读取接口缺R.utils失败；保留失败日志后改为原生gzfile，并先通过合成gzip/CLR回环检查，再成功导出。没有改变算法或科学阈值。下载回执逐文件SHA复核；本地审计前后输入清单复核。普通表格修复仅补齐marker×来源完整网格，保留初稿。项目状态文件未由本只读审计改写。</p>
<p>{link(R/'delivery_QA.json','本轮交付核验回执')} · {link(R/'delivery_manifest.json','交付文件SHA清单')} · {link(R/'gene_input_manifest.json','基因审计输入锁')} · {link(R/'boundary_input_manifest.json','边界审计输入锁')} · {link(R/'remote_manifest.json','远端下载SHA清单')} · {link(R/'local_preflight.json','本地合成预检')} · {link(R/'remote/preflight.json','远端合成预检')} · {link(R/'remote/extra_ADT_preflight.json','补充蛋白合成预检')}</p>
<p class="note">本报告用到的论文原文、作者代码、原入口方法和HGNC链接均汇总在{link(P/'论文定义与裁决边界.md','逐项定义说明')}。原论文及代码未修改。三张图均为本次审计数据图，不是重新生成的UMAP。</p>
</main></html>'''
(P/'00_基因与CD4CD8边界核查.html').write_text(document,encoding='utf-8')

# Small independent verification over already-produced evidence, not a new analysis.
checks={}
for name in ['gene','boundary']:
 rows=load(R/(name+'_input_manifest.json'))
 checks[name+'_input_files_unchanged']=all(sha(ROOT/v['path'])==v['sha256'] for v in rows)
remote=load(R/'remote_manifest.json')['manifest']
checks['remote_files_verified']=all((R/'remote'/v['name']).stat().st_size==v['bytes'] and sha(R/'remote'/v['name'])==v['sha256'] for v in remote)
checks['remote_file_count']=len(remote)
checks['local_preflight_code_binding']=load(R/'local_preflight.json')['code_sha']==sha(ROOT/'scripts/luo_gene_boundary_audit_v1/audit.py')
checks['feature_preflight_code_binding']=load(R/'remote/preflight.json')['code_sha']==sha(ROOT/'scripts/luo_gene_boundary_audit_v1/features.R')
checks['protein_preflight_code_binding']=load(R/'remote/extra_ADT_preflight.json')['code_sha']==sha(ROOT/'scripts/luo_gene_boundary_audit_v1/extra_ADT.R')
checks['all_source_rows']=len(x)==121925 and int(x.original_id_available.sum())==41616
checks['conflicts_partition']=len(c)==2938 and resolved==866 and int((~c.one_to_one_candidate).sum())==2072
checks['recovery_counts']=len(recovered)==498 and int(recovered.total_UMI.sum())==1162172 and int(recovered.detected_cells.gt(0).sum())==494
contract=pd.read_csv(ROOT/'results/tables/LUO_SINGLE_COHORT_v1/marker_contract.csv')
checks['marker_full_grid']=len(coverage)==len(contract)*5
core=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','SELL','IL7R','CD44']
checks['core_markers_5sources_common_unique']=all(len(q:=x[x.source_symbol.eq(k)])==5 and q.one_to_one_candidate.all() and q.in_exact_common.all() for k in core)
checks['cell_identity']=len(cells)==55719 and cells.barcode.is_unique and int(cells.has_ADT.sum())==45820
checks['642_6_replay']=int(cells.previous_642.sum())==642 and int(cells.proposed_add_priority.sum())==6
checks['protein_missing_not_negative']=cells.loc[~cells.has_ADT,['CLR_CD4.1','CLR_CD8A.1']].isna().all().all().item()
checks['paired_sample_counts']=paired.groupby('protein').sample_batch.nunique().eq(15).all().item() and (paired[['n_C7','n_C9']]>=10).all().all().item()
checks['paired_deltas']=np.allclose(paired.delta,paired.median_C7-paired.median_C9)
checks['RNA_pair_counts']=rs.groupby('gene').sample_batch.nunique().eq(15).all().item() and rs.dataset.eq('GSE314596').all().item()
checks['RNA_detection_denominators']=bool(rp.cells.eq(rp.H30.map({'C7':1108,'C9':377})).all() and np.allclose(rp.detected_pct,rp.detected_cells/rp.cells*100))
checks['RA_RO_direction']=bool((paired.loc[paired.protein.eq('CD45RA'),'delta']>0).all() and (paired.loc[paired.protein.eq('CD45RO'),'delta']<0).all())
checks['codetected_RNA']=int((cells.RNA_CD4_hits.gt(0)&cells.RNA_CD8_hits.gt(0)).sum())==523
checks['figures_nonempty']=all((F/(n+e)).stat().st_size>10000 for n in ['01_gene_ID_evidence','02_parent_CD4_CD8_protein','03_C7_C9_sample_protein'] for e in ['.png','.svg'])
dump(R/'delivery_QA.json',{'status':'CHECKING','checks':checks})
dump(R/'delivery_manifest.json',{})
refs=re.findall(r'(?:href|src)="([^"]+)"',document)
missing=[r for r in refs if not re.match(r'^https?://|^#',r) and not (P/r).resolve().exists()]
checks['HTML_local_links_exist']=not missing
assert not missing,missing
assert all(v is True for k,v in checks.items() if k!='remote_file_count'),checks
dump(R/'delivery_QA.json',{'status':'PASS','checks':checks,'missing_links':missing,'scientific_mutations':0,'new_UMAP':False,'new_cell_gates':False,'evidence_only':True,'known_limits':['Original IDs absent in three sources','ADT confined to GSE314596','Paper human per-cell gates incomplete','Same-sample protein references use prior RNA labels','No causal test of UMAP compactness in this audit'],'visual_review':'pending'})
paths=list(T.glob('*'))+list(F.glob('*'))+list(P.glob('*'))+list((ROOT/'scripts/luo_gene_boundary_audit_v1').glob('*'))
dump(R/'delivery_manifest.json',[{'path':str(p.relative_to(ROOT)).replace(os.sep,'/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in paths if p.is_file()])
print(json.dumps({'status':'DELIVERED_QA_PASS','report':str(P/'00_基因与CD4CD8边界核查.html'),'checks':checks},ensure_ascii=False,indent=2))
