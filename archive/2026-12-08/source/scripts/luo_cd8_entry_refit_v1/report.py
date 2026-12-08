from pathlib import Path
import pandas as pd,numpy as np,json,html,os,hashlib,re,shutil
R=Path(__file__).resolve().parents[2];RUN=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01';E=RUN/'exports';T=R/'results/tables/LUO_CD8_ENTRY_REFIT_v1';F=R/'results/figures/LUO_CD8_ENTRY_REFIT_v1';D=R/'reports/CD8入口15687独立对照_20261107_v1';D.mkdir(exist_ok=True)
s=json.loads((T/'summary.json').read_text());trace=json.loads((RUN/'B_PCA_reuse_receipt.json').read_text())['result'];(T/'B_C_PCA_trace.json').write_text(json.dumps(trace,indent=2))
b=pd.read_csv(T/'common_cell_boundary.csv');mapping=pd.read_csv(T/'old_cluster_correspondence.csv');mk=pd.read_csv(T/'panel_markers_all_versions.csv');qc=pd.read_csv(T/'cluster_sample_QC_support.csv');six=pd.read_csv(T/'six_candidates_new_placement.csv');protein=pd.read_csv(T/'protein_support.csv')
globalb=b[(b.batch=='ALL')&(b.space=='Harmony30')].pivot(index='pair',columns='version',values='crossing')*100
globalb['C−B（百分点）']=globalb.C15687-globalb.B15681
globalb.columns=['A 16323','B 15681','C 15687','C−B（百分点）']
within=[]
for pair,z in b[b.batch!='ALL'].groupby('pair'):
 h=z[z.space=='Harmony30'].pivot(index='batch',columns='version',values='crossing')
 c=z[z.version=='C15687'].pivot(index='batch',columns='space',values='crossing')
 within.append({'原簇对':pair,'可评估批次':len(c),'C比B跨界降低的批次':int((h.C15687<h.B15681).sum()),'C−B中位变化/百分点':float((h.C15687-h.B15681).median()*100),'C版Harmony比PCA跨界降低的批次':int((c.Harmony30<c.PCA30).sum()),'Harmony−PCA中位变化/百分点':float((c.Harmony30-c.PCA30).median()*100)})
within=pd.DataFrame(within);within.to_csv(T/'within_sample_boundary_summary.csv',index=False)
ng=mk[(mk.version=='C15687')&(mk.cluster=='N7')].set_index('gene');memgenes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','PDCD1','TOX','HAVCR2']
mem=ng.loc[memgenes,['pct_detected','median_delta','positive_fraction','matched_batches','matched_sources']].copy();mem.pct_detected*=100;mem.positive_fraction*=100;mem.columns=['RNA检出率%','样本内中位log2差值','正向批次%','可评估批次','可评估来源']
comp=qc[qc.version=='C15687'].copy();comp=comp.sort_values('cluster',key=lambda x:x.str[1:].astype(int))
pp=protein[(protein.level=='cluster')&(protein.cluster=='N7')&protein.gene.isin(['CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','CLR_CCR7.1','CLR_CD45RA'])][['gene','n','nonzero_fraction','median_CLR']].copy();pp.nonzero_fraction*=100;pp.columns=['蛋白特征','匹配细胞','非零比例%（非阳性门）','中位CLR']
raw=pd.read_csv(R/'results/LUO_TNK_PARENT_v1/run01/collected_final/context_raw_panel.csv.gz');counts=pd.read_csv(E/'marker_counts.csv');entryfact=dict(parent_cells=len(raw),parent_CD4_RNA_nonzero=int((raw.CD4>0).sum()),selected_cells=len(counts),selected_CD4_RNA_nonzero=int((counts.CD4>0).sum()))
(T/'CD4_selection_conditioning.json').write_text(json.dumps(entryfact,indent=2))
def rel(p):return Path(os.path.relpath(p,D)).as_posix()
def link(p,label=None):return f'<a href="{html.escape(rel(p))}">{html.escape(label or p.name)}</a>'
def table(df,index=False):return df.to_html(index=index,border=0,float_format=lambda v:f'{v:.3f}',classes='data')
def figure(name,caption):return f'<figure><a href="{rel(F/(name+".png"))}"><img src="{rel(F/(name+".png"))}" alt="{caption}"></a><figcaption>{caption} · {link(F/(name+".pdf"),"PDF")}</figcaption></figure>'
blocks=[]
def add(title,body):blocks.append(f'<section><h2>{title}</h2>{body}</section>')
verdict='在已核实的父对象和本次获批入口范围内，紧密结构主要表现为CD8内部近缘程序相连、细分簇边界对重算敏感；补入这6个候选未解决整体紧密。深度/技术因素与真实生物连续性的相对贡献，以及其他待定细胞的入口影响，仍尚不能确定。'
add('结果先说清楚',f'<p class="lead">{verdict}</p><p>本轮已完成15,687细胞、13,777基因、49个sample_batch、5个既有来源的独立H30上游与UMAP，得到13个计算簇。正式名单、正式注释和旧结果均保留。图的方向和轮廓改变，主体仍连接；不能把这种形状认定为数据坏了，也不能把13个计算簇等同13种稳定细胞身份。</p><p>本报告的N0–N12专指新计算簇；原C0–C12、上一版B0–B12均用条码映射，禁止按同编号直接对应。</p>')
add('做了哪一层；哪些工作复用',f'''<div class="flow">既有全组织大类对象 262,773<br>↓ 既有reviewed T＋NK，补入已有分选T来源<br>已完成父层上下文 55,719：人源适配16簇 / 小鼠代码迁移23簇<br>↓ 已获批逐细胞名单；保留其他待定细胞的原状态<br>A：16,323旧H30 → B：15,681既有敏感性版 → C：15,687本轮独立版（B＋6）<br>↓ 从父对象counts重新建立对象<br>LogNormalize → 2,000 HVG → Scale → PCA30 → Harmony30 → NN/SNN → Louvain → UMAP</div>
<p>本轮没有重新跑全组织大类或已完成的两条TNK分支；从其真实父计数取出获批名单。共同15,681个细胞的计数与原CD8对象逐项相同，6个新增条码及样本归属全部核验。C保留B的细胞顺序后追加6个候选。A/B直接复用，不重复拟合。</p><p>这次是有限的入口敏感性比较，未证明已穷尽HOLD、DROP、MAIT或NK边界中的全部漏选。并未重新运行FASTQ/QC、污染清除或双细胞算法。既有疑似标记仍是证据，不能称15,687个细胞全部已获“干净CD8”认证。</p><p>{link(R/'reports/罗论文父对象TNK双分支_20261105_v1/00_TNK证据入口.html','父层T＋NK证据')} · {link(R/'reports/CD8入口逐细胞方案_20261107_v1/00_入口方案.html','已批准名单的逐细胞证据')} · {link(RUN/'authorization.json','本轮明确授权与名单哈希')}</p>''')
add('三版UMAP：比较同一批细胞',figure('01_相同细胞三版UMAP','三版都只显示共同15,681个细胞，颜色固定为原H30标签；各图未经人工拉开、挪岛或删除桥接细胞。')+'<p>图形旋转、岛的位置与整体尺度没有可直接比较的生物学意义。后面用高维邻域、同样本表达和条码对应判断差异。</p>')
add('高维边界：不是整体分不开，也没有普遍变好',table(globalb,index=True)+'''<p>数值为每对原簇内部的欧氏k=20跨界比例（%），两方向等权；仅用共同15,681个细胞。C相对B：C1/C3略增，C2/C5和C7/C9略降，幅度小，没有整体改善。低值只代表对这套固定标签的邻域一致性。</p><p><b>这些标签来自A版，所以A有自洽性优势，不能凭A的数值低就宣布A最可靠。</b>这不是功能身份、显著性检验或分群准确率。</p>'''+figure('03_高维边界对照','高维边界与C版Harmony前后比较。')+table(within)+'''<p>C版三对边界的总体跨界比例在Harmony后均降低；批次内结果见表。因此，本轮不支持“主要是Harmony把它们全部混成一团”。但Harmony是否影响特定状态，不能只看总体值。</p>''')
blocks[-1]=blocks[-1].replace('C版三对边界的总体跨界比例在Harmony后均降低；批次内结果见表。因此，本轮不支持“主要是Harmony把它们全部混成一团”。但Harmony是否影响特定状态，不能只看总体值。','C版三对边界的总体跨界比例在Harmony后均降低；但<b>C7/C9在12个可评估批次中只有4个改善，另外8个跨界增加，批次内中位变化为+1.29个百分点</b>。不能用总体改善掩盖局部边界减弱。本轮不支持“主要是Harmony把所有状态混成一团”，同时保留C7/C9的局部整合敏感性问题；这还不能直接证明过度校正，因为批次、深度及状态结构可能共同作用。')
add('真正需要重视：细分簇对重算敏感',f'''<p>B和C只有6个细胞的入口差异，共有高变基因{s['B_C_HVG_overlap']}/2000。复用B的PCA检查点后，在共同细胞上，PCA的k20邻居重叠为{trace['B_C_PCA_k20_overlap']:.2%}，Harmony后为{s['B_C_k20_overlap']:.2%}；新分区ARI为{s['B_C_ARI']:.3f}，NMI为{s['B_C_NMI']:.3f}。</p>
<p>这说明少量入口扰动经过整合和建图聚类后，部分边界发生了较大成员重分配。它不是6个细胞制造了新的生物状态，也不是正式数据被改写。当前证据把“本轮版本间变化的放大”定位到了PCA之后的处理阶段，但没有把Harmony、近邻图和Louvain各自的贡献完全拆开；也不能由此推断Harmony造成原始紧密。</p>
<p>两个版本的核心表达程序与每个簇的精确边界要分开判断。建议B仍作已有比较基线，C作为获批入口敏感性版；本轮没有充分证据把C全面升级为更可靠的正式版本。</p>{table(mapping[mapping.old_cluster.isin(['C1','C3','C2','C5','C7','C9'])])}''')
add('TCF7、LEF1、CCR7群：程序保留，身份不越界',f'''<p>原C7保留的1,090个共同细胞中，787个（72.20%）进入新N7；N7共有810个细胞，其中808个来自共同基线、2个来自新增候选。共同细胞中的N7有97.40%来自原C7，提示记忆归巢核心仍在，但原C7的完整边界并不稳定。原C9的291/360（80.83%）进入N1，而非N7；不能把新N9当原C9。</p>
<p>N7在18个可评估样本批次中，TCF7、LEF1、CCR7、SELL均同向富集。<b>这18个批次全部来自GSE314596，不能声称获得18名独立供体或多个来源的充分重复。</b>N7虽出现于5个来源，95.56%的细胞来自GSE314596，其他来源的数量仍不足以作同等强度验证。</p>{table(mem,index=True)}
<p>N7匹配表面蛋白774个细胞。CD3和CD8A的分布提供T/CD8支持；非零比例仅是描述，不是新增阳性门。</p>{table(pp)}
<p>建议保留“<b>TCF7/LEF1/CCR7/SELL相关记忆归巢／naïve样候选状态</b>”，暂不认证为干细胞样或Tpex。N7的CD44虽有66.42% RNA检出，但相对其余CD8在样本内降低；NKG7、PDCD1、TOX亦不支持该簇的效应/耗竭富集。IL7R检出高不等于本簇特异：中位差值0.339，未达到此次描述性富集标准。</p>
<p>本轮回看原论文PDF第40–41页（印刷24–25）：小鼠naïve与Tcf7hi均有Tcf7，作者用Cd44/Nkg7等效应证据区分；PDF第58–59页（印刷42–43）的PVAT TCF7hi定义包含CD44/SELL。这些是不同部分的定义，不能混用或直接给我们的人冠脉N7盖章。还需要与naïve的独立比较、CD44及效应程序、适用的蛋白或功能证据，以及跨来源/供体确认。</p>
<p>{link(R/'reports/罗论文逐层方法核对_20261105_v1/evidence/PDF_40.txt','原论文小鼠定义页')} · {link(R/'reports/罗论文逐层方法核对_20261105_v1/evidence/PDF_58.txt','原论文PVAT正文页')}</p>''')
add('6个新增候选去了哪里',table(six[['barcode','sample_batch','new_cluster','nearest_old_H30_label','nearest_label_fraction','RNA_TCF7']])+'''<p>2个进入N7，2个进入N9，2个进入N11。六者TCF7 RNA计数均为0；进入TCF7较高的群也不等于该细胞获干细胞样认证。其进入本次比较的依据仍是原批准的谱系、相对蛋白、父层上下文组合证据。新增仅占B基线的0.038%，没有形成新的统一“漏选干细胞样岛”。</p>'''+figure('02_新簇来源和新增细胞','新计算簇、来源和主要样本位置；全部样本精确组成见下载表。'))
add('样本、技术和入口仍有哪些问题',f'''<p><b>CD4 RNA全零有筛选条件影响，不能当作独立验证。</b>55,719个父层细胞中有{entryfact['parent_CD4_RNA_nonzero']:,}个检出CD4，当前15,687中为0。旧KEEP门和本次6个新增规则都使用CD4 RNA无命中条件，因此“选入后CD4为零”不是数据集缺失CD4基因，也不能证明所有CD4混入已经排尽；应结合蛋白及父层冲突细胞判断。本轮没有放宽该门。</p>
<p>深度/质量关联仍存在：C版Harmony第一维与检出基因数Spearman相关约0.532，某一维与线粒体比例绝对相关约0.647。这是关联，不能证明为唯一技术伪影；完整逐样本QC差异已列出。未追加回归、删细胞或更换阈值。</p>
<p>明显小岛也不自动更可信：N12只有43个细胞，79.07%来自GSE317680，满足本簇≥10细胞的唯一批次没有足够的其余CD8作为对照，所以样本内marker效应不可评估。N6有82.97%来自GSE198750，需继续检查来源依赖。N7由主来源占优，但最大单一样本仅14.44%，不能把来源占优等同单样本伪影。</p>{table(comp[['cluster','cells','samples','sources','samples_ge10','largest_sample_fraction','largest_source','largest_source_fraction','median_UMI','median_genes','median_mt']])}
<p>samples为sample_batch，尚不全部等同独立供体；来源比例没有按来源输入规模做期望值校正，因此这里只标示构成，不据此认定批次效应。部分边界marker（如TRAV1-2）不在继承的基因面板内，MAIT/γδ/NK边界不能据缺失表达直接排除。</p>''')
add('哪些状态保留，哪些细分应谨慎',figure('04_新簇多marker样本证据','样本内相对表达；灰色为不可评估，不能视为阴性。')+'''<ul><li><b>保留记忆归巢核心</b>：原C7→新N7，但保留naïve样/记忆候选的身份边界；本轮不改正式注释。</li><li><b>保留细胞毒效应核心作为候选</b>：原C8主要进入N8，522/534共同细胞对应，NKG7/GZMB/PRF1支持。与来源/样本表合并解释。</li><li><b>原C1/C3、C2/C5考虑在展示层归入较宽状态</b>：复用同一15,681细胞的既有37-marker配对证据，这两对没有marker达到原设的描述性标准；本轮也没有普遍改善高维边界。这不等于全基因完全无差异，不能据此自动合并所有计算簇。</li><li><b>原C9保留边界解释</b>：主要进入新N1的广泛GZMK相关区域，未成为独立记忆归巢群。</li><li><b>原C11/C12对应的增殖/干扰素程序作为叠加状态</b>：分别主要进入N10/N11；不要因为形成岛就把它们当作互斥谱系。</li><li><b>N6、N12及其他身份未明簇暂不强行命名</b>：先把来源、QC和样本证据不足保留下来，不为了图形分开而删去。</li></ul><p>以上都是独立报告中的解释建议，没有落实任何合并或正式改名。</p>''')
params=[['输入','55,719父层counts按已批准名单取15,687；继承13,777基因','必要适配'],['QC/双细胞','沿用既有QC；暂不纳入既有642；新增仅批准6；无新增算法或阈值','必要适配'],['归一化/HVG/Scale','LogNormalize 10000；vst2000；loess .3/clip sqrt(n)；仅HVG Scale max10，不回归','与既有H30完全一致'],['PCA/Harmony','PCA30；sample_batch；θ2、σ0.1、λ1、max_iter20、early_stop；4线程','与既有H30完全一致'],['Harmony内部','nclust=min(round(n/30),100)；alpha .2/tau0/block .05/max.iter.cluster4/eps .001/.01','与既有H30完全一致'],['邻居/聚类','k20；Annoy欧氏50树；SNN prune1/15；Louvain算法1、res.6、10 starts/10 iter','与既有H30完全一致'],['UMAP','umap-learn；cosine；30邻居；min_dist .3；spread1；500epochs；seed20260827','与既有H30完全一致'],['版本','R4.5.3、Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12；实测包记录附后','当前环境；非论文历史版本'],['作者复现身份','主组织参照仍为人冠脉图3.12；包内为小鼠脚本，不能声称人冠脉完整原代码','明确不同／作者未交代'],['本轮状态标注','计算簇按条码连接；没有复制作者簇号、坐标范围或手工删簇','必要适配']]
add('方法差异与复现声明',table(pd.DataFrame(params,columns=['环节','本轮实际执行','证据状态']))+f'''<p><b>本轮属于H30方法适配和获批入口敏感性比较，不属于作者原数据复现，也不是完全复刻罗论文。</b>作者未交代的参数并未因为本次运行而变成已知。更完整的论文、小鼠代码、人冠脉、人颈动脉、PVAT差异沿用{link(R/'reports/罗论文逐层方法核对_20261105_v1/01_逐项方法对照.md','逐项方法对照表')}。本轮没有重新检索或启动任何新队列。</p>
<p>继承的resolved_config.json保留了原H30任务的16323等历史身份字段，作为方法来源快照；本轮实际输入身份以authorization.json、approved_membership.csv、metadata.csv和done.json为准。函数体与已验证H30来源哈希一致。UMAP包装器传入angular.rp.forest=FALSE，但cosine实现的日志显示有效angular forest为TRUE；不把传入值和库内部有效行为混为一谈。</p>''')
add('验收、文件和下一步',f'''<p><b>已验证：</b>240合成细胞H30全链路、成员选择与样本聚合、诊断接口预检均通过；真实计算exit0。共同counts逐项一致；父对象、原CD8对象、B版坐标、B版PCA检查点前后SHA一致。A/B旧边界数值被独立精确近邻实现复算至1e−6以内；C版样本marker另用Python与R结果核对至1e−8。4张PNG目视、PDF结构与本地链接完成核验；未声称浏览器实测。</p>
<p><b>待验证：</b>作者完整人源入口及历史软件默认、样本到独立供体的身份、其他待定细胞的漏选比例、naïve与stem-like/Tpex身份，以及技术和生物连续性的相对贡献。</p><p><b>计划／建议下一步：</b>用稳定多marker核心整理主要状态与细分状态预览，并单列C7/N7的naïve对照及跨来源证据缺口；先不继续为岛形调UMAP或改变正式入口。该建议未执行，不构成后续任务自动授权。</p>
<p>计算预算4CPU/24GiB，UMAP单线程。上游、UMAP和导出存在依赖，按顺序运行；旧A/B不重复加载拟合。计算173秒；预检约60秒。诊断沿用服务器已验证环境。</p>
<details><summary>技术修复留痕（未改变科学定义）</summary><p>一次导出提前索取未生成的sessionInfo，后改为完成后收集；本地分析解释器没有SciPy，因此复用服务器既有私有环境，未升级共享依赖。诊断曾遇到Pandas字符串扩展数组与NumPy二维索引不兼容，显式转换字符串数组后续行；失败日志保留，没有重跑科学拟合。表格复制目标首次被解释为新文件，已移至本任务证据目录留存，建立明确目录后重复制，并逐文件核验。另有本地命令引号/路径通配解析错误，改用文件入口或原生路径，无科学影响。</p></details>
<p>{link(RUN/'approved_membership.csv','获批15,687名单')} · {link(T/'sample_flow.csv','每样本细胞流转')} · {link(T/'per_cell_crosswalk.csv.gz','逐细胞新旧对应')} · {link(T/'panel_markers_all_versions.csv','三版多marker证据')} · {link(T/'panel_by_sample_all_versions.csv.gz','逐样本marker效应')} · {link(E/'refit_all_gene_markers.csv.gz','新簇全基因描述效应')} · {link(E/'refit_top40.csv','各新簇top40')} · {link(T/'protein_support.csv','表面蛋白分布')} · {link(T/'pair_sample_QC_differences.csv','逐样本QC差异')} · {link(T/'QC_embedding_associations.csv','高维空间与QC关联')}</p>
<p>{link(E/'resolved_config.json','继承H30方法参数')} · {link(E/'scientific_sessionInfo.txt','实际软件版本')} · {link(E/'preflight.json','全链路预检回执')} · {link(E/'adapter_preflight.json','入口适配预检')} · {link(E/'done.json','完成与输入保全回执')} · {link(RUN/'B_PCA_reuse_receipt.json','B版PCA复用及保全')} · {link(E/'refit.csv','新坐标与计算簇')}</p>
<p>完整新Seurat对象与上游检查点保存在服务器独立LUO_CD8_ENTRY_REFIT_v1/run01目录，未替换原对象；本地保存导出数据和回执。</p>''')
page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>15,687细胞独立H30入口对照</title><style>body{font-family:"Microsoft YaHei",sans-serif;max-width:1200px;margin:36px auto;padding:0 24px;background:#fafbfc;color:#18242e;line-height:1.8}h1{font-size:28px}h2{font-size:21px;margin-top:35px}section{border-top:1px solid #dce2e7;margin-top:22px}p{max-width:1080px}.lead{font-size:18px;border-left:4px solid #366586;padding-left:18px}figure{margin:25px 0}img{width:100%;height:auto;background:white}figcaption{font-size:13px;color:#465965}.data{font-size:12px;border-collapse:collapse;display:block;overflow:auto;background:white}th,td{padding:7px 10px;border-bottom:1px solid #ddd;white-space:nowrap}th{background:#eaf0f4}a{color:#1d6090}.flow{background:#eef3f7;padding:18px;text-align:center}details{font-size:13px}li{margin:8px 0}</style><h1>15,687细胞独立H30入口对照</h1><p>2026-11-07 · LUO_CD8_ENTRY_REFIT_v1/run01 · 独立结果，未更改正式注释</p>'''+''.join(blocks)+'</html>'
(D/'00_独立对照.html').write_text(page,encoding='utf-8')
md=f'''# 15,687细胞独立H30入口对照

{verdict}

已验证：15687细胞、13777基因、49样本批次、5来源、13计算簇；预检与正式运行通过，旧输入保全。共同counts逐项一致。

{table(globalb,index=True)}

表为固定原标签、同一15681细胞、pair内k20跨界百分比；不是准确率或功能身份。A有标签自洽性优势。

B/C共同HVG1997/2000；PCA近邻重叠{trace['B_C_PCA_k20_overlap']:.2%}，Harmony近邻重叠{s['B_C_k20_overlap']:.2%}，分区ARI{s['B_C_ARI']:.3f}。变化在PCA之后放大，但未拆分Harmony/图/Louvain贡献。

原C7的787/1090共同细胞进入新N7；N7共810（含2新增），TCF7/LEF1/CCR7/SELL在18个可评估批次同向富集，但全部来自GSE314596。暂称记忆归巢/naïve样候选，不认证stem-like/Tpex。六新增均TCF7计数0，分别2个进入N7/N9/N11。

本轮是方法适配＋有限入口敏感性对照，非完整作者原数据复现。新入口CD4 RNA为零受既有筛选条件影响，父层10443/55719细胞可检出CD4；不能用筛选后的零表达自证CD4混入已清除。

待验证：其他待定细胞入口、独立供体及跨来源重复、naïve/干细胞样身份、技术与生物连续性的贡献。

建议下一步：根据稳定多marker核心整理主要/细分状态，单列naïve对照和跨来源缺口；本轮未实施正式改名、合并或进一步调参。

[完整报告与4图](00_独立对照.html)
'''
(D/'结论与证据.md').write_text(md,encoding='utf-8')
print('report written',D)
