from pathlib import Path
import json,html,os,re
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];TAG='LUO_AUTHOR_CODE_RUN_v1';RUN=ROOT/'results'/TAG/'run01';D=RUN/'remote';F=ROOT/'results/figures'/TAG;T=ROOT/'results/tables'/TAG
REPORT=ROOT/'reports/作者代码参数独立重跑_20261025_v1';REPORT.mkdir(parents=True,exist_ok=True)
up=json.loads((D/'upstream_complete.json').read_text(encoding='utf-8'));done=json.loads((D/'diagnostic_complete.json').read_text(encoding='utf-8'));qa=json.loads((RUN/'validation_receipt.json').read_text(encoding='utf-8'));render=json.loads((RUN/'render_receipt.json').read_text(encoding='utf-8'))
visual=json.loads((RUN/'visual_review.json').read_text(encoding='utf-8'))
um=pd.read_csv(D/'umap_metrics.csv').set_index('id');hi=pd.read_csv(D/'highdim_metrics.csv').set_index('space');cross=pd.read_csv(D/'cluster_crosswalk.csv',dtype={'author_cluster':str});sup=pd.read_csv(D/'cluster_support.csv',dtype={'cluster':str});markers=pd.read_csv(D/'marker_summary.csv',dtype={'cluster':str});profile=pd.read_csv(D/'marker_profile_agreement.csv')
def rel(p):return os.path.relpath(p,REPORT).replace('\\','/')
md=[];ht=[]
def title(s,l=2):md.append('#'*l+' '+s);ht.append(f'<h{l}>{html.escape(s)}</h{l}>')
def p(s):md.append(s);ht.append('<p>'+html.escape(s)+'</p>')
def link(label,target):
 url=rel(target);md.append(f'[{label}]({url})');ht.append(f'<p><a href="{html.escape(url)}">{html.escape(label)}</a></p>')
def table(headers,rows):
 md.append('| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(str,row))+' |' for row in rows))
 ht.append('<div class="scroll"><table><tr>'+''.join('<th>'+html.escape(x)+'</th>' for x in headers)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(v))+'</td>' for v in row)+'</tr>' for row in rows)+'</table></div>')
def image(name,caption):
 path=F/(name+'.png');md.append(f'![{caption}]({rel(path)})');ht.append(f'<figure><a href="{rel(path)}"><img src="{rel(path)}" alt="{html.escape(caption)}"></a><figcaption>{html.escape(caption)}</figcaption></figure>')
title('按收到的代码参数独立重跑：上游、UMAP与旧图对照',1)
p('2026-10-25｜固定16,323个CD8细胞、13,777个基因、5个来源、49个sample_batch。真实上游及两组UMAP已完成，预检和正式阶段exit=0。旧结果及正式注释保留。')
title('结果先看这里')
p(visual['scientific_observation'])
p(f'本次resolution=1.2得到{up["clusters_r12"]}簇，resolution=7.5得到{up["clusters_r75"]}簇；旧基线13簇。增加簇数不等于出现同样多的独立细胞类型。高分辨率两行共用同一套坐标，不能把颜色边界增加当作二维点被推远。')
image('01_旧簇固定颜色_三图对照','用完全相同的旧C0–C12标签着色，比较几何布局；所有细胞都保留。点击图片放大。')
title('计算确实从上游重跑，哪些对齐了？')
table(['步骤','本次实际运行','与收到代码的关系'],[
 ['归一化与特征','RNA counts → NormalizeData → vst 3000HVG → 全基因ScaleData','复用作者明确调用；不是仅替换UMAP画法。'],
 ['PCA与Harmony','重新计算PCA50；sample_batch做Harmony50','作者PCA写50、Harmony省略dims.use；当前安装版本默认使用全部PCA，已显式固定50并核实。'],
 ['邻居图','Harmony前25维，k=20','与作者显式dims=1:25、k.param=20一致。'],
 ['聚类','同一图分别resolution=1.2和7.5','来自作者明确代码；7.5只展示原始细分，不照抄小鼠簇号合并。'],
 ['UMAP A','umap-learn；25维；15邻居；min.dist0.2；200轮','对应step2第一轮显式参数。'],
 ['UMAP B','umap-learn；25维；30邻居；min.dist0.3；200轮','对应step2第二轮显式参数；与A共享固定细胞和新上游，不重演作者中间删簇。'],
 ['复现与资源','种子20260827；总4CPU/24GiB；两个UMAP worker各1线程','随机性和资源固定属于本项目适配。两组结果均交付，不按外观择优删结果。']])
p('主要版本适配：复用已验证Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12。作者没有固定Harmony数值，本轮沿当前默认自动估计lambda、theta=2、max_iter=10；旧主线是lambda=1、max_iter=20。Harmony日志显示本轮4次迭代后收敛，不等于批次效应完全消除。')
p('执行接口：上游使用Seurat/Harmony官方函数；UMAP由两进程调用与Seurat官方Python包装器对应的umap-learn参数。预检已实际调用官方RunUMAP并检查同一私有环境的并行UMAP链路；当前版本有效参数和安装接口已归档。科学计算前仅使用600个合成细胞预检，未为预检重复读取真实大对象。')
title('定量比较：统一旧标签，避免换分群后自证分离')
names={'BASELINE':'旧基线','AUTHOR_n15_d02':'代码UMAP A：15 / 0.2 / 200','AUTHOR_n30_d03':'代码UMAP B：30 / 0.3 / 200'}
rows=[]
for key,name in names.items():
 x=um.loc[key];rows.append([name,f'{x.silhouette_baseline:.4f}',f'{x.same_baseline:.2%}',f'{x.same_dataset:.2%}',f'{x.same_sample_batch:.2%}'])
table(['二维坐标','固定旧标签轮廓系数','20近邻同旧簇比例','同来源近邻比例','同sample_batch近邻比例'],rows)
p('轮廓系数使用固定随机种子、最多4000细胞抽样；近邻指标使用全部细胞的欧氏k20。旧标签用于一致比较，但本身来自旧Harmony图，因此不是独立真值，也不能因旧标签混合就判新分析错误。同来源/同批次比例只描述结构，不能单独判定批次校正优劣或生物保真。')
table(['二维坐标','统一使用本轮r1.2标签的轮廓系数','同本轮r1.2簇近邻比例'],[[names[key],f'{um.loc[key,"silhouette_author_r12"]:.4f}',f'{um.loc[key,"same_author_r12"]:.2%}'] for key in names])
p('反过来统一使用本轮19簇标签，新UMAP比旧UMAP更支持这套新分群。这说明评价依赖所用分群，并不支持简单判定新流程全部更差；不过新标签来自新上游，也不是外部独立验证，实际图形主体仍相连。')
rows=[]
for key,name in [('baseline_H30','旧Harmony30'),('author_H25','新Harmony前25维')]:
 x=hi.loc[key];rows.append([name,f'{x.silhouette_baseline:.4f}',f'{x.same_baseline:.2%}',f'{x.same_dataset:.2%}',f'{x.same_sample_batch:.2%}'])
table(['高维空间','固定旧标签轮廓系数','同旧簇近邻','同来源近邻','同批次近邻'],rows)
p(f'新旧高维k20邻居平均重叠为{done["highdim_k20_overlap"]:.2%}；新resolution1.2与旧标签的ARI={done["ARI_r12_to_baseline"]:.3f}。这些数值说明上游结构发生变化，不说明哪一个自动正确。此次同时改变HVG、维度、Harmony默认参数和分辨率，不能将全部变化归因于某一个设置。A与B之间则固定上游，仅同时改变邻居数与min.dist。')
image('02_作者分辨率12与75','上排resolution1.2，下排7.5；同列坐标完全一致。临时新编号A/F不等于论文作者簇号。')
title('旧C7/C9与marker的去向')
focus=[]
for c in ['LUO_V1_C7','LUO_V1_C9']:
 x=cross[(cross.branch=='author_r12')&(cross.original_cluster==c)].sort_values('intersection',ascending=False)
 for row in x.head(3).itertuples():
  s=sup[(sup.branch=='author_r12')&(sup.cluster==row.author_cluster)].iloc[0]
  m=markers[(markers.branch=='author_r12')&(markers.cluster==row.author_cluster)]
  positive=m[m.descriptive_positive & m.gene.isin(['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5'])].gene.tolist()
  focus.append([c.replace('LUO_V1_',''),'A'+row.author_cluster,row.intersection,f'{row.recall:.1%}',f'{row.purity:.1%}',s.cells,'; '.join(positive) or '本面板未达正向描述筛选',f'{s.dominant_source}：{s.dominant_source_fraction:.1%}'])
table(['旧簇','新r1.2簇','交集细胞','占旧簇','占新簇','新簇细胞数','一致正向marker','最大来源占比'],focus)
pd.DataFrame(focus,columns=['original_cluster','new_cluster','intersection','recall','purity','new_cells','positive_markers','dominant_source']).to_csv(T/'C7_C9主要去向.csv',index=False,encoding='utf-8-sig')
p('表内每个旧簇仅列交集最多的前三个新簇，完整交叉表另附。marker在同sample_batch内比较该簇与其余细胞的RNA汇总表达：两边≥10细胞、合格批次≥3、中位log2(CPM+1)差≥0.5、正向批次≥75%、检出≥10%。这是描述筛选，无新增细胞级p值，也不是作者干细胞样门槛。')
p('本轮A6保留旧C7的1007/1108（90.9%），A6共1105细胞，其中91.1%来自旧C7；TCF7、LEF1、CCR7、SELL、IL7R仍通过正向一致性描述筛选。A6的21个合格批次中，20个来自GSE314596、1个来自GSE184073；不能把后者一个批次称为独立来源充分验证。旧C9有304/377（80.6%）进入A10，但A10共833细胞，旧C9只占36.5%，因此不能把A10直接改名为旧C9。')
med=profile.groupby('branch').profile_spearman.median()
table(['分群','可评估簇的留一批次marker谱相关性中位数'],[[k,f'{v:.3f}'] for k,v in med.items()])
p('上述相关性是全部可评估“簇×批次”条目的中位数；高分辨率会改变细胞数和可评估批次集合，不是完全配对的优劣排名。sample_batch不等于独立供体，现有供体/疾病身份缺口继续保留。')
image('03_旧C7_C9_固定成员投影','旧C7/C9细胞全数追踪：新图分开或混合都不改变原成员，不把几何位置当身份认证。')
image('04_TCF7_LEF1_CCR7_同表达色标','同一份RNA表达在三种布局中的位置；三图共享每个基因的色标。')
image('05_新簇marker表达','resolution1.2新簇的多marker表达。点大小是检出率，颜色是平均归一化表达。')
title('与罗论文原图比较时必须保留的差别')
p('本轮是“作者代码明确参数在现有人源CD8固定输入上的独立实现”，不是小鼠T/NK原图的逐细胞复现。作者代码先在T/NK父空间计算、再提取CD8；我们本轮在CD8内部重算。没有应用作者按簇号排除、手工合并或UMAP矩形筛选，也没有拿缺少实际调用的400epochs文件名覆盖明确的200epochs代码。')
p('原论文图3.3也包含相邻/连接的区域，Naive、Tcf7hi、Tcf7lo不是要求每一类都成为孤岛。不能只按空白间隔判定目标群。下面保留小鼠原图作背景参照，其细胞组成、物种和注释层级不同。')
paper=ROOT/'reports/罗仁飞论文_全文精读_20261021/assets/fig_3_03.png'
md.append(f'![罗论文图3.3]({rel(paper)})');ht.append(f'<figure><img src="{rel(paper)}" alt="罗论文图3.3"><figcaption>罗论文图3.3，PDF40／印刷24。原图，不是本轮计算结果。</figcaption></figure>')
title('验证、保全与下一步')
p(f'已验证：真实上游与UMAP完成；同细胞顺序及counts哈希保留，父RDS前后SHA一致，{len(json.loads((D/"parent_manifest.json").read_text()))}项父导出再次校验；{qa["remote_hashes"]}项远端导出逐文件SHA通过，{qa["checks"]}项数值/文件检查通过。5张PNG目视检查及5张PDF可读性检查通过；HTML完成结构与链接检查，未声称浏览器实测。')
p('运行中没有重启科学计算。SSH曾在远端返回完整JSON及exit0后发生本地客户端收尾异常，按原回执核实并保留非零本地退出记录；未把它伪装成正常客户端退出或重发已启动任务。Harmony初始化有一次中心重复重试信息，随后4轮收敛，最终数值有限。')
p('本地交付中修复了两项技术问题：数值核验起初引用旧37-marker导出，后改为既有45-marker完整导出并核对barcode；报告读取回执时显式指定UTF-8。均未重跑或改变科学计算。')
p('待验证：作者历史包版本、最终过滤/合并及父对象；新簇生物学身份；跨独立供体复现；现有几何连续结构的生物与技术贡献。本轮没有新增疾病统计或确认干细胞样功能。')
p('建议下一步进行什么：先看固定旧标签与C7/C9投影，再结合新簇的marker和样本证据确定要保留的状态层级。若仍希望更贴近论文的展示入口，应单独评估完整T/NK父空间的可比输入；不继续以“把图拉成孤岛”为目标调参或删细胞。本条只是建议，未启动新阶段。')
title('下载与完整记录')
for n in render['figures']:link(n+'（PDF）',F/(n+'.pdf'))
for pth in sorted(T.glob('*.csv')):link(pth.name,pth)
link('本次固定配置',RUN/'config.json');link('数值核验回执',RUN/'validation_receipt.json');link('原代码审查报告',ROOT/'reports/罗论文代码归档与流程核查_20261025_v1/00_代码流程与差异入口.html')
css='body{font:16px/1.85 "Microsoft YaHei",sans-serif;color:#243d48;max-width:1320px;margin:36px auto;padding:0 26px;background:#f8faf9}h1{font-size:30px}h2{font-size:23px;margin-top:38px;color:#1e6474}table{width:100%;border-collapse:collapse;font-size:14px;background:white}th,td{padding:10px;border:1px solid #d1dfe2;vertical-align:top;text-align:left}th{background:#e5eff0}.scroll{overflow:auto}img{max-width:100%;height:auto}figure{margin:26px 0;padding:12px;background:white;border:1px solid #dce5e5}figcaption{font-size:14px;color:#526d78}a{color:#116585}p{line-height:1.95}'
(REPORT/'结果与参数说明.md').write_text('\n\n'.join(md)+'\n',encoding='utf-8')
page=REPORT/'00_新旧UMAP对照.html';page.write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>作者代码参数独立重跑</title><style>'+css+'</style><body>'+''.join(ht)+'</body></html>',encoding='utf-8')
targets=re.findall(r'(?:href|src)="([^"]+)"',page.read_text(encoding='utf-8'))
for target in targets:assert (REPORT/html.unescape(target)).exists(),target
(RUN/'report_receipt.json').write_text(json.dumps(dict(status='REPORT_LINKS_PASS',links=len(targets),page=str(page),browser_tested=False),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='REPORT_PASS',links=len(targets)),ensure_ascii=False))
