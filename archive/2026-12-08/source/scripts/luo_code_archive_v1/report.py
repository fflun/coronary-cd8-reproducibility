"""Build a source-linked static code audit. Never execute supplied R code."""
from pathlib import Path
import csv,json,re,html,hashlib,os,zipfile
ROOT=Path(__file__).resolve().parents[2]
REPORT=ROOT/'reports/罗论文代码归档与流程核查_20261025_v1'
BASE=ROOT/'references/罗论文用户提供代码_20261025_v1'
RUN=ROOT/'results/LUO_CODE_ARCHIVE_REVIEW_v1/run01'
TABLE=ROOT/'results/tables/LUO_CODE_ARCHIVE_REVIEW_v1'
records=json.loads((RUN/'code_manifest.json').read_text(encoding='utf-8'))
parse_rows=list(csv.DictReader((RUN/'parse_only.csv').open(encoding='utf-8-sig')))
for row in parse_rows:
    row['original_file']=records[int(re.search(r'\d+',row['file']).group())-1]['member']
with (TABLE/'R语法解析_未运行代码.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=parse_rows[0].keys());w.writeheader();w.writerows(parse_rows)
receipt=json.loads((RUN/'archive_receipt.json').read_text(encoding='utf-8'))
preserved=json.loads((RUN/'preserved_inputs.json').read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
code={Path(r['member']).name:(ROOT/r['reading_path']).read_text(encoding='utf-8') for r in records}
aliases={'S':'step2_recluster.R','A':'天舟T重聚后第一步分析.R','C':'干CD8.R','M':'CD8T细胞合并注释.R','E':'自跑数据.R'}
paths={Path(r['member']).name:ROOT/r['reading_path'] for r in records}
def rel(p):return os.path.relpath(p,REPORT).replace('\\','/')
def anchor(a,line):return rel(paths[aliases[a]].with_suffix('.R.html'))+f'#L{line}'
css='body{font:16px/1.8 "Microsoft YaHei",sans-serif;color:#263b44;background:#f7faf9;max-width:1300px;margin:36px auto;padding:0 26px}h1{font-size:30px;color:#164d60}h2{font-size:23px;color:#164d60;margin-top:36px}table{width:100%;border-collapse:collapse;font-size:14px;background:white}th,td{border:1px solid #d4e0e2;padding:10px;vertical-align:top;text-align:left}th{background:#e5efee}.scroll{overflow:auto}a{color:#126583}p{line-height:1.9}.flow{padding:20px;border-left:5px solid #33869b;background:#eaf3f3}code{font-family:Consolas,monospace}.line{white-space:pre-wrap;display:block;font:13px/1.7 Consolas,monospace;overflow-wrap:anywhere}.ln{display:inline-block;width:4em;color:#7a919a;text-decoration:none}.line:target{background:#fff0b7}'
for name,p in paths.items():
    lines=code[name].splitlines()
    body=''.join(f'<span class="line" id="L{i}"><a class="ln" href="#L{i}">{i}</a>{html.escape(s)}</span>' for i,s in enumerate(lines,1))
    p.with_suffix('.R.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>'+html.escape(name)+'</title><style>'+css+'</style><body><h1>'+html.escape(name)+'</h1><p>仅供阅读；凭据已脱敏，换行规范化。行号对应本阅读副本。未执行代码。</p>'+body+'</body></html>',encoding='utf-8')
md=[];ht=[]
def title(s,l=2):md.append('#'*l+' '+s);ht.append(f'<h{l}>{html.escape(s)}</h{l}>')
def p(s):md.append(s);ht.append('<p>'+html.escape(s)+'</p>')
def link(label,url):md.append(f'[{label}]({url})');ht.append(f'<p><a href="{html.escape(url,quote=True)}">{html.escape(label)}</a></p>')
def table(headers,rows):
    md.append('| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows))
    ht.append('<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(x)+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table></div>')
def csvout(name,headers,rows):
    with (TABLE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(headers);w.writerows(rows)
title('罗论文代码：归档、流程还原与现有分析差异',1)
p('2026-10-25｜静态代码核查完成。来源：用户放在桌面的“细胞分群代码.zip”。已逐一阅读全部5个R脚本，并完成仅语法解析。未运行包内分析、读取研究RDS、安装依赖、连接服务器或改动正式注释。')
title('先说结论')
p('这份代码补齐了关键方法，但它是多阶段、含探索片段的工作脚本合集，不能直接认作最终论文图的一键复现包。最明确的T/NK重聚类段采用3,000高变基因、50维PCA、按orig.ident做Harmony，邻居图和UMAP使用前25维；另有resolution=7.5细分后按簇号手工合并、排除部分簇，以及按UMAP坐标范围筛选CD8细胞的代码。我们原先按论文文字实现的2,000高变基因、30维和resolution=0.6，并不与这些代码逐参数一致。')
p('“为什么他的图更分开”现在有了更具体的可检验线索：细胞入口不同、特征与维度不同、多个小簇合成大状态，以及筛除细胞。但尚不能定量归因，也不能断言最终论文图经过坐标筛选。尤其resolution=7.5这一段没有重跑UMAP，不能把它理解成把点在二维平面直接推远。')
link('代码证据：T/NK上游与第一组UMAP（S:27–39）',anchor('S',27))
link('代码证据：高分辨率、筛簇与手工注释（A:15–57）',anchor('A',15))
link('代码证据：按UMAP坐标筛选（C:20–26）',anchor('C',20))
title('一、归档内容与来源边界')
inventory=[['step2_recluster.R','T/NK提取、两轮上游、参数扫描、marker/GO、另含部署片段','最有价值的上游方法来源，但不是可直接顺序执行的完整入口'],['天舟T重聚后第一步分析.R','读取既有T/NK对象，resolution=7.5、排除簇、手工注释、统计绘图','可见大状态由多个数值簇合并而来；最终Tcf7hi映射只有注释行'],['干CD8.R','读取已注释对象，提取CD8、坐标筛选、marker/比例展示','继承父对象UMAP；本文件没有重新PCA、Harmony或UMAP'],['CD8T细胞合并注释.R','把Naive/Tcf7hi/Tcf7lo合并为CD8T，CD4状态合并为CD4T','纯注释展示层，不是重新聚类'],['自跑数据.R','另一套QC、2000HVG和10/25维的探索代码','包含不同分支，不能直接拼成最终主线']]
table(['文件','内容','证据用途'],inventory)
p('原ZIP大小14,801字节，5个脚本原始解压总量38,359字节，ZIP CRC检查通过。包内没有RDS、counts、metadata、运行日志、sessionInfo、环境锁文件、README或人源专用复现入口。小鼠对象名、鼠基因写法、org.Mm.eg.db及WT_ND/LDLR_ND/LDLR_HFD分组共同支持：核心段针对小鼠分析。实际样本/供体数、QC前后细胞数、每幅论文图对应对象仍未确认；不能从三个组名推定只有三个生物学重复。')
p('用户在罗论文讨论中提供此包；脚本路径及内容与该背景相符，但来源身份、提交版本和最终发表图的对应仍待作者确认。压缩包内部时间戳不是最终运行日期证据。')
p('归档方式：桌面原ZIP保持不变并记录SHA-256；项目内保存凭据脱敏ZIP、5个脚本及逐文件哈希。4个脚本归档字节与原件一致，1个仅脱敏凭据；阅读副本另将CRCRLF/CRLF规范为LF。项目归档ZIP不冒称与原ZIP字节相同。需要更换凭据。')
p('原ZIP SHA-256：'+receipt['source_sha256'])
title('二、能从代码还原出的步骤，以及衔接缺口')
steps=[
 ['1','已有全组织/合并对象 → 提取NK与T cells','S:10、14','加载行被注释；原对象不在包中。不是从FASTQ或counts起步。'],
 ['2','NormalizeData → vst 3000HVG → 全基因ScaleData → PCA50 → Harmony(orig.ident)','S:27–33','NormalizeData没有显式method/scale.factor；Harmony没有显式dims.use和调参。'],
 ['3','Harmony前25维建图(k=20) → resolution1.2 → UMAP25维','S:34–39','UMAP明确umap-learn，200 epochs、15邻居、min.dist0.2，保存第一轮RDS。'],
 ['4','按簇号保留细胞 → 从归一化开始重做上游','S:40–58','注释称去12/14，但保留列表还不含0；若0存在也会被排除。无排除marker表/细胞数。'],
 ['5','分辨率0.05至1.2步长0.05扫描 → 第二组UMAP','S:59–70','第二组明确200 epochs、30邻居、min.dist0.3。代码未保存与下一文件名称相同的对象。'],
 ['缺口','下一文件读取T_cell_new_0.8_3000_25_400_30_0.3.rds','A:9','文件名暗示0.8/400，但没有生成该对象的调用或RDS；不能将文件名当有效参数证据。'],
 ['6','继承上述对象的图 → resolution7.5 → 保留55个指定簇号 → 手工合并','A:16–57','参考编号0–59是60个可能簇号，与“分59个群”注释有出入；实际簇数须对象核实。此段不重跑UMAP。'],
 ['7','读取已注释对象 → 提取3种CD8状态 → UMAP矩形范围筛选','C:9–26','沿用父T/NK的UMAP；两个CD8提取语句连续赋值，后一条覆盖前一条。'],
 ['8','表达、比例与marker展示；可再合并为总CD8/CD4','C其余段；M:11–18','多处探索变量反复覆盖；不等于按显示的所有marker自动分类。']]
table(['步骤','代码可见操作','证据行','不能补猜的部分'],steps)
csvout('流程步骤与证据.csv',['步骤','操作','来源行','限制'],steps)
p('最重要的衔接矛盾：A文件活动代码保存的是Naive CD8T、CD8 Tcm、NK_like CD8T、Gzmk+CD8T等标签；将后两类/记忆类改名为Tcf7hi/Tcf7lo的语句被注释。C和M文件却按Tcf7hi/Tcf7lo名称取细胞。若机械顺序运行现有文本，目标状态可能没有被选入。需要最终RDS或最终启用的注释映射，不能静默替作者取消注释。')
title('三、与我们现有主线的逐项差异')
comparison=[
 ['输入层级','小鼠父对象中的NK + T cells，再细分/筛除','固定人源16,323个KEEP CD8，5来源、49 sample_batch','本质差异；同参数也不保证同几何形态'],
 ['归一化','NormalizeData()，数值未显式给出','LogNormalize，scale.factor=10000','默认值需实际版本确认'],
 ['高变基因','T/NK两轮vst，3000；探索脚本另有2000','vst 2000','明确不同；论文PDF31写2000，可能为层级差异或描述简化，不能擅定'],
 ['ScaleData','全部基因；PCA仍只使用HVG','仅HVG','代码范围不同；无回归时不应直接归因为HVG的PCA变化'],
 ['PCA与Harmony输入','PCA npcs=50；Harmony未写dims.use','基线PCA/Harmony30；另做40/50敏感性','不能把作者Harmony说成只用25维；默认可能用全部PCA，需环境验证'],
 ['批次字段','orig.ident','sample_batch','字段语义须metadata核实，不能当作同义或都等于供体'],
 ['图和UMAP维度','明确dims=1:25','主线1:30；对照1:40/1:50','此前没有测试此代码的完整3000HVG/25维组合'],
 ['图邻居数','k.param=20；n.trees/prune.SNN只有注释提示','k=20，50trees，prune=1/15','k相同；不能把注释中的prune=1/8当执行参数'],
 ['聚类','先1.2，再0.05–1.2扫描；另一对象上7.5后合并','resolution0.6，Louvain，保留原数值簇','7.5是细分再合并流程，不等于最终图显示60个独立类型'],
 ['UMAP后端','T/NK两轮明确umap-learn','umap-learn','后端类型一致，精确版本未知'],
 ['UMAP几何/优化','第一轮15/0.2/200；第二轮30/0.3/200（邻居/min.dist/epochs）','30/0.3/500','存在差异；第二轮并没有更小的min.dist'],
 ['UMAP metric/seed/其他','未显式指定，包中无环境锁','cosine，固定20260827，其余参数有清单','不能用当前默认值冒充作者历史有效值'],
 ['CD8展示','提取后继承父T/NK坐标；另有坐标筛选','CD8内独立上游和UMAP；不按坐标删细胞','展示入口和成员不同'],
 ['状态定义','固定簇号手工映射，Tcf7hi替代方案为注释行','marker和样本支持的独立预览，未改正式注释','两边簇号不可互换；没有通用单基因门'],
 ['marker统计','S:149–150：Wilcoxon、only.pos=TRUE、min.pct0.1、logfc.threshold0.25','本轮C7/C9复用批次配对描述效应，无新细胞级显著性检验','比较单位不同；不应把细胞级P值当患者证据'],
 ['QC','探索脚本写nFeature>200且<2500、percent.mt<5','本轮继承冻结QC，无重筛','该段小鼠输入配^MT-；须核基因命名，不能直接套我们的数据']]
table(['环节','收到的代码','我们现有主线/对照','意义'],comparison)
csvout('作者代码_现有流程_差异表.csv',['环节','收到代码','现有流程','解释'],comparison)
p('现有流程值已回查本地resolved_config.json和pipeline.R；论文文字已回查PDF31–32。本文没有把任何“未显式指定”补成作者事实。Harmony官方接口说明默认dims.use使用全部可用PCA；这仅支持“可能50维”的推断，不确认作者版本的实际行为。')
link('Harmony官方接口：dims.use语义','https://portals.broadinstitute.org/harmony/reference/RunHarmony.html')
link('Seurat官方FindClusters：图聚类与resolution','https://satijalab.org/seurat/reference/findclusters')
link('Seurat官方RunUMAP：输入与参数','https://satijalab.org/seurat/reference/runumap')
title('四、Tcf7hi究竟怎么命名？对C7/C9意味着什么？')
maps=[
 ['Naive CD8T','1,3,4,5,6,10,11,14,17,34,35','活动赋值','保留Naive名称'],
 ['CD8 Tcm','50,38,26,58,18,20','活动赋值','与下一行一起出现在被注释的Tcf7hi替代方案'],
 ['NK_like CD8T','19,41','活动赋值','替代方案包含效应/NK-like方向；不是仅按TCF7最高命名'],
 ['Gzmk+CD8T','25','活动赋值','被注释的另一方案将该簇命名为Tcf7lo CD8T']]
table(['活动标签','原代码小簇编号','执行状态','与替代命名的关系'],maps)
csvout('CD8原簇映射_活动与注释区分.csv',['标签','簇编号','状态','解释'],maps)
link('查看活动映射与被注释的Tcf7hi/Tcf7lo行（A:29–37）',anchor('A',29))
p('这为论文“记忆＋效应”的宽状态命名补充了代码线索，但不是最终版本证据，也不是给我们C7/C9贴标签的直接映射。C7是人源30PC分支的编号，与代码小鼠编号7完全无关。代码没有提供一个可应用于我们数据的TCF7/LEF1/CCR7阈值分类器；其末尾Tcf7>0是在已注释Tcf7hi群里统计检出比例，不是用这个阈值创建该群。')
p('因此暂保留既有结论：C7是内部证据更稳定的TCF7-high记忆相关候选，C9具较强效应方向；需要联合表达、Naive参照及作者最终标签确认。不能因注释行含NK_like就把C9直接升级为目标，也不能把C7+C9未经验证合并成论文Tcf7hi。')
title('五、哪些步骤能影响“看起来分得开”？')
table(['因素','代码证据','目前能下的结论'],[
 ['父T/NK空间与CD8专属空间不同','S先T/NK上游，C只subset/DimPlot','显示的CD8坐标可继承T/NK空间。不是我们CD8内新拟合的同一种展示入口。'],
 ['高变基因、Harmony及维度改变','3000HVG、PCA50、图/UMAP25','可能改变邻域和布局；未做匹配对照，不能量化它解释了多少。'],
 ['小簇合为较少状态','A高分辨率后按编号命名；M再合成总CD8/CD4','减少颜色类别和内部边界会影响视觉理解；不会自行移动二维坐标。'],
 ['按簇号排除细胞','S保留列表；A保留55个编号','改变细胞成员；是否是污染、双细胞或其他原因需原marker/QC证据。'],
 ['按UMAP矩形范围筛选','C保留−8<UMAP_1<5且−5<UMAP_2<5','这是对象subset，不只是坐标轴放大。若成功执行会移除范围外细胞，可能改变视觉分离和比例；实际应用及数量未证实。'],
 ['更小min.dist','第一轮0.2，第二轮0.3','只有第一轮更小；不能说他所有图都靠特殊min.dist拉开。'],
 ['resolution=7.5','A未随后RunUMAP','不能解释点坐标被推远，只改变图上的聚类标签。']])
p('这些发现不证明我们的数据质量差，也不证明论文图的分离全来自筛选。要判断主因，需要对应论文图的过滤前后对象、坐标和保留名单；当前包缺少这些材料。不能把坐标矩形当成可迁移的生物学QC门槛。')
title('六、运行完整性与值得保留的问题记录')
issues=[
 ['输入/对象缺失','S:1、10、14、22、45','清空环境后加载语句被注释，随后使用data/T_cells_new；另有T_cells_new_new命名不一致。不能从空会话直接运行。'],
 ['参数交接缺口','S:64–65；A:9','可见调用为200epochs，读入文件名含400；不能擅自选400并声称最终参数。'],
 ['筛簇注释不等于实际保留','S:42–43；A:19–28','S列表额外不含0；A的59群注释与0:59不一致。仅能验证列表，不知道实际丢弃细胞数。'],
 ['注释版本不连贯','A:30–37、57；C:13–14','活动代码保存旧标签，后续按新标签选；同一变量两次赋值覆盖。'],
 ['移除对象后继续使用','C:19、68及后文','rm(T_cells)后仍多次绘图/提取，顺序执行会依赖未写出的重新加载。'],
 ['探索语句的语义','S:22；E:41','==c(8,11,12)是向量比较，不是%in%成员筛选；c(0.05,1.2,0.05)不是seq扫描。保留原文，不替作者静默改科学结果。'],
 ['比例分母','A:185–186、208–211；M:46–49','nrow(Seurat对象)是特征数，不是细胞数；另有按group列出计数却除全对象细胞数，只能解释为全体贡献，不能叫组内比例。末尾position=fill/组内归一化片段另当别论。'],
 ['差异与富集交接','S:149、162','生成T_cells_new.diff，富集却引用T_cells.diff；筛选使用p_val<0.05。包中未见明确背景universe。'],
 ['统计单位','C:160–199','每个细胞的表达进入t.test，没有样本/供体层建模；不照搬为我们的疾病组统计证据。'],
 ['物种/名称与状态','E:9–18；S:79–80','小鼠对象配^MT-，部分marker含别名/蛋白名称与混合大小写；必须核对真实行名。S的#Tscm注释只是候选marker列表，不是分类或功能验证。'],
 ['输出对象与变量','A:90–92；C:38–67','提取CD8_subset后却saveRDS(T_cells)；markergenes反复覆盖，逐行运行只使用最后赋值。'],
 ['运行环境','5文件均无sessionInfo/锁文件','scCustomize注释提到所需版本不等于实际安装版本。不能由语法通过声称Seurat/Harmony/Python链已可用。']]
table(['问题','位置','含义'],issues)
csvout('代码衔接与待确认问题.csv',['问题','来源行','说明'],issues)
p('仅语法检查：本机R4.6.1对5个脱敏副本parse通过，没有source/eval任何表达式。第一次受中文命令行路径/locale处理影响，文件数断言失败；同一任务改用ASCII临时副本并设置进程级LC_ALL=C后通过，两个记录保留。没有安装包、加载Seurat对象或启动科学计算，因此本次没有“科学运行环境预检通过”的结论。')
title('七、哪些已经解决，哪些还应向罗确认')
table(['状态','内容'],[
 ['已验证：这份代码写了什么','T/NK层3000HVG；PCA50；orig.ident Harmony在FindNeighbors/FindClusters前；图/UMAP25维；两组UMAP显式参数；高分辨率后手工合并；坐标筛选语句。'],
 ['待验证：最终论文实际采用什么','图3.3及CD8子图对应哪个RDS；200还是400epochs；哪个聚类/过滤版本；Tcf7hi注释行最终是否启用；被排除细胞和依据；orig.ident到样本映射；实际环境和未给参数。'],
 ['待验证：人源流程','包中没有颈动脉、冠脉、PVAT的完整人源脚本/对象；不能把这份小鼠工作脚本称为所有人源图的原代码。'],
 ['计划：如开展新的独立对照','固定现有细胞，按确认后的3000HVG、PCA/Harmony维度及25维图建立独立分支；明确区分上游与UMAP几何效应。暂不启用坐标删细胞，不搬用小鼠簇号。尚未运行。']])
p('建议下一步进行什么：先确认“图3.3最终对象＋对应运行参数＋最终celltype映射＋过滤前后细胞名单”。这些材料比再发一份散装绘图脚本更能解决分离原因和目标群定义。现有明确代码已经可以用于设计下一轮独立对照，但不能承诺只换这些参数就得到相同分离效果。')
title('归档与证据入口')
link('凭据脱敏代码ZIP',rel(BASE/'细胞分群代码_凭据脱敏.zip'))
for a,name in aliases.items():link(a+'：'+name+'（可定位行号）',anchor(a,1))
for f in TABLE.glob('*.csv'):link(f.name,rel(f))
link('罗论文PDF',rel(ROOT/'references/403007220014_罗仁飞_学位论文.pdf'))
link('此前C7/C9证据对照',rel(ROOT/'reports/C7与C9罗论文干细胞样定义对照_20261023_v1/00_C7与C9证据对照.html'))
link('我们实际运行参数',rel(ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/resolved_config.json'))
(REPORT/'流程核查与结论.md').write_text('\n\n'.join(md)+'\n',encoding='utf-8')
(REPORT/'00_代码流程与差异入口.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文代码流程与差异</title><style>'+css+'</style><body>'+''.join(ht)+'</body></html>',encoding='utf-8')
(BASE/'README_归档说明.md').write_text('# 罗论文讨论中用户提供的代码归档\n\n2026-10-25。桌面原ZIP保留，项目归档已脱敏。需要更换凭据。\n\n5个R文件；没有RDS或原始数据。原始文件哈希与归档文件哈希分别记录。阅读副本仅额外规范换行。未运行任何分析代码。\n\n[分析报告](../../reports/罗论文代码归档与流程核查_20261025_v1/00_代码流程与差异入口.html)\n\n原ZIP SHA-256：'+receipt['source_sha256']+'\n',encoding='utf-8')

# Static consistency checks on the review, not a scientific rerun.
assert 'nfeatures = 3000' in code[aliases['S']] and 'npcs = 50' in code[aliases['S']]
assert 'resolution = 7.5' in code[aliases['A']]
assert not re.search(r'^\s*[^#\n]*RunUMAP\(',code[aliases['A']],re.M)
assert not re.search(r'^\s*[^#\n]*RunUMAP\(',code[aliases['C']],re.M)
keeptext=re.search(r'T_cells_filter <- subset\(T_cells, idents = c\((.*?)\)\)',code[aliases['A']],re.S).group(1)
keep=[int(n) for n in re.findall(r'\d+',keeptext)]
assert len(keep)==55 and set(range(60))-set(keep)=={46,49,55,56,59}
assert re.search(r'^#celltype.*Tcf7hi',code[aliases['A']],re.M)
parse=list(csv.DictReader((RUN/'parse_only.csv').open(encoding='utf-8-sig')))
assert len(parse)==5 and all(r['parse_pass']=='TRUE' and r['executed']=='FALSE' for r in parse)
for i,r in enumerate(records,1):
    assert sha(ROOT/r['archive_path'])==r['archive_sha256']
    assert sha(ROOT/r['reading_path'])==r['reading_sha256']
    assert sha(ROOT/r['syntax_copy'])==r['reading_sha256']
assert all(sha(ROOT/r['path'])==r['sha256'] for r in preserved)
assert sha(Path(receipt['source']))==receipt['source_sha256']
# Check all newly generated readable code copies have no unredacted token/secret assignments.
for base in [BASE/'unpacked',REPORT/'code_reading',RUN/'syntax_inputs']:
    for file in base.rglob('*.R'):
        values=re.findall(r"(?i)(?:token|secret)\s*=\s*['\"]([^'\"]*)['\"]",file.read_text(encoding='utf-8'))
        assert all(v=='[REDACTED]' for v in values)
        accounts=re.findall(r"setAccountInfo\(\s*name\s*=\s*['\"]([^'\"]*)['\"]",file.read_text(encoding='utf-8'))
        assert all(v=='[REDACTED]' for v in accounts)
with zipfile.ZipFile(BASE/'细胞分群代码_凭据脱敏.zip') as z:
    assert z.testzip() is None and len(z.infolist())==5
    for r in records:assert hashlib.sha256(z.read(r['member'])).hexdigest()==r['archive_sha256']
links=re.findall(r'href="([^"]+)"',(REPORT/'00_代码流程与差异入口.html').read_text(encoding='utf-8'))
localchecks=0
for url in links:
    if url.startswith('https://'):continue
    address,_,frag=html.unescape(url).partition('#')
    target=REPORT/address
    assert target.exists(),address
    if frag:assert f'id="{frag}"' in target.read_text(encoding='utf-8')
    localchecks+=1
(RUN/'completion_receipt.json').write_text(json.dumps(dict(status='STATIC_REVIEW_ARCHIVE_PASS',review_date='2026-10-25',code_files=5,syntax_parse_files=5,scientific_execution=False,old_inputs_unchanged=len(preserved),desktop_zip_unchanged=True,credential_values_redacted=True,local_links_verified=localchecks,source_links_have_line_anchors=True,formal_annotation_unchanged=True,project_current_status_unchanged=True,browser_visual_review=False),ensure_ascii=False,indent=2),encoding='utf-8')
print('PASS: five code files reviewed; archive/source checks; parse only; links; unchanged existing inputs.')
