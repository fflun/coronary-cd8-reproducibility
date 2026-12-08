from pathlib import Path
import pandas as pd,json,html,os,re,hashlib
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_MARKER_PROVENANCE_v1/run01';T=R/'results/tables/LUO_MARKER_PROVENANCE_v1';D=R/'reports/罗论文marker来源核查_20261109_v1'
s=json.loads((O/'summary.json').read_text(encoding='utf-8'));genes=pd.read_csv(T/'逐基因来源与用途.csv').fillna('');ng=pd.read_csv(T/'原论文关键marker在当前N7.csv').set_index('gene')
comparisons=[
['已知marker与聚类的关系','PDF31/印刷15：选2000 HVG，根据已知marker及HVG表达注释','step2_recluster.R:29–37：3000 HVG→PCA→Harmony→图→聚类→UMAP','H30同样先以2000 HVG聚类，之后输出预设marker；没有强制只用TCF7等聚类','必要适配','H30 pipeline.R:19–44,116–126；当前HVG.csv'],
['大类/T入口','表2.9 T为Ptprc/Cd3e，其他类型另列','作者TNK按已有NK/T标签取群','大类使用CD3D/E等比例规则；T层使用项目通用marker表并人工复核','明确不同','01_integrate_annotate_major.R:113–176；revision_v6/00_lib.R:151–190；03b_finalize_major_labels.R'],
['CD8入口','表2.9多个相关基因；人3.11仅说表达CD8A的亚群，门未写清','干CD8.R:13–15按人工标签提取','T≥2、CD8组合支持、CD4未检出及MAIT/γδ/髓系条件；蛋白补充是本项目适配','明确不同','freeze_cd8_entry_reviewed_v1.R:38–58；entry_preview.py:29–48'],
['小鼠naïve vs Tcf7hi','PDF40/24：naïve为Sell+Ccr7+Cd44−；Tcf7hi同时有Cd44/Nkg7效应与Sell/Ccr7/Il7r记忆证据','人工簇号合并；Tcf7hi/lo两条改名被注释，后续脚本却依赖这些名称','原naive_memory模块将CCR7/SELL/IL7R/TCF7/LEF1/LTB/MAL合并，未直接实施作者的二者区分','明确不同','天舟T重聚后第一步分析.R:26–37；07_cd8_only_atlas.R:390,501–502'],
['人颈动脉3.11','PDF48–50/32–34：簇5 CCR7/SELL/CD44，TCF7检出35.7%；其他偏细胞毒','压缩包无对应人颈动脉入口代码','我们记忆归巢群有部分相同程序，但未完整复现CD44和naïve对照','作者未交代','原PDF48–50；缺的是人源精确门/映射，35.7%不是通用阳性阈值'],
['人冠脉3.12','PDF49、51/33、35：主要GZMK/GZMB效应，未见明显TCF7记忆群','压缩包无该人源流程','我们存在记忆归巢候选，不应为匹配论文删除该群','明确不同','原PDF49、51；这是主要组织参照而非PVAT定义'],
['人PVAT3.18','PDF58–59/42–43：TCF7hi CD44+SELL+；GZMKhi/PRF1hi TCF7lo；LEF1/TPT1/AIF1差异证据','压缩包无PVAT五簇→三状态脚本','TCF7/CD44/SELL/LEF1已在面板；TPT1/AIF1未列面板，但全基因结果可查','必要适配','84-gene config；当前refit_all_gene_markers.csv.gz'],
['核心基因名称重合','TCF7、CCR7、SELL、IL7R、CD44等有原文证据','代码有Tcf7/Sell/Ccr7/Lef1等','名称有重合；不能把同名扩大为入口、组合定义和阈值完全相同','完全一致','仅限经核实的单个基因名称；不适用于整套marker系统'],
['补充面板的出处','并非当前84个基因均可追溯到原文具体定义','探索清单、讨论引文不等于最终发表分类器','MAL/TSHZ2/SATB1等本次未检索命中；LTB虽在探索代码出现，不等于论文主状态定义','尚未核实','122基因逐项表；不以检索无命中断言文中绝无该基因'],
['marker统计判据','已知marker和差异基因用于注释；未给出我们的样本重复阈值','step2_recluster.R:149–150：Wilcoxon、only.pos TRUE、logfc .25、min.pct .1','当前为样本内log2(CPM+1)效应中位数≥.5、≥75%同向、检出≥10%、≥3批次、每侧≥10；描述性','明确不同','TNK config marker_evidence；pipeline.R markers函数；不是论文p值或同一种logFC'],
['作者探索清单是否全部生效','论文未给全部探索过程','同一marker_gene/markergenes反复赋值；含慢性感染、糖尿病等注释','不能合并作者全部探索字符串后宣称是动脉论文最终marker标准','尚未核实','干CD8.R:38–66；天舟T重聚后第一步分析.R:67–79']]
pd.DataFrame(comparisons,columns=['环节','原论文','作者代码','我们实际做法','状态','定位']).to_csv(T/'论文代码现流程逐项对照.csv',index=False,encoding='utf-8-sig')
def rel(p):return Path(os.path.relpath(p,D)).as_posix()
def link(p,label):return f'<a href="{html.escape(rel(p))}">{html.escape(label)}</a>'
def table(df):return df.to_html(index=False,border=0,float_format=lambda v:f'{v:.3f}')
key=ng.loc[['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','PRF1','TPT1','AIF1','XCL1','CD7'],['pct_detected','median_delta','positive_fraction','matched_batches','matched_sources','in_current_84_panel']].reset_index();key.pct_detected*=100;key.positive_fraction*=100
key.columns=['基因','N7检出率%','样本内中位差值','正向批次%','批次数','来源数','当前展示面板内']
text='''# 罗论文marker来源核查

2026-11-09 · 只读核查，未重跑聚类、未改正式名单或注释。

**结论：不是全部严格照搬。核心marker部分有论文/作者代码依据，但现有面板、逐细胞入口、状态组合和统计判据包含项目自己的适配，不能称“完全按照罗论文”。**

## 核查了什么

直接读取87页原PDF并回看表2.9、图3.3、3.11、3.18原页；核验5份作者代码的归档阅读副本哈希，检查当前H30函数、父层84基因面板、旧大类/T/入口/状态marker定义。逐项检索并比较122个去重基因。中文导读仅作导航，关键定义回到原页和代码。

当前面板申请84个基因，81个能从继承计数空间导出；TRAV1-2、DCN、LUM缺失。84个中有61个被当前HVG步骤自动选中，这不表示程序强制用这61个marker聚类。全PDF可提取文本与5份代码的词项检索中，当前面板有33个未命中；图片文字、别名及其他文献未穷尽，不能把未命中写成“作者肯定没用过”。

## 与UMAP紧密到底有什么关系

marker至少有三种用途：①筛选谁进入对象；②根据表达给计算簇解释/命名；③通过数据驱动HVG选择，部分marker可能进入PCA。当前代码没有把84个marker直接当聚类特征列表。TCF7、LEF1、CCR7、SELL、IL7R均已自动进入当前2000 HVG，CD44没有进入HVG但仍在RNA表达和注释证据中。单纯改名或换展示marker不会改变已计算的UMAP；改变入口或强行改变PCA特征则会改变分析，但不等于作者原法。

因此，不能认定“图没分开是marker用错了”。真正需修正的是：不得把我们的筛选/模块标准说成论文原标准，也不能只靠TCF7/LEF1/CCR7把候选群认证成干细胞样。

## 四部分定义必须分开

- 小鼠：表2.9和PDF40（印刷24）明确包含CD44，且naïve与Tcf7hi都可高TCF7。需同时审视Cd44/Nkg7效应与Sell/Ccr7/Il7r记忆程序，不能只用TCF7高区分二者。PDF41另比较Xcl1/Cd7/Ctla2a等；鼠基因不可仅改成大写就作为人同源基因使用。
- 人颈动脉3.11：CCR7/SELL/CD44加TCF7较高，35.7%是其簇的结果，不是通用门槛；LEF1不是该段给出的完整定义。
- 人冠脉3.12：正文主要报告GZMK/GZMB效应，未见明显TCF7记忆群。我们的记忆候选不能因此删除，也不能把PVAT的定义冒称其冠脉原法。
- 人PVAT3.18：TCF7hi CD44+SELL+；另有GZMKhi和PRF1hi状态，LEF1/TPT1/AIF1为其差异表达证据。来源组织不同，仍需适配。

原PDF31中Cd8T一行印为Cd8a/Cd8d，而TCF7hiCD8T行使用Cd8a/Cd8b；本次保留该原文不一致，不默改符号。作者代码的Cd8b1等与人CD8B也不按简单字符串大写认定完全一致。

## 已发现的实际差别

1. **入口不是作者原门。** 我们使用T/CD8多marker组合、CD4 RNA未检出及γδ/MAIT/髓系排查，另有批准的ADT敏感性规则。作者代码按人工命名的簇提取，没有给出相同逐细胞分类器。当前CD4 RNA全零受入组规则约束，不能拿它自证没有CD4混入。
2. **naïve与TCF7hi尚未严格分开。** 我们旧naive_memory模块将CCR7/SELL/IL7R/TCF7/LEF1/LTB/MAL合在一起；它可识别宽记忆归巢程序，不等同作者区分naïve和Tcf7hi的标准。
3. **有论文相关展示遗漏。** TPT1、AIF1未列入当前84基因面板，但不是没有测到，也不是没有参与已有全基因分析。本次从已经完成的全基因结果提取，不新增计算。
4. **统计标准不同。** 作者代码有细胞层Wilcoxon、logfc.threshold .25、min.pct .1；我们当前报告的样本内重复效应是另一个描述性判据，不能把两者数值或显著性互换。
5. **探索代码不是最终分类器。** 多份文件重复覆盖marker_gene变量，还列有其他模型的候选marker；部分Tcf7hi/lo合并语句被注释。出现过一个基因不等于该基因确实参与最终发表的注释。

## 当前N7支持与不支持证据

N7是新15687版的810个细胞，不等同旧C7全部成员。TCF7/LEF1/CCR7/SELL有一致的样本内富集；新增核查发现TPT1、AIF1同样满足既有描述标准，与PVAT正文的部分差异证据相容。但TPT1几乎所有细胞都检出，本簇富集不等于特异身份。

CD44在N7有66.42% RNA检出，不是CD44阴性群；但相对其余CD8的样本内表达降低。NKG7、GZMK、PRF1及XCL1也相对降低，未充分复现小鼠Tcf7hi同时具备的效应特征。相对降低不能替代论文的阳性/阴性门，更不能仅据此把N7正式改成naïve。

这些样本内效应的18个可评估批次全部来自GSE314596，不能称跨来源重复。AIF1/TPT1的补充支持也不能单独解决CD8身份、污染或干细胞功能问题。现阶段保留“记忆归巢／naïve样候选”，不能认证Tpex；也不将6个新增候选按所在簇升级为干细胞样细胞。

## 修正建议与边界

先把论文对应部分的核心证据、naïve对照、谱系排查和项目补充marker分开列示；将TPT1/AIF1补入论文对照证据展示，保留未支持的CD44/效应证据。后续单队列对照使用同一套预先记录的展示和判读标准，不依图形分离程度择基因或删细胞。

**已验证**：源码、原PDF对应页、当前面板/HVG覆盖、已完成N7全基因结果及输入保全。**待验证**：补充marker最初引入时的逐项文献来源、人源作者完整入口/最终marker映射、naïve与stem-like功能身份。**计划**：单队列独立上游比较；本次未启动，未修改任何科学阈值或正式注释。

本次结论只纠正来源及用途的表述；没有证据证明把面板换成论文同名marker就能让UMAP分开。
'''
(D/'核查结论.md').write_text(text,encoding='utf-8')
body=''.join('<p>'+html.escape(x).replace('\n','<br>')+'</p>' for x in text.split('\n\n'))
links=' · '.join([link(T/'逐基因来源与用途.csv','122基因来源、用途与HVG覆盖'),link(T/'论文代码现流程逐项对照.csv','逐项方法差异表'),link(T/'论文关键定义覆盖.csv','关键定义覆盖'),link(T/'原论文关键marker在当前N7.csv','N7已有全基因证据摘录'),link(D/'核查结论.md','可转交文字结论')])
page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文marker来源核查</title><style>body{max-width:1150px;margin:30px auto;padding:0 24px;font:16px/1.85 "Microsoft YaHei",sans-serif;color:#203443}p{margin:20px 0}table{display:block;overflow:auto;font-size:12px;border-collapse:collapse}th,td{padding:9px;border-bottom:1px solid #ddd;min-width:70px}th{background:#eef3f7}img{max-width:100%;width:700px}a{color:#1e6190}</style><h1>罗论文marker来源核查</h1>'+links+body+'<h2>论文—代码—现流程对照</h2>'+table(pd.DataFrame(comparisons,columns=['环节','原论文','作者代码','我们','状态','位置']))+'<h2>N7原始证据摘录（复用已有结果）</h2>'+table(key)
for n in [31,40,50,59]:page+=f'<details><summary>原PDF第{n}页（点击展开）</summary><img src="evidence/PDF_{n}.png" alt="原论文第{n}页"></details>'
page+='<p>逐基因表中的检索命中仅为定位，不等于最终marker定义或历史引入来源。只读审计未改PROJECT_CURRENT/STATUS及正式结果。</p></html>'
(D/'00_marker核查.html').write_text(page,encoding='utf-8')
manifest=json.loads((O/'input_manifest.json').read_text(encoding='utf-8'))
assert all(hashlib.sha256((R/x['path']).read_bytes()).hexdigest()==x['sha256'] for x in manifest)
for u in re.findall(r'(?:href|src)="([^"]+)"',page):assert (D/u).is_file(),u
assert len(genes)==s['union_audited']==122 and len(ng)==16
assert set(ng.loc[['TPT1','AIF1'],'in_current_84_panel'])=={False} and ng.loc[['TPT1','AIF1'],'descriptive_positive'].all()
receipt=dict(status='READ_ONLY_AUDIT_COMPLETE',input_files=len(manifest),inputs_unchanged=True,rows=len(genes),paper_pages_visual_checked=[31,40,50,59],new_fit=False,formal_changes=False,state_files_changed=False,HTML_links_pass=True)
(O/'delivery_check.json').write_text(json.dumps(receipt,indent=2))
(O/'output_manifest.json').write_text(json.dumps([dict(path=str(p.relative_to(R)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for folder in [T,D] for p in folder.rglob('*') if p.is_file()],ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,indent=2))
