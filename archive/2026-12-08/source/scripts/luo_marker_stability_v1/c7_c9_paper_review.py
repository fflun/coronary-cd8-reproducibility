"""Read-only review of frozen exported evidence; no annotation or model changes."""
from pathlib import Path
import json, hashlib, sys, html
import pandas as pd
import numpy as np
import matplotlib

ROOT = Path(__file__).resolve().parents[2]
TAG = 'LUO_C7_C9_PAPER_REVIEW_v1'
RUN = ROOT/'results'/TAG/'run01'
OUT = ROOT/'results/tables'/TAG
REPORT = ROOT/'reports/C7与C9罗论文干细胞样定义对照_20261023_v1'
for p in [RUN, OUT, REPORT]:
    p.mkdir(parents=True, exist_ok=False)
D = ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'
E = ROOT/'results/tables/LUO_HARMONY_MARKER_STABILITY_v1'
P = ROOT/'reports/罗论文全文重读与UMAP核查_20261023_v2/evidence'
prior = ROOT/'results/LUO_STATE_ANNOTATION_PREVIEW_v1/run01/environment_preflight.json'
env = json.loads(prior.read_text(encoding='utf-8'))
assert env['status'] == 'LOCAL_PREFLIGHT_PASS'
assert (env['python'],env['numpy'],env['pandas'],env['matplotlib']) == (sys.version,np.__version__,pd.__version__,matplotlib.__version__)
(RUN/'environment_receipt.json').write_text(json.dumps(dict(status='REUSED_VERIFIED_LOCAL_ENVIRONMENT',receipt=str(prior),versions_unchanged=True,execution='Local single process, existing CSV summaries only; no server or RDS access'),ensure_ascii=False,indent=2),encoding='utf-8')
pairpath = ROOT/'results/LUO_HARMONY_MARKER_STABILITY_v1/run01/remote/pair_genes/H30.csv.gz'
inputs = [D/'all_gene_cluster_sample_effects.csv.gz',pairpath,E/'cluster_support_review.csv',E/'baseline_cluster_stability.csv',E/'input_context_summary.csv',D/'cell_context.csv',D/'labels/H_sample30_original.csv',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',prior,ROOT/'results/tables/LUO_STATE_ANNOTATION_PREVIEW_v1/逐细胞_仅预览映射_不写回对象.csv']+[P/f'page_{n:03}.txt' for n in [32,33,40,41,43,48,49,58,68]]
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
manifest = [{'path':str(p.relative_to(ROOT)),'sha256':sha(p)} for p in inputs]
(RUN/'input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')

core = ['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5','CTSW','TPT1','AIF1']
extra = ['XCL1','CD7','KLRK1','KLRC2','CXCR3','IL18RAP','ANXA2','SMAD3','CCL4','CXCR6']
genes = core + extra
allg = pd.read_csv(inputs[0])
allg = allg[(allg.branch=='H_sample30_original') & allg.cluster.isin(['LUO_V1_C7','LUO_V1_C9']) & allg.gene.isin(genes)].copy()
allg['cluster'] = allg.cluster.str.replace('LUO_V1_','',regex=False)
assert len(allg)==len(genes)*2
pairs = pd.read_csv(pairpath)
pairs = pairs[(pairs.pair_id=='H30__C7__C9') & pairs.gene.isin(genes)].copy()
assert len(pairs)==len(genes) and pairs.matched_batches.eq(15).all() and pairs.matched_sources.eq(1).all()
sup = pd.read_csv(E/'cluster_support_review.csv').query("version=='H30' and cluster in ['C7','C9']")
stab = pd.read_csv(E/'baseline_cluster_stability.csv').query("H30_cluster in ['C7','C9']")
ctx = pd.read_csv(D/'cell_context.csv',keep_default_na=False)
labels = pd.read_csv(D/'labels/H_sample30_original.csv')
assert len(ctx)==16323 and ctx.barcode.equals(labels.barcode)
ctx['review_cluster'] = labels.cluster.str.replace('LUO_V1_','',regex=False)
source = ctx[ctx.review_cluster.isin(['C7','C9'])].groupby(['review_cluster','dataset']).agg(cells=('barcode','size'),sample_batches=('sample_batch','nunique')).reset_index()
source['cluster_fraction'] = source.cells/source.review_cluster.map(sup.set_index('cluster').cells)
sample = ctx[ctx.review_cluster.isin(['C7','C9'])].groupby(['review_cluster','dataset','sample_batch']).size().rename('cells').reset_index()
merged = allg[allg.cluster=='C7'].merge(allg[allg.cluster=='C9'],on='gene',suffixes=('_C7','_C9'),validate='one_to_one').merge(pairs,on='gene',validate='one_to_one')
merged = merged.set_index('gene').loc[genes].reset_index()
for df,name in [(merged,'24基因_C7_C9_已有表达与批次差异.csv'),(sup,'样本支持_既有指标.csv'),(stab,'跨PC稳定性_既有指标.csv'),(source,'各来源细胞与批次数.csv'),(sample,'各sample_batch细胞数.csv')]:
    df.to_csv(OUT/name,index=False,encoding='utf-8-sig')

md=[]; ht=[]
def title(s,level=2):
    md.append('#'*level+' '+s); ht.append(f'<h{level}>{html.escape(s)}</h{level}>')
def para(s):
    md.append(s); ht.append('<p>'+html.escape(s)+'</p>')
def table(headers,rows):
    md.append('| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*len(headers))+' |\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows))
    ht.append('<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(h)+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(v))+'</td>' for v in r)+'</tr>' for r in rows)+'</tbody></table></div>')
title('C7 与 C9：对照罗论文干细胞样群的独立证据复核',1)
para('2026-10-23｜基于 H30 原簇及既有 Harmony 30/40/50 PC 结果；固定 16,323 个细胞。此文件是独立解释预览，不修改正式注释、细胞名单、旧报告或 UMAP。')
title('结论：C7 是更可靠的 TCF7hi 相关候选，尚不能确认为论文的干细胞样群')
para('综合论文人源结果、记忆/归巢基因程序和跨参数稳定性，优先保留 C7 作为 TCF7-high 记忆相关候选。C9 更明显兼有记忆与效应表达，贴近论文小鼠“记忆＋效应”组合的一个方面；但它的 TCF7、LEF1、CCR7 富集不稳定，跨 PC 不形成可靠对应簇，现有证据不足以使它优先于 C7。这个判断是有依据的解释，不是已验证的功能身份，也没有生成新评分或数值门槛。')
title('一、先分清论文中的三个参照')
table(['参照及页码（PDF／印刷）','论文给出的表达特征','对本项目的含义'],[
 ['小鼠，40／24、41／25','Naive 和 Tcf7hi 都可高表达 Tcf7；Naive 为 Sell+Ccr7+Cd44−；Tcf7hi 同时具备 Cd44/Nkg7 效应与 Sell/Ccr7/Il7r 记忆特征。与 Naive 比还上调 Xcl1、Cd7、Ctla2a。','高 TCF7 不能单独区分 Naive 和目标群；必须保留记忆与效应两面证据。'],
 ['人颈动脉，48–49／32–33','目标簇 TCF7 检出比例最高（35.7%），伴记忆/归巢特征；其余簇偏 NKG7/GZMK/CCL5 效应。','35.7% 是该数据的观察结果，不是通用阳性阈值；不能拿我们的百分比跨数据硬比。'],
 ['人 PVAT，58／42','Tcf7hi 为 CD44+SELL+，差异上调 LEF1、TPT1、AIF1；另有 GZMK+ 与 PRF1+ Tcf7lo。','C7 的人源参照支持更强，但组织背景不同，不能称完全复现。'],
 ['功能边界，68／52','作者明确承认干细胞样亚群功能验证不足，提出进一步细胞或过继转移实验。','沿用作者命名不等于已证明自我更新或分化潜能。']])
para('论文没有提供可直接套用的 RNA 阳性、高低表达数值门槛。其四基因干性相关 UCell 集合为 Tcf7/Sell/Il7r/Ccr7（PDF 32–33），LEF1 是补充证据而非该四基因集成员。小鼠“比 Naive 更高”的比较，也不能由我们“比所有其余簇更高”的统计直接替代。')
title('二、支持与不支持的 marker 放在一起')
table(['证据方面','C7','C9','判断'],[
 ['TCF7/LEF1/CCR7/SELL/IL7R','五者均通过既有正向一致性描述筛选。','仅 SELL、IL7R 通过；前三者未通过。','核心记忆/归巢程序支持 C7。'],
 ['CD44 与 NKG7','CD44 检出 67.7%、NKG7 39.1%；二者相对其余簇更低。','CD44 检出 68.4%、NKG7 82.8%；对 C7 表达更强。','C9 的效应一面更明显；C7 不能简单等同论文小鼠混合效应型。CD44 检出率相近，差别主要在表达量，不能写成 C7 阴性。'],
 ['GZMK/NKG7/PRF1/CCL5','相对 C9 更低。','相对 C7 更高；GZMK 检出 96.3%、CCL5 99.5%。','C9 也可能偏效应过渡状态。效应越强不等于干性越强；论文 Tcf7lo 本来就有更强细胞毒程序。'],
 ['人 PVAT：LEF1/TPT1/AIF1','三者均有稳定正向差异；对 C9 也均通过既有描述筛选。','三者均未显示对其余簇稳定正向富集。','补强 C7 与论文人源结果的相似性；TPT1/AIF1 不专一，不能单独定义 T 细胞干性。'],
 ['小鼠额外活化/受体程序','XCL1、CD7 等未构成可确认的完整对应。','XCL1 高于 C7 的方向一致性不足；CD7 差异很小。','不能凭这部分证明哪一簇就是论文小鼠目标群；下表完整列出选定可比基因。']])
para('下表均来自已完成分析。检出率按该簇所有细胞中原始 RNA count>0 计；不用于改注释。Δ为每个合格 sample_batch 内汇总原始 RNA 后，log2(CPM+1)差值的批次中位数。C7、C9 对其余簇分别有 21、15 个合格批次；C7−C9 直接比较有 15 个共同批次。正向 n/N 为对其余簇差值>0 的批次数；它不是独立供体数或显著性检验。')
def marker_rows(gs):
    rows=[]
    for g in gs:
        r=merged.set_index('gene').loc[g]
        rows.append([g,f'{r.pct_target_C7:.1%} / {r.pct_target_C9:.1%}',f'{r.median_log2CPM_difference_C7:+.2f} / {r.median_log2CPM_difference_C9:+.2f}',f'{round(r.positive_fraction_C7*r.matched_batches_C7)}/{int(r.matched_batches_C7)} / {round(r.positive_fraction_C9*r.matched_batches_C9)}/{int(r.matched_batches_C9)}',f'{r.median_delta_log2CPM:+.2f}',f'{r.same_direction_fraction:.0%}',('通过' if r.descriptive_filter_pass else '未通过')])
    return rows
headers=['基因','检出率 C7 / C9','对其余簇 Δ：C7 / C9','正向批次：C7 / C9','直接 C7−C9 Δ','直接比较方向一致率','直接比较描述筛选']
table(headers,marker_rows(core))
para('既有描述筛选条件：两边各≥10细胞的共同批次≥3，绝对中位差≥0.5，方向一致率≥75%，至少一边检出率≥10%。对其余簇的正向支持要求中位差≥0.5、正向比例≥75%及检出率≥10%。这些是既有分析的描述筛选，不是罗论文标准，不是 p 值/FDR，也不是干细胞样身份门槛。')
title('补充核对：小鼠论文提到的活化、受体与效应基因')
table(headers,marker_rows(extra))
para('补充基因依据 PDF 41/43 的文字选择，包含 XCL1/CD7、受体程序和 Tcf7lo 相关 CCL4/CXCR6；不按本次结果优劣挑选。Ctla2a、Klre1 未直接硬套成人源同名判据；原文 Il12rb 的命名不完整，未擅自指定受体亚基。未直接比对的部分仍属证据空缺。跨物种和比较对象的差别使“未通过”不能自动解释为排除目标身份。')
title('三、样本支持与跨 PC 稳定性')
s=sup.set_index('cluster'); b=stab.set_index('H30_cluster')
table(['指标','C7','C9'],[
 ['细胞数','1,108','377'],['至少含1个该簇细胞的 sample_batch','38','29'],['对其余簇可比较的合格批次','21','15'],['这些合格批次来自多少来源','1（GSE314596）','1（GSE314596）'],
 ['GSE314596 贡献',f'{s.loc["C7","dominant_source_fraction"]:.2%}',f'{s.loc["C9","dominant_source_fraction"]:.2%}'],['单个最大批次占比',f'{s.loc["C7","dominant_batch_fraction"]:.2%}',f'{s.loc["C9","dominant_batch_fraction"]:.2%}'],
 ['既有留一批次 marker 谱相关性中位数',f'{s.loc["C7","median_marker_profile_correlation"]:.3f}',f'{s.loc["C9","median_marker_profile_correlation"]:.3f}'],
 ['40 PC 最主要对应簇','C6；原 C7 保留 94.5%，该 C6 中原 C7 占 85.5%','C0；原 C9 进入比例 78.5%，该 C0 中原 C9 仅 8.2%'],
 ['50 PC 最主要对应簇','C6；原 C7 保留 95.4%，该 C6 中原 C7 占 88.5%','C1；原 C9 进入比例 77.2%，该 C1 中原 C9 仅 9.4%'],
 ['三版本共同对应细胞','1,026 / 1,108（92.6%）；双向对应可靠','262 / 377（69.5%）；进入较大混合簇，不能称独立身份稳定']])
table(['来源','C7 细胞 / 批次','C9 细胞 / 批次'],[[d]+[f'{int(z.cells.iloc[0])} / {int(z.sample_batches.iloc[0])}' if len(z:=source[(source.dataset==d)&(source.review_cluster==c)]) else '0 / 0' for c in ['C7','C9']] for d in sorted(ctx.dataset.unique())])
para('C7 在内部重复性上优于 C9，但两者关键证据都集中于一个来源。GSE314596 的供体身份仍未解析、疾病分组为 UNKNOWN，因此 21 或 15 个 sample_batch 不等于 21 或 15 名独立患者；多个来源里检出少量细胞也不等于多队列验证。各 PC 分支使用同一批细胞，是参数稳健性检查，不能当独立样本复现。')
title('四、还缺什么，才能把候选变成更确定的注释？')
table(['优先级','缺少的证据','能够解决的问题；当前状态'],[
 ['1：区分 Naive 与目标状态','在同一细胞/亚群内核对 TCF7/LEF1/CCR7/SELL/IL7R 与 CD44/NKG7 等联合程序，并结合独立 Naive/记忆参照和原始谱系、污染/双细胞证据。','避免把群平均混合当细胞共表达；C7 仍可能含 Naive/Tcm 相关细胞。当前没有新设单基因门或拆分 C7/C9。'],
 ['2：严格映射到罗论文','取得作者目标群、Naive 与效应群的表达矩阵/细胞标签及明确判据，区分小鼠、颈动脉、PVAT，进行适当的人源参考比对。','图和文字只能支持相似性，不能证明完全相同；源码有帮助，但不能代替参考标签和验证。'],
 ['3：独立样本复现','明确 sample_batch 到供体的对应，核对疾病/组织身份，在独立供体及来源验证相同多基因程序。','解决单一来源主导与伪重复；当前证据不能证明跨患者/跨疾病普遍存在。'],
 ['4：若要确认功能干性','多参数蛋白层面核对 T 细胞、记忆/归巢与效应表型，并进一步检验持续增殖、自我更新与分化能力。','RNA 相似性不等于功能；罗论文自己也承认功能验证不足。此项为后续计划，未运行。']])
title('五、保留什么称呼最稳妥')
para('独立预览建议：C7＝“TCF7-high 记忆/归巢相关群；干细胞样候选，Naive/Tcm 未分辨”；C9＝“SELL/IL7R 伴 GZMK/NKG7 的记忆—效应边界群，待定”。这是便于讨论的临时说明，不新增正式细胞类型；不把 C9 并入 C7，也不据此删选 C7 内细胞。C7 的候选优先级较高，但“哪个已经确定是罗论文那群”的答案仍是：目前两者都没有确定。')
para('已验证：本文复用的数值、样本构成、跨PC对应和论文页码内容。待验证：与罗目标群的精确对应、Naive/Tcm 区分、独立供体复现和功能干性。计划：上列缺口的有针对性验证；本次未执行。')
para('建议下一步进行什么：优先核对 C7 内记忆与效应程序是否在同一批细胞中共现，并把 C9 作为边界对照，同时补齐供体身份；暂不按单基因重划细胞。')
title('可追溯材料')
links=[('原始罗论文 PDF（87页）',ROOT/'references/403007220014_罗仁飞_学位论文.pdf'),('此前主要状态与细分注释独立预览',ROOT/'reports/罗论文主要状态与细分注释预览_20261023_v1/00_主要状态与细分注释预览.html')]+[(p.name,p) for p in OUT.glob('*.csv')]
import os
for name,p in links:
    rel=os.path.relpath(p,REPORT).replace('\\','/')
    md.append(f'- [{name}]({rel})')
    ht.append(f'<p><a href="{html.escape(rel,quote=True)}">{html.escape(name)}</a></p>')
(REPORT/'C7_C9_证据对照与判断.md').write_text('\n\n'.join(md)+'\n',encoding='utf-8')
css='body{max-width:1280px;margin:40px auto;padding:0 28px;font:16px/1.8 "Microsoft YaHei",sans-serif;color:#26343b;background:#fbfcfa}h1{font-size:30px;color:#174e61}h2{font-size:23px;margin-top:34px;color:#174e61}table{border-collapse:collapse;width:100%;font-size:14px;background:white}th,td{border:1px solid #d8e2e3;padding:10px;text-align:left;vertical-align:top}th{background:#eaf2f1}tr:nth-child(even){background:#f7fafa}.scroll{overflow:auto}a{color:#176a8a}p{line-height:1.9}'
(REPORT/'00_C7与C9证据对照.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>C7与C9：罗论文定义对照</title><style>'+css+'</style><body>'+''.join(ht)+'</body></html>',encoding='utf-8')
assert all(sha(ROOT/x['path'])==x['sha256'] for x in manifest)
assert all(p.exists() for _,p in links)
for _,r in merged.iterrows():
    assert abs(r.pct_target_C7-r.pct_a)<1e-10 and abs(r.pct_target_C9-r.pct_b)<1e-10
assert source.groupby('review_cluster').cells.sum().to_dict()=={'C7':1108,'C9':377}
assert sample.groupby('review_cluster').size().to_dict()=={'C7':38,'C9':29}
assert merged.set_index('gene').loc[['LEF1','TPT1','AIF1'],'positive_consistent_C7'].all()
assert not merged.set_index('gene').loc[['LEF1','TPT1','AIF1'],'positive_consistent_C9'].any()
(RUN/'completion_receipt.json').write_text(json.dumps(dict(status='PASS',selected_genes=len(genes),source_count_totals_checked=True,detection_proportions_crosschecked=True,links_checked=len(links),input_hashes_unchanged=len(manifest),formal_annotation_changed=False,new_differential_tests=False,new_annotation_gate=False,new_clustering=False,project_status_files_unchanged=True),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(status='PASS',report=str(REPORT),genes=len(genes),preserved_inputs=len(manifest)),ensure_ascii=False))
