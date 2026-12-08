from pathlib import Path
import json,hashlib,html,re
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_CD8_ENTRY_PREVIEW_v1/run01';TAB=ROOT/'results/tables/LUO_CD8_ENTRY_PREVIEW_v1';REP=ROOT/'reports/CD8入口逐细胞方案_20261107_v1';FIG=ROOT/'results/figures/LUO_CD8_ENTRY_PREVIEW_v1';FIG.mkdir(parents=True,exist_ok=True)
D=ROOT/'results/LUO_TNK_PARENT_v1/run01/collected_final';r=json.loads((RUN/'receipt.json').read_text(encoding='utf-8'));x=pd.read_csv(TAB/'all55719_cell_review.csv.gz',low_memory=False).set_index('barcode');six=x[x.proposed_add_priority].copy();rna=pd.read_csv(D/'context_raw_panel.csv.gz').set_index('barcode');qc=pd.read_csv(D/'parent_QC_fields.csv.gz').set_index('barcode')
genes=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TCF7','LEF1','CCR7','SELL','CD44','TRDC','TRGC1','TRGC2','NKG7','GZMK','GZMB']
detail=six.join(rna[genes].add_prefix('RNA_')).join(qc[['scrublet_score','doublet_call','percent.mt']]);detail.to_csv(TAB/'six_priority_full_evidence.csv',encoding='utf-8-sig')
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False})
fig,axs=plt.subplots(1,2,figsize=(14,7))
for ax,arm in zip(axs,['human','mouse']):
 e=pd.read_csv(D/f'{arm}_embedding.csv.gz').set_index('barcode').loc[x.index];xy=e.iloc[:,-2:];ax.scatter(xy.iloc[:,0],xy.iloc[:,1],s=.5,c='#dce3e8',linewidths=0)
 for flag,col,label,size in [('previous_642','#da8945','既有642个暂排候选',3),('proposed_add_priority','#b81c48','6个新增优先候选',35)]:
  z=xy[x[flag]];ax.scatter(z.iloc[:,0],z.iloc[:,1],s=size,c=col,linewidths=.3,edgecolors='white' if size>5 else 'none',label=label)
 ax.set_aspect('equal',adjustable='datalim');ax.set_title(('H 人源文字适配' if arm=='human' else 'M 小鼠代码迁移')+'｜已有T＋NK坐标');ax.legend(fontsize=9);ax.set_xticks([]);ax.set_yticks([])
fig.text(.03,.015,'55,719细胞，既有5来源；仅定位候选，未重新计算UMAP，未移除背景细胞。候选全部来自GSE314596。2026-11-07 v1',fontsize=10);fig.tight_layout(rect=[0,.05,1,1]);fig.savefig(FIG/'01_候选在原TNK空间的位置.png',dpi=160);plt.close(fig)
refhit=int((x.old_entry.eq('KEEP')&x.relative_CD8_protein_review).sum());c7remove=int((x.H30.eq(7)&x.previous_642).sum())
note=f'''# CD8逐细胞入口：独立预览，未执行新名单

已验证：本轮仅使用已导出的55,719个T＋NK细胞表、RNA、ADT、原入口规则及样本参照。实际本地环境合成表预检通过后处理真实表；四组RNA marker命中数与旧49,783个T的既有证据逐细胞一致，全部输入哈希保全。未连接服务器、未改Seurat对象、未启动CD8聚类或UMAP。

已验证：此前“54个候选”实际上仅来自旧T簇5/12的重点审查，不是全部HOLD的漏选统计。本次把同一相对蛋白筛查扩展到55,719上下文：旧HOLD中813个命中，旧DROP中272个、原NK入口中59个、HOLD_MAIT中94个命中。这些都是复核信号，不是身份认证。该严格条件在原KEEP中仅命中{refhit}/16323（{refhit/16323:.1%}），未命中绝不能据此删除。主来源以外没有相同蛋白证据。

拟议规则：新增加入仅考虑旧HOLD，要求旧T marker至少2个、旧CD4/γδ/MAIT/髓系竞争门未触发、原candidate_exclude为FALSE；同sample_batch参照有效且方向一致，CD8蛋白≥CD8参照中位数、CD4蛋白≤该参照第75分位、CD3蛋白≥该参照第25分位；两个新TNK分支均位于上轮多marker支持的CD8/混合记忆/叠加状态上下文，且作者大类为TCells。簇集合和来源代码见JSON。这是拟议适配规则，不是罗论文原始入口，也不是已经批准的细胞定义。蛋白参照沿用既有RNA标签，不是独立金标准。

已验证：按上述拟议组合，6个细胞进入“新增优先候选”，来自GSE314596的5个sample_batch；其中4个来自旧54名单，包含原3个优先项，另2个来自旧IFN叠加群。只有2个在两版中均落入记忆归巢群，其余为应激/活化或IFN相关上下文；6个的TCF7 RNA counts均为0，不能称“找到了6个漏选干细胞样细胞”。这也不能证明它们不属于记忆CD8，单细胞未检出与细胞状态认证是两回事。

已验证：642个暂排候选完全复用已有敏感性名单，没有新增阈值；它们散布在多个新簇，不能整簇删除。其中含原C7的{c7remove}个细胞，不能为保住C7而例外放行，也不能宣称这642个均已确证为CD4。旧KEEP中CD8 RNA双未检出的细胞继续保留在比较基线，不因RNA零值直接排除。

三个可核对的版本：A为原16323；B为已有独立敏感性版本15681（原名单暂排642），该版本已有结果，不能重复包装成新分析；C为拟议15687（B加6个优先候选）。C相对A移出642、拟加入6；只保存带PREVIEW_ONLY的名单，所有approved_for_new_compute均为FALSE。推荐如获批准，只新增C的独立分析并复用A/B，固定已有H30计算参数，检验选择变化及marker/样本支持，不按UMAP空隙挑选参数。

待验证：807个命中相对蛋白条件但不满足新增组合的旧HOLD，272个旧DROP、59个原NK及94个HOLD_MAIT仍待定；不能把RNA冲突一律说成环境RNA，也不能把髓系/NK共用程序判成双细胞。原NK的完整旧排查panel未齐，缺失值保留未知。没有新TCR、环境RNA校正或全捕获库双细胞证据；6个也不是漏选总数。主来源之外的细胞不因缺ADT被排除。

对UMAP的帮助：得到明确可追踪的入口对照，可以分辨改名单带来的影响。新增6个仅占B的约0.038%，没有证据预期仅加这6个就能把主体拉成多个岛；既有B结果已显示暂排642也未普遍改善原边界。当前不能承诺新图更疏。下一步目标应是验证身份与状态差异是否更可靠。

待集中裁决：是否采用C的15687个细胞，按已验证H30参数运行独立CD8上游，复用A/B作为对照，并将其他未决细胞保留待定。该选择改变细胞定义，依据项目AGENTS.md“修复会改变细胞定义、科学阈值、核心方法……才提交统筹者裁决”及原任务第5条，需对具体名单确认后执行。普通技术处理已完成，不需要逐项再批准。
'''
(REP/'入口方案与证据.md').write_text(note,encoding='utf-8')
cols=['sample_batch','original_T_cluster','human_cluster','mouse_cluster','T_lineage_hits','CD8_hits','RNA_TCF7','RNA_LEF1','RNA_CCR7','CLR_CD3D.1','CLR_CD4.1','CLR_CD8A.1','scrublet_score']
page='<!doctype html><html lang="zh"><meta charset="utf-8"><title>CD8入口逐细胞方案</title><style>body{max-width:1200px;margin:30px auto;padding:20px;font:17px/1.8 system-ui;color:#243b4a;background:#f6f8fa}section{background:white;padding:24px;margin:20px 0;border-radius:12px}table{border-collapse:collapse;font-size:12px}td,th{padding:8px;border:1px solid #d6e0e6}img{width:100%}.scroll{overflow:auto}a{color:#1d698f}</style><h1>CD8逐细胞入口方案：先核对名单，再决定重跑</h1><p>2026-11-07 · 独立预览 · 无正式名单或注释变更</p>'
page+='<section><b>拟议新版本15,687细胞＝既有15,681基线＋6个优先复核候选。</b><p>6个不是漏选总数，也不等于6个干细胞样细胞。待定名单保留；本轮没有新UMAP。</p></section><section><img src="../../results/figures/LUO_CD8_ENTRY_PREVIEW_v1/01_候选在原TNK空间的位置.png"></section>'
page+='<section><h2>6个优先项的直接证据</h2><div class="scroll">'+detail[cols].round(3).to_html(index=False)+'</div><p>完整barcode与所有反对证据见逐细胞CSV；不同抗体不能用绝对值直接互相比门。Scrublet分数不是双细胞结论。</p></section>'
page+='<section>'+''.join('<p>'+html.escape(p)+'</p>' for p in note.split('\n\n'))+'</section><section><h2>证据表及版本名单</h2>'
for f in sorted(TAB.glob('*')):page+=f'<p><a href="../../results/tables/LUO_CD8_ENTRY_PREVIEW_v1/{f.name}">{f.name}</a></p>'
page+='<p><a href="候选规则_未批准.json">全部候选规则及限制</a> · <a href="../../AGENTS.md">项目科学裁决规则</a> · <a href="../罗论文父对象TNK双分支_20261105_v1/00_TNK证据入口.html">上一步T＋NK报告</a></p></section></html>'
(REP/'00_入口方案.html').write_text(page,encoding='utf-8')
links=re.findall(r'(?:href|src)="([^"]+)"',page);assert all((REP/p).exists() for p in links)
assert len(pd.read_csv(TAB/'C_proposed_expansion_PREVIEW_ONLY.csv'))==15687
assert pd.read_csv(TAB/'C_proposed_expansion_PREVIEW_ONLY.csv').approved_for_new_compute.eq(False).all()
for z in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):assert hashlib.sha256((ROOT/z['path']).read_bytes()).hexdigest()==z['sha256']
(RUN/'delivery_check.json').write_text(json.dumps({'status':'PASS','links':len(links),'old_inputs_unchanged':True,'new_compute':False,'new_formal_membership':False,'candidate_count':6},indent=2))
print('preview report complete; no scientific run started')
