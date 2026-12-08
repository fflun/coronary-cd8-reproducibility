from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,shutil,html,sys,re
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_TNK_PARENT_v1/run01';D=RUN/sys.argv[1];DIAG=D/'diagnostics'
REP=ROOT/'reports/罗论文父对象TNK双分支_20261105_v1';TAB=ROOT/'results/tables/LUO_TNK_PARENT_v1';FIG=ROOT/'results/figures/LUO_TNK_PARENT_v1'
REP.mkdir(exist_ok=True);TAB.mkdir(parents=True,exist_ok=True)
md=pd.read_csv(D/'context_metadata.csv');assert len(md)==55719 and md.barcode.is_unique
ext=json.loads((D/'extract_done.json').read_text());pre=json.loads((D/'preflight.json').read_text());assert pre['status']=='PREFLIGHT_PASS'
assert json.loads((D/'evidence_finished.json').read_text())['status']=='EVIDENCE_COMPLETE'
for a in ['human','mouse']:
 rec=json.loads((D/f'{a}_done.json').read_text());assert rec['counts_hash']==ext['counts_hash'] and rec['cells']==55719
 em=pd.read_csv(D/f'{a}_embedding.csv.gz');assert em.barcode.equals(md.barcode) and np.isfinite(em.iloc[:,-2:].to_numpy()).all();assert em.new_cluster.nunique()==rec['clusters']
 for suffix in ['panel_markers.csv','top40.csv','panel_by_sample.csv.gz','HVG.csv','aggregate_units.csv']:shutil.copy2(D/f'{a}_{suffix}',TAB/f'{a}_{suffix}')
for f in DIAG.glob('*.csv*'):shutil.copy2(f,TAB/f.name)
for n in ['context_metadata.csv','parent_QC_fields.csv.gz','mixed_boundary_raw_panel.csv.gz','major_panel_support.csv','gene_universe.csv','protein_feature_availability.csv']:shutil.copy2(D/n,TAB/n)
ctx=md.groupby(['dataset','sample_batch','major_type_reviewed']).size().reset_index(name='n');ctx['route']='父对象T/NK→本轮上下文';ctx.loc[ctx.dataset.eq('GSE184073'),'route']='既有分选T→本轮上下文';ctx.to_csv(TAB/'parent_to_TNK_sample_flow.csv',index=False,encoding='utf-8-sig')
q=pd.read_csv(TAB/'cluster_identity_QC_support.csv');stats=pd.read_csv(TAB/'highdim_global.csv');fx=pd.read_csv(TAB/'fixed16323_parent_space_metrics.csv');cros=pd.read_csv(TAB/'cluster_crosswalk.csv')
foot='T/NK新簇采用H或M前缀。旧T簇、旧H30 CD8簇与新簇编号没有同号含义，以cell_crosswalk.csv.gz核对。所有样本单位均为sample_batch，不能当独立供体。'
cfg=json.loads((D/'config.json').read_text())
cfg['installed_effective_common']={'assay':'RNA','NormalizeData':{'method':'LogNormalize','scale.factor':10000},'HVG':{'method':'vst','loess.span':.3,'clip.max':'auto'},'ScaleData':{'do.center':True,'do.scale':True,'scale.max':10,'regressors':None},'RunPCA':{'approx':True,'weight.by.var':True,'seed.use':20260827},'Harmony':{'group.by.vars':'sample_batch','theta':2,'sigma':.1,'nclust':100,'early_stop':True,'ncores':4,'options':{'alpha':.2,'tau':0,'block.size':.05,'max.iter.cluster':4,'epsilon.cluster':.001,'epsilon.harmony':.01,'batch.prop.cutoff':1e-5}},'FindNeighbors':{'k.param':20,'nn.method':'annoy','n.trees':50,'annoy.metric':'euclidean','prune.SNN':1/15,'l2.norm':False,'nn.eps':0},'FindClusters':{'algorithm':1,'modularity.fxn':1,'n.start':10,'n.iter':10,'group.singletons':True,'random.seed':20260827},'RunUMAP':{'implementation':'umap-learn0.5.12','metric':'cosine','n.components':2,'learning.rate':1,'spread':1,'set.op.mix.ratio':1,'local.connectivity':1,'repulsion.strength':1,'negative.sample.rate':5,'a':None,'b':None,'seed.use':20260827}}
cfg['human']['Harmony_project.dim']=False;cfg['mouse']['Harmony_project.dim']=True
cfg['parameter_evidence']={'explicit_calls':'collected_final/pipeline.R','current_defaults':'collected_final/preflight01/installed_interfaces.txt and additional_installed_defaults.txt','version_receipt':'collected_final/preflight01/preflight_sessionInfo.txt','provenance':'H缺失参数为已批准适配；M未指定参数为当前环境默认，不是作者历史默认；完整分项依据见第一阶段方法差异表。'}
(REP/'实际参数.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
note=(Path(__file__).with_name('interpretation.md')).read_text(encoding='utf-8')
(REP/'结论与待裁决入口.md').write_text(note,encoding='utf-8')
style='body{max-width:1450px;margin:auto;padding:30px;font:17px/1.7 system-ui,"Microsoft YaHei";color:#263c4d;background:#f4f7fa}section{background:white;border-radius:12px;padding:25px;margin:22px 0}h1,h2{line-height:1.35}img{width:100%}.grid{display:grid;grid-template-columns:repeat(3,1fr);gap:15px}.scroll{overflow:auto}table{border-collapse:collapse;font-size:13px}td,th{padding:8px;border:1px solid #d2dce5;text-align:left;vertical-align:top}th{background:#e9f1f7}a{color:#24688f}.callout{padding:20px;background:#e4f2ed;border-left:5px solid #398569}.warning{background:#fff1da;padding:18px}pre{white-space:pre-wrap}@media(max-width:900px){.grid{grid-template-columns:1fr}}'
def paras(x):return ''.join('<p>'+html.escape(v)+'</p>' for v in x.split('\n\n') if v.strip())
page=f'<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>父对象T＋NK双分支证据</title><style>{style}</style><h1>从父对象重跑T＋NK：两条方法分支的证据</h1><p>2026-11-05 · LUO_TNK_PARENT_v1/run01 · 五个既有队列 · {md.sample_batch.nunique()}个sample_batch</p><div class="callout">本轮授权范围已完成：从全组织父对象建立55,719个T＋NK细胞，完成两条独立上游与UMAP分支、RNA/蛋白及样本证据。停止于新CD8入口裁决前。</div><p>{foot}</p>'
page+='<section><h2>结论与入口建议</h2><p>全组织大类及NK相关区域有分区，紧密主要在T细胞内部。原C1/C3的独立细分稳定性不足；原C7的记忆归巢信号和CD8蛋白支持仍在，但新的TCF7高大簇同时包含CD4，不能整簇选入CD8。</p><p>本轮Harmony没有普遍削弱CD4/CD8或原C7/C9边界。深度、来源和入口的贡献仍未排除，不能将紧密程度完全归为生物连续性。</p><p><a href="结论与待裁决入口.md">完整结论与下一步建议</a> · <a href="../../results/tables/LUO_TNK_PARENT_v1/candidate_cluster_review.csv">39簇候选入口表（未实施）</a></p><details><summary>展开全部证据、限制与后续裁决</summary>'+paras(note)+'</details></section>'
page+='<section><h2>入口与参数</h2><p>262,773全组织父对象→48,460 T＋5,936 NK，加既有分选T 1,323＝55,719。旧48,460 T的原始计数与冻结T对象逐项相同。两分支的细胞、counts及13,777共同基因完全相同。</p><p>继承现有QC，无新增删细胞或坐标过滤。基因空间沿用全组织与既有分选T共同可测基因；TRAV1-2、DCN、LUM未进入该共同空间，不能把缺失当作阴性。</p><div class="scroll">'+pd.DataFrame([dict(分支='H 人源文字适配',HVG=2000,PCA=30,Harmony='30维, λ1,max_iter20',图维数=30,分辨率=.6,UMAP='n30/min_dist0.3/500轮'),dict(分支='M 小鼠TNK代码迁移',HVG=3000,PCA=50,Harmony='50维, 自动λ,max_iter10',图维数=25,分辨率=1.2,UMAP='n15/min_dist0.2/200轮')]).to_html(index=False)+'</div><p>均为LogNormalize 10000、vst、sample_batch Harmony、k20图、Louvain、umap-learn cosine、seed20260827。H仅缩放HVG，M缩放全部共同基因。当前R4.5.3/Seurat5.6.0/Harmony2.0.5/umap-learn0.5.12；不是作者历史默认。</p><a href="实际参数.json">完整参数与资源</a></section>'
captions={'01_父级到TNK两分支.png':'逐层定位：大类与旧T坐标复用，两个T/NK分支独立从counts重算。当前大类标签与上一阶段指出的旧图版本差异已区分。','02_相同入口与来源着色.png':'相同细胞和相同入口着色，观察NK和来源对空间的贡献。','03_RNA身份与记忆效应.png':'同一RNA表达，在两套新空间上定位CD4/CD8、记忆、效应及先天样边界。','04_蛋白支持与CD4_CD8边界.png':'45,820个主来源细胞获得ADT精确匹配；其他来源灰色表示缺证据。','05_多marker样本内支持.png':'先聚合样本内raw counts，再计算簇对其余T/NK差异。黑圈为预定描述标准，不是供体显著性。','06_旧CD8边界在TNK新空间.png':'追踪原C1/C3、C2/C5、C7/C9；未把新簇编号套成旧编号，也未建立新CD8名单。','07_来源集中与蛋白分布.png':'单来源/单批次集中与CD4/CD8蛋白分布。某抗体CLR高于另一抗体不构成身份门。'}
captions['08_各来源代表样本.png']='按细胞数预定的8个代表sample_batch；共享全局TNK坐标和簇颜色，不是逐样本重算。54批次有流转表，其中44个至少30细胞的批次有高维样本内部指标。'
captions['09_记忆群CD4_CD8蛋白.png']='新的记忆群含多种基础身份。原C7与其余成员在CD4/CD8蛋白空间的对照，没有设定新阈值；不能将整个TCF7高簇选入CD8。'
for n,c in captions.items():page+=f'<section><h2>{n[3:-4]}</h2><p>{c}</p><a href="../../results/figures/LUO_TNK_PARENT_v1/{n}"><img src="../../results/figures/LUO_TNK_PARENT_v1/{n}"></a></section>'
page+='<section><h2>同层级论文原图对照</h2><p>主组织对照是冠脉图3.12，原文称T亚群，其精确入口及参数未交代。小鼠代码对应不同物种，作为独立方法迁移；3.18为PVAT的另一条CD8重聚类流程。</p><div class="grid">'
for label,n in [('小鼠TNK图3.3：PDF40/印刷24','40'),('人冠脉图3.12：PDF51/印刷35','51'),('PVAT图3.18：PDF59/印刷43','59')]:page+=f'<div>{label}<a href="../罗论文逐层方法核对_20261105_v1/evidence/PDF_{n}.png"><img src="../罗论文逐层方法核对_20261105_v1/evidence/PDF_{n}.png"></a></div>'
page+='</div><p><a href="../罗论文逐层方法核对_20261105_v1/00_逐层核对入口.html">37项论文—代码—现有方法对照及原文证据</a> · <a href="../作者代码参数独立重跑_20261025_v1/00_新旧UMAP对照.html">原固定16,323 CD8的作者参数对照</a></p></section>'
page+='<section><h2>高维证据</h2><p>精确欧氏k20，不从UMAP图上测距离。新标签来自各自Harmony图，因此自身簇内近邻高不能单独证明更正确。PCA→Harmony与固定旧标签、来源和样本证据并列解释。</p><div class="scroll">'+stats.round(4).to_html(index=False)+'</div><h3>相同16,323旧CD8细胞在父空间中的邻域</h3><p>仅限定近邻候选范围为旧固定名单，仍使用从55,719上下文学得的表示；不是新CD8独立上游。</p>'+fx.round(4).to_html(index=False)+'</section>'
page+='<section><h2>新簇逐项证据与候选入口</h2><p>候选入口表是待裁决建议。不能整簇自动恢复旧HOLD或删除原KEEP。</p>'
proposal=TAB/'candidate_cluster_review.csv'
if proposal.exists():page+='<div class="scroll">'+pd.read_csv(proposal).to_html(index=False)+'</div>'
page+='<details><summary>展开新簇人数、样本来源、RNA与旧入口对应</summary><div class="scroll">'+q.round(3).to_html(index=False)+'</div></details></section>'
page+='<section><h2>全部表格</h2>'
for f in sorted(TAB.glob('*')):page+=f'<p><a href="../../results/tables/LUO_TNK_PARENT_v1/{f.name}">{f.name}</a></p>'
page+='</section><section><h2>复现声明与检查</h2><p>本轮为人源文字方法适配及小鼠TNK代码向人源数据迁移。没有作者原数据复现，也没有声称图3.12完整原流程复刻。全组织仅核查和复用，没有重跑一个未经报告的大类算法。新CD8入口及第三层独立重跑尚待后续裁决。</p><p>600合成细胞完成完整预检，实际父对象4个文件前后SHA相同，两分支counts哈希相同。新增高维诊断先通过90个合成细胞精确近邻与穷举距离对照。ADT原始CLR重构误差已核验，所有导出按SHA回收。大对象均保留远端独立run01。</p><p>首次上阶段环境加载缺R_LIBS_USER的问题已修复；本轮未升级共享环境。细胞、样本、marker和UMAP均是描述性证据，没有患者层疾病DE或功能认证。</p></section></html>'
receipts=['preflight.json','preflight01/preflight_sessionInfo.txt','preflight01/installed_interfaces.txt','additional_installed_defaults.txt','extract_done.json','human_done.json','mouse_done.json','diagnostic_preflight.json','adt_done.json','evidence_finished.json']
links_section='<section><h2>可复核运行回执</h2>'+''.join(f'<p><a href="../../results/LUO_TNK_PARENT_v1/run01/collected_final/{n}">{n}</a></p>' for n in receipts)+'</section>'
page=page.replace('</html>',links_section+'</html>')
(REP/'00_TNK证据入口.html').write_text(page,encoding='utf-8')
links=re.findall(r'(?:src|href)="([^"]+)"',page);bad=[x for x in links if not (REP/x).exists()];assert not bad,bad
oldman=json.loads((ROOT/'results/LUO_LAYER_AUDIT_v1/run01/input_manifest.json').read_text(encoding='utf-8'));preserved=all(hashlib.sha256((ROOT/x['path']).read_bytes()).hexdigest()==x['sha256'] for x in oldman);assert preserved
qa=dict(status='DELIVERY_NUMERICAL_LINK_CHECK_PASS',cells=55719,samples=int(md.sample_batch.nunique()),links=len(links),missing_links=bad,old_inputs_preserved=preserved,formal_entry_changed=False,new_CD8_gate=False,parent_hashes=ext['parent_hashes'],count_hash=ext['counts_hash'])
(RUN/'delivery_check.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps(qa,ensure_ascii=False))
