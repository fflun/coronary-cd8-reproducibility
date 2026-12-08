from pathlib import Path
import json,hashlib,html,os,sys
import pandas as pd
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_HUMAN_DEFINITION_v1/run01';T=R/'results/tables/LUO_HUMAN_DEFINITION_v1';D=R/'reports/罗论文人源定义独立预览_20261109_v1'
for p in [O,T,D]:p.mkdir(parents=True,exist_ok=True)
assert not (O/'done.json').exists(),'completed preview must not be overwritten'
src=R/'results/tables/LUO_SINGLE_COHORT_v1'; prior=R/'results/LUO_SINGLE_COHORT_v1/run01'
files=[src/'patient_marker_evidence.csv',src/'sample_marker_evidence.csv',src/'cluster_sample_patient_QC.csv',prior/'config.json',prior/'delivery_check.json']+[R/'reports/罗论文marker来源核查_20261109_v1/evidence'/n for n in ['PDF_48.txt','PDF_49.txt','PDF_58.txt']]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
before={str(p.relative_to(R)):sha(p) for p in files}
assert json.loads((prior/'delivery_check.json').read_text(encoding='utf-8'))['status']=='COMPLETE'
(O/'preflight.json').write_text(json.dumps(dict(status='PASS',scope='existing validated CSV evidence only; no scientific fit',python=sys.version,pandas=pd.__version__,real_RDS_read=False),indent=2))
defs=[
 ['人冠脉3.12','主要组织参照','GZMK GZMB','主要为效应表型，未见明显TCF7记忆群','PDF49/51（印刷33/35）','此处是作者观察结果，不是必须排除TCF7群的门'],
 ['人颈动脉3.11','独立记忆状态参照','TCF7 CCR7 SELL CD44','TCF7较高并具记忆相关程序；其余群NKG7/GZMK/CCL5相关','PDF48–50（印刷32–34）','CD8A相关亚群重聚类；精确选入门未交代，35.7%不是通用阈值'],
 ['人颈动脉3.11','独立效应状态参照','NKG7 GZMK CCL5 CD44 SELL CCR7','作者描述CD44+SELL−CCR7−及细胞毒相关程序','PDF49（印刷33）','不把RNA未检出直接当蛋白阴性'],
 ['人PVAT3.18','独立状态参照','TCF7 CD44 SELL GZMK PRF1','TCF7hi CD44+SELL+；GZMK+TCF7lo；PRF1+TCF7lo','PDF58–59（印刷42–43）','组织不同；五计算簇到三状态，具体映射未提供'],
 ['人PVAT3.18','差异基因辅助证据','LEF1 TPT1 AIF1','TCF7hi群相对上调的辅助证据','PDF58（印刷42）','不是单独或任意组合即可认证身份的规则']]
df=pd.DataFrame(defs,columns=['论文部分','用途','基因','定义或观察','定位','限制']);df.to_csv(T/'human_definitions.csv',index=False,encoding='utf-8-sig')
genes=list(dict.fromkeys(' '.join(df['基因']).split()))
for unit in ['patient','sample']:
 z=pd.read_csv(src/(unit+'_marker_evidence.csv'));z=z[(z.layer=='CD8')&(z.arm=='human')&z.gene.isin(genes)].copy();z['current_cluster']='GSE198750_H'+z.cluster.astype(str);z['source_dataset']='GSE198750';z['analysis_version']='LUO_SINGLE_COHORT_v1_H30';z['interpretation']='existing descriptive evidence; not author thresholds'
 z.to_csv(T/(unit+'_human_marker_evidence.csv'),index=False,encoding='utf-8-sig')
p=pd.read_csv(T/'patient_human_marker_evidence.csv');q=p[p.gene.isin(['TCF7','CCR7','SELL','CD44','GZMK','GZMB','PRF1'])].copy();q['pct_detected_percent']=100*q.pct_detected
wide=q.pivot(index='current_cluster',columns='gene',values='pct_detected_percent').reset_index();wide.to_csv(T/'human_core_detection_percent.csv',index=False,encoding='utf-8-sig')
reviews=[
 ['H0/H1','GZMK相关效应程序与3.12相容','GZMK检出71.0%/84.2%，另有NKG7/CCL5表达；三患者内GZMK富集','不因此断言是两个稳定状态，也不硬改为作者簇号'],
 ['H2/H4','GZMK相关证据，细分暂不定','GZMK检出75.7%/87.3%；H2仅2患者满足既有组内比较细胞数','H2支持覆盖受限；H4相对效应并非所有判据都满足'],
 ['H5','GZMB/PRF1细胞毒程序与3.12相容','GZMB88.9%、PRF1/NKG7高，三患者内方向一致','T/NK共有程序；不只靠这些基因认证谱系纯度'],
 ['H3','暂不能认定人源TCF7hi群','有LEF1相关证据，但TCF7仅6.8%、CCR7约6.3%、SELL约1.3%检出','尚不能同时满足3.11或3.18所述整体程序；不能直接改名naïve'],
 ['H6/H7','人源上述三组状态定义不足以单独命名','可保留计算簇，另见项目增殖或竞争谱系证据','项目补充证据不得冒称罗论文的人源状态定义']]
rv=pd.DataFrame(reviews,columns=['当前H30簇','人源定义复核','支持与限制','处理边界']);rv.to_csv(T/'human_annotation_review_PREVIEW.csv',index=False,encoding='utf-8-sig')
text='''# 可以按人源论文分析，但要区分可执行内容和未写清内容

本次已把已完成的GSE198750 H30结果单独按人源部分复核。这里只有人源状态定义，没有用小鼠naïve/Tcf7hi标准给人细胞命名。当前为独立证据预览，不改变细胞入口、计算簇、坐标或正式注释，不重复运行已完成且参数相同的上游。

## 可直接使用的部分

人源正文明确支持按相关谱系识别并提取细胞、在指定层级重聚类、用对应组织的多marker解释状态。图3.11明确说提取表达CD8A的细胞亚群重聚类；图3.18明确说先识别T/NK，再提取CD8重聚类，最后把五个计算簇归纳成三种状态。冠脉3.12对我们组织最接近，作为主要参照；3.11和3.18分别用于附加状态对照，不合成统一分类器。

marker用于选择生物学入口及注释；论文没有说只拿这些marker构建PCA/UMAP。不能为了“按marker跑”强制把其余基因删除。论文的9簇、5簇和TCF7检出35.7%是其数据结果，不作为我们要调到的目标或通用阈值。

## 当前仍需适配的部分

人源精确CD8入口、RNA阳性判据、逐层实际HVG/PCA/Harmony/聚类及UMAP参数、版本和最终簇到状态映射不完整。现有H30已经完成上游，缺失参数沿用已批准记录，只能称“按人源论文定义的方法适配”。作者小鼠代码参数不作为本预览的人源方法依据。

人源章节未给出完整的naïve与TCF7hi自动判别规则，因而这里保留未定，不借用小鼠Cd44阴性门来填补。若下一步改变CD8入口，必须先列出具体条码及多marker证据；不能把“CD8A>0逐细胞筛选”冒充论文的“CD8A相关亚群提取”。

## 这次复核得到什么

主要支持GZMK及GZMB/PRF1相关效应程序；没有充分证据将某簇认定为人源TCF7hi或Tpex。H3的LEF1相关信号并不补足TCF7/CCR7/SELL的整体证据。论文人冠脉部分本来就主要报告效应状态，故本队列结果在这一层面相容，但不能据此证明完整复现或数据质量正常。

复用的是现有6981 T/NK及2281 CD8的独立H30上游结果；本页不会把“改用人源定义解释”说成新运行了一轮聚类，也不会承诺UMAP因此出现更多空隙。主数据所有来源的正式注释未改。

已验证：原PDF人源段落、当前参数和完成回执、H30人源marker证据表。待验证：作者最终人源入口和注释代码、缺失参数、细胞功能身份。下一步建议：先对照本预览确认对应的论文分析部分；补齐作者入口及映射后，再决定是否需要改变筛选或重算。
'''
(D/'人源定义与执行边界.md').write_text(text,encoding='utf-8')
def rel(path):return Path(os.path.relpath(path,D)).as_posix()
body='<html lang="zh-CN"><meta charset="utf-8"><title>罗论文人源定义独立预览</title><style>body{max-width:1250px;margin:30px auto;padding:20px;font:16px/1.75 Microsoft YaHei;color:#183444}table{border-collapse:collapse;width:100%;font-size:13px}th,td{border:1px solid #d5dfe5;padding:8px;text-align:left}h1,h2{color:#146080}p{white-space:pre-wrap}</style><h1>罗论文人源定义：独立复核预览</h1><p>2026-11-09 · GSE198750 · 2281 CD8 · 5捕获样本/3患者 · LUO_SINGLE_COHORT_v1 H30 · 原始RNA检出与患者内描述证据</p>'
for b in text.split('\n\n'):
 if b.startswith('# '):continue
 body+=('<h2>'+html.escape(b[3:])+'</h2>') if b.startswith('## ') else '<p>'+html.escape(b)+'</p>'
for title,tab in [('人源原文定义',df),('当前簇复核（不作正式改名）',rv),('核心marker RNA检出率（%）',wide)]:body+='<h2>'+title+'</h2>'+tab.to_html(index=False,border=0,float_format=lambda v:f'{v:.2f}')
body+='<h2>完整依据</h2><ul>'
for f in [*T.glob('*.csv'),D/'人源定义与执行边界.md',R/'reports/单队列论文方法对照_20261109_v1/00_单队列对照.html',R/'references/403007220014_罗仁飞_学位论文.pdf']:
 body+='<li><a href="'+html.escape(rel(f))+'">'+html.escape(f.name)+'</a></li>'
body+='</ul></html>';(D/'00_人源定义预览.html').write_text(body,encoding='utf-8')
assert before=={str(p.relative_to(R)):sha(p) for p in files}
(O/'input_manifest.json').write_text(json.dumps(before,ensure_ascii=False,indent=2),encoding='utf-8')
(O/'done.json').write_text(json.dumps(dict(status='READ_ONLY_PREVIEW_COMPLETE',human_genes=len(genes),source='original human paper sections only; no mouse state criteria',new_fit=False,new_cell_gate=False,formal_annotation_changed=False,old_inputs_unchanged=True),ensure_ascii=False,indent=2),encoding='utf-8')
print('Human-only definition review complete; no new fitting or entry changes')
