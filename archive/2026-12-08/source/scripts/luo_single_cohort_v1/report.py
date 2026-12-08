from pathlib import Path
import json,html,os,hashlib,re
import pandas as pd
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_SINGLE_COHORT_v1/run01';E=O/'exports';T=R/'results/tables/LUO_SINGLE_COHORT_v1';F=R/'results/figures/LUO_SINGLE_COHORT_v1';D=R/'reports/单队列论文方法对照_20261109_v1'
s=json.loads((O/'assessment.json').read_text());cfg=json.loads((O/'config.json').read_text());contract=pd.read_csv(O/'marker_contract.csv');co=pd.read_csv(T/'cluster_sample_patient_QC.csv');pa=pd.read_csv(T/'patient_marker_evidence.csv');ne=pd.read_csv(T/'neighborhood_metrics.csv');bd=pd.read_csv(T/'fixed_old_boundary.csv');qc=pd.read_csv(T/'depth_association.csv')
def rel(p):return Path(os.path.relpath(p,D)).as_posix()
def link(p,label):return f'<a href="{html.escape(rel(p))}">{html.escape(label)}</a>'
def table(df):return df.to_html(index=False,border=0,float_format=lambda v:f'{v:.3f}')
def paragraphs(t):
 out=[]
 for block in t.strip().split('\n\n'):
  if block.startswith('# '):out.append('<h2>'+html.escape(block[2:])+'</h2>')
  elif block.startswith('## '):out.append('<h3>'+html.escape(block[3:])+'</h3>')
  else:out.append('<p>'+html.escape(block).replace('\n','<br>')+'</p>')
 return ''.join(out)
sources=[
 ['人冠脉3.12（主要组织参照）','GZMK、GZMB为主要效应状态；正文未报告明显TCF7记忆群','原PDF49、51／印刷33、35','当前包未找到对应完整人源脚本'],
 ['人颈动脉3.11（分开比较）','CCR7、SELL、CD44与较高TCF7；其他群NKG7/GZMK/CCL5','原PDF48–50／印刷32–34','缺精确CD8A亚群门、最终对象和注释映射'],
 ['人PVAT3.18（分开比较）','TCF7hi CD44+SELL+；GZMKhi、PRF1hi；LEF1/TPT1/AIF1差异证据','原PDF58–59／印刷42–43','缺五计算簇到三状态映射与最终脚本'],
 ['小鼠naïve参照','Sell/Ccr7/Tcf7/Il7r与Cd44阴性；Tcf7hi另含Cd44/Nkg7等','原PDF31、40／印刷15、24','不能以小鼠描述虚构人源RNA阳性门'],
 ['作者小鼠T/NK代码','3000HVG、Scale全基因、PCA50、Harmony、图25/k20/res1.2、UMAP15/.2/200','step2_recluster.R:27–37、149–150','有明确调用；样本门、历史默认、人工最终标签不完整']]
method=[
 ['输入','人冠脉GSE198750，6981 T+NK／2281固定CD8；5捕获样本／3患者','必要适配','非作者队列；继承QC及13777共有基因，非FASTQ/QC完整复现'],
 ['H分支','2000HVG→PCA/Harmony30；固定lambda1；图k20/res0.6；UMAP30/.3/500','必要适配','既有H30对照，不冒称人冠脉原代码'],
 ['M分支显式参数','3000HVG→Scale全基因→PCA/Harmony50→图25/k20/res1.2→UMAP15/.2/200','完全一致','仅限作者代码显式数值；不是完整流程一致'],
 ['M输入层及批次','人源sample_batch代替orig.ident；CD8层新增独立重算','必要适配','小鼠TNK算法迁移；作者小鼠CD8有沿用TNK坐标分析'],
 ['Harmony默认与软件','Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12；M自动lambda/max_iter10','作者未交代','本次实际值记录；不能认定作者历史默认相同'],
 ['随机种子','20260827；固定复现本次分析','必要适配','不是作者已证实的seed'],
 ['细胞入口与删除','继承获批名单；不套小鼠簇号、坐标窗口及删簇名单','明确不同','本轮控制入口以比较方法；不声称人源全部筛选复现'],
 ['marker分组','86基因；论文不同人源部分、naïve参照、项目补充分别列示','必要适配','不强制替换HVG，不新增细胞门或正式标签'],
 ['细胞层差异','FindAllMarkers(wilcox,only.pos=TRUE,logfc.threshold=.25,min.pct=.1)','完全一致','显式调用一致；当前Seurat5输出、默认及统计单位不等于历史环境'],
 ['样本／患者重复支持','既有log2(CPM+1)描述标准，另聚合到3患者','必要适配','补充稳健性诊断，不是作者统计或疾病检验'],
 ['最终人源注释映射','不声称TCF7高即stem-like/Tpex','尚未核实','需作者最终对象、marker表、每层barcode与映射']]
pd.DataFrame(method,columns=['环节','本次实际','状态','边界']).to_csv(T/'method_comparison.csv',index=False,encoding='utf-8-sig')
out='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>单队列论文方法对照</title><style>body{font:16px/1.75 "Microsoft YaHei",sans-serif;margin:30px auto;padding:0 24px;max-width:1400px;color:#182b39;background:#f8fafc}h1,h2,h3{color:#164b66}table{border-collapse:collapse;font-size:13px;width:100%;display:block;overflow:auto;background:white}td,th{padding:7px;border:1px solid #dae2e8;text-align:left}img{width:100%;background:white}section{margin:25px 0;padding:18px;background:white;border-radius:8px}a{color:#006d9c}.note{background:#fff4d8;padding:15px}</style><h1>GSE198750：两层、两种方法的独立对照</h1>'''
out+='<p>2026-11-09 · LUO_SINGLE_COHORT_v1/run01 · 6981 T+NK／2281固定CD8 · 5捕获样本、3患者 · 正式名单与注释未改。</p>'
out+='<p class="note">这是已核实参数的方法迁移及H30对照，不是作者原数据复现，也不是完整的人源原代码复刻。UMAP空隙不作验收标准。</p>'
out+='<section>'+paragraphs((D/'结果解释.md').read_text(encoding='utf-8'))+'</section>'
out+='<section><h2>人类marker有没有？</h2><p>有，已从原论文正文和图注定位。当前代码包没有找到对应三个人源部分的完整入口、重聚类及最终注释脚本；不能据此断定作者没有代码，也不能确定是漏发。</p>'+table(pd.DataFrame(sources,columns=['论文部分','人源或对应参照证据','原文位置','代码完整性']))+link(R/'references/403007220014_罗仁飞_学位论文.pdf','原论文PDF')+' · '+link(R/'reports/罗论文marker来源核查_20261109_v1/00_marker核查.html','逐基因来源核查')+'</section>'
out+='<section><h2>冻结marker合同</h2><p>同一基因可在不同论文部分出现；本表保持各部分独立。显示缺失：'+html.escape(', '.join(s['missing_panel']))+'。缺失不填零、不用于阴性判断。</p>'+table(contract)+link(T/'marker_contract.csv','下载分组marker表')+'</section>'
for p in sorted(F.glob('*.png')):out+='<section><h2>'+html.escape(p.stem)+'</h2><a href="'+rel(p)+'"><img src="'+rel(p)+'"></a>'+link(p.with_suffix('.pdf'),'PDF')+'</section>'
out+='<section><h2>方法差异与参数边界</h2>'+table(pd.DataFrame(method,columns=['环节','本次实际','状态','边界']))+link(D/'设计与参数.md','计算前固定设计')+' · '+link(O/'config.json','冻结配置')+' · '+link(O/'sample_identity.csv','GSM与patient映射')+'</section>'
out+='<section><h2>高维邻域与深度关联</h2><p>固定旧标签只用于可比性，不是生物学金标准；轮廓系数在固定随机2000细胞以内计算。不同新簇数的自评纯度不作为方法优劣依据。深度R²是前10个坐标的描述性线性关联，不证明因果。</p>'+table(ne)+table(qc)+'</section>'
out+='<section><h2>旧争议边界：相同条码、相同旧标签</h2><p>crossing为两群内部k20异群近邻比例，越高表示该固定边界越混合；每侧至少10细胞。少量细胞的结果需结合标记和采样解释。</p>'+table(bd[bd.unit=='ALL'])+link(T/'fixed_old_boundary.csv','包含逐样本与患者的完整边界表')+'</section>'
tnkb=pd.read_csv(T/'TNK_fixed_CD4_CD8_boundary.csv')
out+='<section><h2>T/NK父层的既有CD4/CD8边界</h2><p>仅追踪原有CD4_和CD8_亚型标签，不新增RNA筛选门，不把原标签当独立真值。</p>'+table(tnkb[tnkb.unit=='ALL'])+link(T/'TNK_fixed_CD4_CD8_boundary.csv','逐重复单位的父层边界')+' · '+link(T/'TNK_existing_CD8_context.csv','新簇与获批CD8入口的关系')+'</section>'
out+='<section><h2>每簇样本、患者与QC支持</h2>'+table(co)+'</section>'
out+='<section><h2>证据文件</h2><ul>'
for p in sorted(T.glob('*')):out+='<li>'+link(p,p.name)+'</li>'
for p in [O/'assessment.json',O/'input_manifest.json',E/'preflight.json',E/'extract_done.json',O/'repair_preflight01.json',E/'preflight_sessionInfo.txt']:out+='<li>'+link(p,p.name)+'</li>'
out+='</ul><p>细胞层Wilcoxon结果保存在独立exports目录各 *_wilcoxon.csv.gz；显著性不能当作患者层疾病效应。每个分支的 *_panel_by_sample.csv.gz 和 *_patient_panel_by_sample.csv.gz 保留所有重复单位的方向与细胞数。</p></section>'
out+='<section><h2>需向作者补要的具体材料</h2><p>人颈动脉3.11、人冠脉3.12、人PVAT3.18分别的最终Seurat对象或逐层barcode/样本映射、QC与双细胞实际执行日志、每层提取条件、最终marker表与簇到状态映射、运行版本和sessionInfo。特别需要3.11的CD8A亚群入口，以及3.18的五簇到三状态映射。现有小鼠代码不能补齐这些人源缺口。</p></section></html>'
(D/'00_单队列对照.html').write_text(out,encoding='utf-8')
links=re.findall(r'(?:href|src)="([^"]+)"',out);missing=[x for x in links if not (D/html.unescape(x)).exists()];assert not missing,missing
for z in json.loads((O/'input_manifest.json').read_text(encoding='utf-8')):assert hashlib.sha256((R/z['path']).read_bytes()).hexdigest()==z['sha256'],z['path']
for z in json.loads((R/'results/LUO_MARKER_PROVENANCE_v1/run01/input_manifest.json').read_text(encoding='utf-8')):
 if 'code_reading' in z['path'] or z['path'].endswith('.pdf'):assert hashlib.sha256((R/z['path']).read_bytes()).hexdigest()==z['sha256'],z['path']
for key in ['TNK_human','TNK_mouse','CD8_human','CD8_mouse']:
 z=json.loads((E/(key+'_done.json')).read_text());assert z['status']=='COMPLETE'
 assert json.loads((E/(key+'_exit.json')).read_text())['rc']==0
receipt=dict(status='COMPLETE',html_links=len(links),input_hashes_unchanged=True,scientific_runs=4,synthetic_preflight_pass=True,figures_PNG=len(list(F.glob('*.png'))),figures_PDF=len(list(F.glob('*.pdf'))),formal_changes=False,marker_verification_count=s['local_R_marker_checks'],visual_review='pending')
(O/'delivery_check.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt,indent=2))
