from pathlib import Path
import pandas as pd,json,os,hashlib
from html.parser import HTMLParser
root=Path(__file__).resolve().parents[2];task='LUO_HVG_LAMBDA_v1'
t=root/'results/tables'/task;f=root/'results/figures'/task;run=root/'results'/task/'run01'
out=root/'reports/HVG来源平衡与Harmony自动lambda_20261104_v1';out.mkdir(exist_ok=True)
def href(file):return Path(os.path.relpath(file,out)).as_posix()
def link(file,label):return f'<a href="{href(file)}">{label}</a>'
def show(d):return d.to_html(index=False,float_format=lambda x:f'{x:.3f}',border=0)
arms={'baseline':'原版（全局 HVG，固定 λ）','balanced':'按来源平衡 HVG','automatic':'自动 λ'}
def names(d):return d.assign(arm=d.arm.map(arms))
nei=pd.read_csv(t/'neighbors.csv')
cov=pd.read_csv(t/'source_coverage.csv')
match=pd.read_csv(t/'cluster_match.csv')
rc=[json.loads((run/a/'done.json').read_text()) for a in ['balanced','automatic']]
assert json.loads((run/'finished.json').read_text())==[0,0] and rc[0]['counts_sha']==rc[1]['counts_sha']
assert rc[1]['shared_hvg']==2000 and rc[1]['pca_max_abs_change']<1.e-7
assert all(pd.read_csv(run/a/'hvg.csv').gene.nunique()==2000 for a in ['balanced','automatic'])
small=pd.read_csv(t/'HVG_source_diagnostics.csv')
sumrows=[]
for i,a in enumerate(arms):
    one=dict(版本=arms[a],实际簇数=13 if i==0 else rc[i-1]['nclusters'],与原版共用HVG=2000 if i==0 else rc[i-1]['shared_hvg'])
    for g in ['C7','C8']:
        v=cov[(cov.arm==a)&(cov.target==g)]
        one[g+'三基因均支持的来源']=', '.join(v.loc[v.program_supported,'source']) or '无'
    sumrows.append(one)
per=names(cov)[['arm','target','source','cluster_cells','eligible_batches','supported_genes','coverage']]
per.columns=['版本','目标','来源','对应簇细胞数','可评估批次','达标基因数','样本量']
ge=names(nei)[['arm','C1_C3','C2_C5','C7_C9','C7_same','C8_same','same_source','same_batch']]
ge.columns=['版本','C1/C3 跨界','C2/C5 跨界','C7/C9 跨界','C7 同簇','C8 同簇','同来源','同批次']
mt=names(match[match.target.isin(['C7','C8','C9'])])[['arm','target','cluster','n_best','retention','purity','jaccard']]
mt.columns=['版本','原标签','新簇编号','新簇大小','原簇保留率','新簇中原标签比例','交并比']
body=f"""<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>高变基因选法与 Harmony 校正强度对照</title><style>body{{max-width:1100px;margin:auto;padding:3vw;color:#203344;font:17px/1.65 system-ui}}table{{border-collapse:collapse;font-size:14px}}td,th{{border-bottom:1px solid #ccd4dc;padding:4px 9px}}img{{width:100%}}a{{color:#226387}}</style>
<h1>高变基因选法与 Harmony 校正强度对照</h1><p>2026-11-04　五个人血管队列 · 相同的 15,681 个细胞 · 独立敏感性分析</p><p>DECISION</p>{show(pd.DataFrame(sumrows))}
<h2>同一批细胞在三个版本中的位置</h2><img src="{href(f/'00_全部原簇对照.png')}"><p>全 13 个原簇使用固定配色。下面单独突出 C7、C8 及 C9。</p><img src="{href(f/'01_三版本UMAP.png')}"><p>上排固定原 H30 标签，下排用各次新聚类的细胞集合，分别找与 C7、C8 条码交并比最大的簇。各图坐标方向独立。原版指上轮暂排 642 个疑似 CD4 细胞的全局 HVG 重跑。自动 λ 和来源平衡均各自与这个版本对照。</p>
<h2>原簇在高维空间是否分得更清楚</h2>{show(ge)}<p>所有比例为 0–1。跨界是在对应两簇内找 30 维 Harmony 欧氏距离最近的 20 个邻居，对两个方向等权平均，越低表示越少混在一起。同簇、同来源及同批次则使用全体细胞的 k20 图。原标签由全局 H30 产生，度量存在偏向原布局的可能。混合更多或保留率更高均不能单独认定分析更正确。</p>
<h2>新簇成员和 RNA 证据</h2>{show(mt)}<img src="{href(f/'02_来源marker差异.png')}"><p>基于条码匹配的新簇分别与本批次中其余入组细胞比较，每侧至少 10 个细胞，从原始 counts 聚合后求 log2(CPM+1) 差值。来源内至少 3 个可评估批次、正向比例 ≥75%、中位差 ≥0.5、至少一侧检出率 ≥10% 才计入单基因支持。C7 面板为 TCF7/LEF1/CCR7，C8 面板为 NKG7/GZMB/PRF1，3 个基因均达标才计该来源支持。该规则衡量本项目样本批次支持，不作独立供者显著性或功能认定。既有 C7/C9 配对结果与这里的新簇对其余细胞使用不同参照。</p>{show(per)}
<h2>选基因与运行记录</h2><p>每一来源各自计算 Seurat vst 2,000 HVG，按名次轮流取候选，重复基因只记一次，凑足 2,000 个。五来源按 ID 顺序打破并列。这是为固定特征数采用的适配。平衡版的 loess 拟合有局部伪逆等数值警告，小来源只有 48 个细胞，等权选基因会放大不稳定排序的影响。下表的独有数指该入选基因只在这一来源的前 2,000 名。</p>{show(small)}
<p>除相应变量外，均固定归一化 10,000、HVG 2,000、PCA30、sample_batch、theta=2、sigma=0.1、alpha=0.2、k20、Louvain 0.6、UMAP 30 邻居/min.dist 0.3/cosine/500 轮及种子 20260827。自动版使用 lambda=NULL，原版和来源平衡版使用 lambda=1。真实 Seurat 5.6.0、Harmony 2.0.5、umap-learn 0.5.12。两分支先做合成全链路预检，再分别分配 4 核、24 GiB，互不写同一输出。两个分支核验了条码顺序、原始计数一致及完成回执。自动版的高变基因和 PCA 坐标与原基线一致。</p><p>{link(t/'paired_batches.csv','逐批次效应')} · {link(t/'common_batch_marker_contrast.csv','各版本共同可评估批次')} · {link(t/'marker_HVG.csv','HVG 中的 marker')} · {link(t/'source_marker_support.csv','全部来源和基因')} · {link(run/'preflight.json','预检')} · {link(run/'finished.json','完成回执')}</p></html>"""
decision=(Path(__file__).with_name('interpretation.txt')).read_text(encoding='utf-8-sig').strip()
page=out/'00_对照结果.html';page.write_text(body.replace('DECISION',decision),encoding='utf8')
class Links(HTMLParser):
 def handle_starttag(self,tag,attrs):
    for k,v in attrs:
        if k in ('src','href'):assert (out/v).resolve().is_file()
Links().feed(page.read_text(encoding='utf8'))
(run/'verified.json').write_text(json.dumps(dict(status='PASS',receipt=rc,table_hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in t.glob('*.csv')}),indent=2),encoding='utf8')
entry='## 2026-11-04 高变基因来源平衡与 Harmony 自动 lambda 对照完成\n\n'+decision+'\n\n[结果与证据]('+page.relative_to(root).as_posix()+')\n\n'
archive=run/'administrative_before_closeout';archive.mkdir(exist_ok=True)
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=root/name;b=p.read_bytes();v=entry.encode()
 if v in b:continue
 (archive/name).write_bytes(b);bom=b'\xef\xbb\xbf' if b.startswith(b'\xef\xbb\xbf') else b''
 tmp=p.with_suffix('.hvg_lambda.tmp');tmp.write_bytes(bom+v+b[len(bom):] if name=='PROJECT_CURRENT.md' else b+b'\n\n'+v);assert p.read_bytes()==b;os.replace(tmp,p)
print('QA PASS')
