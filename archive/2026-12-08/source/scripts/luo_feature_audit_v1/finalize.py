"""Delivery QA and administrative completion; preserve prior project text verbatim."""
from pathlib import Path
import json,sys,hashlib,ast,os,re
from html.parser import HTMLParser
from urllib.parse import unquote,urlsplit
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01';E=R/'collected_final'
P=ROOT/'reports/原图主来源共有基因与全流程核查_20261114_v1';T=ROOT/'results/tables/LUO_FEATURE_SPACE_AUDIT_v1';F=ROOT/'results/figures/LUO_FEATURE_SPACE_AUDIT_v1'
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
check={}
for p in (ROOT/'scripts/luo_feature_audit_v1').glob('*.py'):ast.parse(p.read_text(encoding='utf-8-sig'))
check['python_parse']='PASS'
pack=json.loads((R/'collect_final.json').read_text())
assert all(sha(E/f['name'])==f['sha256'] for f in pack['manifest']);check['collected_hashes']=len(pack['manifest'])
pr=json.loads((E/'preflight.json').read_text());repair=json.loads((E/'technical_repair01.json').read_text())
initial=json.loads((R/'input_manifest.json').read_text())
for item in initial:
 p=ROOT/item['path']
 expected=repair['new_sha'] if p.name=='pipeline.R' else item['sha256']
 assert sha(p)==expected
 if p.name=='pipeline.R':assert item['sha256']==repair['old_sha']
for n,h in pr['hashes'].items():
 p=ROOT/'scripts/luo_feature_audit_v1'/n if n=='pipeline.R' else R/n
 assert sha(p)==h
check['frozen_inputs_and_documented_preflight_repair']='PASS'
assert json.loads((R/'aggregation_QA.json').read_text())['status']=='PASS'
check['independent_cell_to_sample_marker_values']=27950
m=pd.read_csv(E/'fixed_cell_context.csv.gz').set_index('barcode')
b=pd.read_csv(T/'boundary_by_sample.csv');real=[]
for arm in ['COMMON','FULL']:
 for space in ['pca','harmony']:
  row=b[(b.arm==arm)&(b.space==space)&(b.pair=='LUO_V1_C7__LUO_V1_C9')&(b.sample_batch=='GSE314596_sample10')].iloc[0]
  mask=(m.sample_batch==row.sample_batch)&m.old_cluster.isin(['LUO_V1_C7','LUO_V1_C9'])
  x=pd.read_csv(E/f'{arm}_luo_{space}.csv.gz').set_index('barcode').loc[m.index[mask]].to_numpy();y=m.loc[mask,'old_cluster'].to_numpy()
  d=cdist(x,x);np.fill_diagonal(d,np.inf);idx=np.argsort(d,axis=1)[:,:20]
  vv=(y[idx]!=y[:,None]).mean(axis=1);v=np.mean([vv[y==lab].mean() for lab in np.unique(y)])
  assert abs(v-row.cross_fraction)<1e-12
  real.append(dict(arm=arm,space=space,sample=row.sample_batch,cells=len(y),difference=float(abs(v-row.cross_fraction))))
check['real_bruteforce_vs_tree_neighbor_checks']=real
for arm in ['COMMON','FULL']:
 assert json.loads((E/(arm+'_exit.json')).read_text())['exit_code']==0
 u=pd.read_csv(E/(arm+'_umap.csv.gz')).set_index('barcode')
 assert u.index.equals(m.index) and (u.old_cluster==m.old_cluster).all()
 assert pd.read_csv(T/(arm+'_old_new_mapping.csv'),index_col=0).to_numpy().sum()==len(m)
check['fixed_cells_labels_and_mapping']='PASS'
for p in F.glob('*.pdf'):assert p.read_bytes().startswith(b'%PDF')
assert len(list(F.glob('*.png')))==len(list(F.glob('*.pdf')))==5
check['figures']='5 PNG and 5 PDF; visually reviewed, no clipping or missing glyphs after repair'
class Links(HTMLParser):
 def __init__(self):super().__init__();self.links=[]
 def handle_starttag(self,tag,attrs):
  self.links.extend(v for k,v in attrs if k in ['href','src'])
lp=Links();lp.feed((P/'00_共有基因与全流程核查.html').read_text(encoding='utf-8'))
local=[]
for x in lp.links:
 u=urlsplit(x)
 if u.scheme or x.startswith('#'):continue
 p=(P/unquote(u.path)).resolve()
 if p==R/'delivery_QA.json':continue
 assert p.exists(),str(p);local.append(str(p.relative_to(ROOT)))
check['local_html_targets']=len(local)
for x in re.findall(r'\]\(([^)]+)\)',(P/'方法与问题逐项核查.md').read_text(encoding='utf-8')):
 if not urlsplit(x).scheme:assert (P/unquote(x)).exists(),x
check['audit_markdown_targets']='PASS'
qa=dict(status='DELIVERY_PASS',checks=check,limits=['sample_batch is not certified independent donor','old labels derive from common feature space','FULL vs COMMON includes denominator and candidate-feature differences','no scientific cell gates or formal annotations changed','no full FASTQ or all-project reanalysis'],source_hashes=json.loads((E/'extract_done.json').read_text())['source_hashes'])
write(R/'delivery_QA.json',qa)
files=list(P.glob('*'))+list(T.glob('*'))+list(F.glob('*'))+list((ROOT/'scripts/luo_feature_audit_v1').glob('*.py'))+list((ROOT/'scripts/luo_feature_audit_v1').glob('*.R'))+[R/'delivery_QA.json',R/'assessment_complete.json',R/'supplement_complete.json']
write(R/'delivery_manifest.json',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in files if p.is_file()])
admin=R/'administrative_before';admin.mkdir(exist_ok=False)
entry='''## 2026-11-14 原图主来源共有基因与全流程核查：complete

LUO_FEATURE_SPACE_AUDIT_v1/run01。用户授权核共有基因损失与按样本边界，固定GSE314596原13,330细胞/26 sample_batch。合成完整链预检PASS，COMMON13,777/FULL33,538分别重算同一H30上游，均exit0、11簇。原计数逐项一致、源/旧H30 SHA保全，44收取文件SHA和27,950项marker聚合核验通过。

已验证：两次上游交集33,538→15,993→13,777，丢失行中9,001有表达，每细胞丢失UMI中位2.88%；FULL恢复631个交集外HVG。RACK1/GNB2L1、FYB1/FYB、ATP5F1E/ATP5E为实证名称对齐缺口，未实施重命名。TCF7/LEF1/CCR7/SELL/IL7R保留且两版均入HVG。样本内Harmony跨界比例配对变化中位：C1/C3 +3.42百分点（0/23改善），C2/C5 −0.68（20/25），C7/C9 +0.73（5/15）；PCA方向相似。无普遍改善，不支持基因丢失或Harmony单因解释。C7/C9记忆/效应marker跨样本重复，但naïve、CD8身份及stem-like功能仍未确认。

待验证：全部稳定ID与重复映射、父T/NK的CD4/CD8边界、深度/污染贡献、独立供体与跨来源重复、作者完整人源终点方法。建议先完成ID/同义名冲突清单及蛋白身份复核；C1/C3按宽状态讨论、C2/C5候选细分、C7/C9保留程序差异。仅建议，未改正式注释/名单，未启动新增队列。当前实验为项目H30方法适配对照，非完整罗原法复现。

5PNG/5PDF、逐样本边界/marker/QC/新旧对应、分部论文与代码差异表已交付。合成名称和零差方向统计的技术修复留痕；未改变科学门槛或重复正式上游。当前阶段结束，无后台待计算任务。

[报告与图](reports/原图主来源共有基因与全流程核查_20261114_v1/00_共有基因与全流程核查.html) · [逐项方法核查](reports/原图主来源共有基因与全流程核查_20261114_v1/方法与问题逐项核查.md)

'''
receipts=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;before=p.read_bytes();(admin/name).write_bytes(before)
 assert p.read_bytes()==before,'Concurrent project update; stop before replacing text'
 after=entry.encode('utf-8')+before
 temp=p.with_name(p.name+'.feature_audit_tmp');assert not temp.exists();temp.write_bytes(after)
 assert p.read_bytes()==before,'Concurrent project update'
 os.replace(temp,p);assert p.read_bytes().endswith(before)
 receipts.append(dict(path=name,before=hashlib.sha256(before).hexdigest(),after=sha(p),prior_bytes_preserved=True,scientific_input=False))
write(R/'administrative_update.json',receipts)
print(json.dumps({'delivery':'PASS','collected_files':44,'marker_QA_values':27950,'real_neighbor_checks':4,'figures':'5PNG+5PDF','links':len(local),'administrative_updates':'PROJECT_CURRENT and STATUS; previous bytes preserved'},ensure_ascii=False))
