from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,shutil,sys,datetime,difflib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_FIVE_ADT_DESCRIPTIVE_01_v1';S=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1'
assert not W.exists(),'New task directory already exists; inspect rather than reinitialize'
for d in ['inputs','code','adt','tables','figures','reports','logs','receipts']:(W/d).mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(n,x):(W/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
for n in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copyfile(R/n,W/'inputs'/('ADMIN_BEFORE_'+n))
paths=['inputs/ADT_FORMAL_MEMBERSHIPS.csv','inputs/ADT_TARGET_UNION.csv','inputs/RUN_CONFIG.json','adt/COMPLETE.json','code/state_depth01_fas_export.R','code/state_depth01_finalize.py','tables/FAS_PATIENT_ARM_DESCRIPTION.csv']
sources=[]
for n in paths:
 p=S/n;sources.append({'path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)});shutil.copyfile(p,W/'inputs'/('OLD_'+p.name))
for name in ['ADT_FORMAL_MEMBERSHIPS.csv','ADT_TARGET_UNION.csv']:shutil.copyfile(S/'inputs'/name,W/'inputs'/name)
m=pd.read_csv(W/'inputs/ADT_FORMAL_MEMBERSHIPS.csv');u=pd.read_csv(W/'inputs/ADT_TARGET_UNION.csv')
assert len(m)==1745 and len(u)==1697 and u.cell_key.is_unique and not m[['background','cell_key']].duplicated().any()
assert m.groupby('background').size().to_dict()=={'PROTEIN_TR_TCM':443,'RNA_P16':1302}
assert m.groupby(['background','arm']).size().to_dict()=={('PROTEIN_TR_TCM','candidate'):98,('PROTEIN_TR_TCM','reference'):345,('RNA_P16','candidate'):903,('RNA_P16','reference'):399}
assert m.groupby('background').patient_unit.nunique().to_dict()=={'PROTEIN_TR_TCM':8,'RNA_P16':16}
cfg=json.loads((S/'inputs/RUN_CONFIG.json').read_text(encoding='utf-8'));cfg={k:cfg[k] for k in ['ADT_source','ADT_source_sha256']}
cfg.update(task='HUMAN-CD8-FIVE-ADT-DESCRIPTIVE-01',approved=True,authorization='Parent conveyed explicit user Begin execution of five-protein descriptive plan',ADT_fields=['HLA-DR','HLA-A.B.C','CD74.1','CD38.1','CD69.1'],ADT_union_cells=1697,denominator_features=270,formula='log1p(raw / exp(mean(log1p(all 270 nonisotype raw counts))))',backgrounds={'RNA_P16':{'patients':16,'AB':903,'CU':399},'PROTEIN_TR_TCM':{'patients':8,'AB':98,'CU':345}},resources={'workers':1,'threads':1,'memory_ceiling_GiB':8,'reason':'One shared sparse object load; five targets vectorized; no benefit from duplicate concurrent loads'},no_new_gate=True,no_new_test=True,no_new_RNA_model=True,no_GSE253902=True)
put('inputs/RUN_CONFIG.json',cfg)
# Preserve all prior CD95 and current figure deliveries as protected files.
protected={}
for root in [S,R/'results/HUMAN_CD8_IFN_FUNCTION_FIGURES_01_v1']:
 for p in root.rglob('*'):
  if p.is_file():protected[p.relative_to(R).as_posix()]=sha(p)
put('inputs/PROTECTED_HASHES.json',protected)
pd.DataFrame(sources).to_csv(W/'inputs/SOURCE_MANIFEST.csv',index=False,encoding='utf-8-sig')
fontpath=Path('C:/Windows/Fonts/msyh.ttc');font_manager.fontManager.addfont(str(fontpath));plt.rcParams['font.family']=font_manager.FontProperties(fname=str(fontpath)).get_name();plt.rcParams['axes.unicode_minus']=False
x=np.array([0.,1.,2.,3.]);assert np.quantile(x,.25,method='linear')==.75
f,a=plt.subplots();a.plot([0,1],[0,1]);a.set_title('五蛋白合成预检 / Δ');f.savefig(W/'receipts/LOCAL_SYNTHETIC.png');f.savefig(W/'receipts/LOCAL_SYNTHETIC.pdf');plt.close(f)
put('receipts/LOCAL_PREFLIGHT.json',{'status':'PASS','time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'python':sys.version,'executable':sys.executable,'pandas':pd.__version__,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'font':str(fontpath),'new_installs':0,'research_RDS_reads':0,'quantile':'linear, equivalent type7; same CD95 pandas quantile defaults'})
for p in [Path(__file__),R/'scripts/five_adt01_export.R',R/'scripts/five_adt01_preflight.R']:shutil.copyfile(p,W/'code'/p.name)
diff=''.join(difflib.unified_diff((S/'code/state_depth01_fas_export.R').read_text(encoding='utf-8').splitlines(True),(R/'scripts/five_adt01_export.R').read_text(encoding='utf-8').splitlines(True),fromfile='frozen/state_depth01_fas_export.R',tofile='five_adt01_export.R'))
(W/'code/EXPORT_MINIMAL_CHANGES.patch').write_text(diff,encoding='utf-8')
(W/'reports/AUTHORIZATION_AND_SCOPE.md').write_text('用户已批准五蛋白患者内描述：固定P16/TR_Tcm、1697唯一细胞，HLA-DR/HLA-A.B.C/CD74.1/CD38.1/CD69.1，沿用原270分母raw/CLR。逐患者中位数、IQR及AB−CU差值；无新检验、门控、阈值、模型、RNA归一化或GSE253902。原冻结结果只读。遇身份/输入hash冲突停下；连接失败60秒后仅一次重试，第二次失败停止。模型/思考深度/快速模式不改。',encoding='utf-8')
print('LOCAL_PREFLIGHT_PASS; protected',len(protected))
