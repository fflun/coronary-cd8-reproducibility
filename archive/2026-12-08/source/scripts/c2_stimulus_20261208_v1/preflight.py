from method import *
from scipy import stats
import importlib.metadata as im
from statsmodels.stats.multitest import multipletests
assert json.loads((RUN/'r_preflight.json').read_text())['status']=='PASS'
r=pd.read_csv(RUN/'synthetic_rank.csv');x=pd.read_csv(RUN/'synthetic_logcpm.csv').set_index('gene')
df=pd.DataFrame({'gene':['G'+str(i) for i in range(1,31)],'log_fc':[2]*30,'adj_p_value':[.001]*30,'celltype':['CD8_T_cell']*30,'cytokine':['synthetic']*30})
sets,ov=author_genesets()(types.SimpleNamespace(var_names=x.index),df,'CD8_T_cell','upregulated',.01,1.)
assert set(sets['synthetic'])==set(df.gene)
g=prerank(r,sets,100);assert float(g.NES.iloc[0])>0
ss=sample_scores(x,sets);assert len(ss)==25 and np.isfinite(ss.ES.astype(float)).all()
v=ss.set_index('Name').ES.astype(float).reindex(x.columns);rho,p=stats.spearmanr(v,np.arange(25));assert np.isfinite(p)
assert len(multipletests([.01,.4],method='fdr_bh')[1])==2
dump(RUN/'python_preflight.json',{'status':'PASS','real_research_data_read':False,'checks':['Original huCIRA helper function unchanged','GSEApy prerank planted-direction recovery','GSEApy ssGSEA patient vector','SciPy rank correlation and BH'],'versions':{p:im.version(p) for p in ['numpy','pandas','scipy','gseapy','statsmodels','matplotlib']},'gseapy_path':gp.__file__,'python':sys.executable})
print('SYNTHETIC PYTHON + R CHAIN PASS')
