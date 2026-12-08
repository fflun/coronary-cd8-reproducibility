from pathlib import Path
import numpy as np,pandas as pd,itertools
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];O=R/'results/LUO_SINGLE_COHORT_v1/run01';E=O/'exports';T=R/'results/tables/LUO_SINGLE_COHORT_v1';F=R/'results/figures/LUO_SINGLE_COHORT_v1'
def read(p):return pd.read_csv(p).set_index('barcode')
MD={l:read(E/(l+'_metadata.csv')) for l in ['TNK','CD8']};raw={l:read(E/(l+'_marker_counts.csv.gz')) for l in MD};u={};labs={}
P=R/'results/LUO_TNK_PARENT_v1/run01/collected_final';C=R/'results/LUO_CD8_ENTRY_REFIT_v1/run01/exports';A=R/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote'
g=read(P/'human_embedding.csv.gz').loc[MD['TNK'].index];u['TNK_globalH']=g.iloc[:,1:3].to_numpy();labs['TNK_globalH']=g.new_cluster.astype(str)
g=read(C/'refit.csv').loc[MD['CD8'].index];u['CD8_globalH']=g.iloc[:,1:3].to_numpy();labs['CD8_globalH']=g.refit_cluster.str.replace('LUO_V1_C','',regex=False)
oldA=read(A/'cell_comparison.csv').loc[MD['CD8'].index,'new_cluster'].str.replace('LUO_V1_','',regex=False)
for layer,arm in itertools.product(MD,['human','mouse']):
 k=layer+'_'+arm;z=read(E/(k+'_embedding.csv.gz')).loc[MD[layer].index];u[k]=z.iloc[:,1:3].to_numpy();labs[k]=z.new_cluster.astype(str)
patient=pd.read_csv(T/'patient_marker_evidence.csv')
code=Path(__file__).with_name('assess.py').read_text(encoding='utf-8').split('plt.rcParams.update',1)[1].split('summary=dict',1)[0]
exec('plt.rcParams.update'+code)
print('Six figures rendered from existing validated outputs; no scientific refit or repeated diagnostics')
