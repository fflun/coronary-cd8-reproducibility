import json
import numpy as np,pandas as pd
from g314596_paga_control import W,put,progress
a=W/'remote/analysis';cfg=json.loads((W/'inputs/config.json').read_text());states=cfg['state_ids'];m=pd.read_csv(W/'remote/export/cells.csv',dtype={'cluster':str}).set_index('cell_key');roots=pd.read_csv(a/'roots.csv',dtype={'cluster':str});rows=[]
def ck(n,c,d):rows.append(dict(check=n,PASS=bool(c),detail=str(d)));assert c,(n,d)
ck('roots_three_new_unique',len(roots)==3 and roots.cell_key.nunique()==3 and roots.cell_key.isin(m.index).all(),'three new cohort keys')
ck('roots_anchor_state',m.loc[roots.cell_key,'cluster'].eq('6').all(),roots.patient.tolist())
for k in [15,30]:
 b=a/f'k{k}';w=pd.read_csv(b/'paga_matrix.csv',index_col=0);ed=pd.read_csv(b/'paga_edges.csv',dtype={'source':str,'target':str});v=w.to_numpy();labels=list(w.columns)
 ck(f'k{k}_all11_matrix',v.shape==(11,11) and labels==states,v.shape)
 ck(f'k{k}_matrix_bounds_symmetry',np.allclose(v,v.T) and ((v>=0)&(v<=1)).all(),float(np.max(abs(v-v.T))))
 ck(f'k{k}_edge_table55',len(ed)==55,len(ed))
 err=max(abs(t.weight-v[states.index(t.source),states.index(t.target)]) for t in ed.itertuples());ck(f'k{k}_edges_exact',err<1e-12,err)
 co=pd.read_csv(b/'components.csv');ck(f'k{k}_all_members_components',set(co.cell_key)==set(m.index) and len(co)==13330,len(co))
 summ=pd.read_csv(b/'component_summary.csv');ck(f'k{k}_component_sums',summ.n.sum()==13330 and summ.anchor.sum()==1435,summ.to_dict('records'))
 # Floyd-Warshall minimum costs independently validate project heap paths.
 with np.errstate(divide='ignore'):cost=np.where(v>0,-np.log(np.minimum(v,1)),np.inf)
 np.fill_diagonal(cost,0);dist=cost.copy()
 for t in range(len(states)):dist=np.minimum(dist,dist[:,t,None]+dist[None,t,:])
 pp=pd.read_csv(b/'paths.csv',dtype={'end':str});source=states.index('6')
 for p in pp.itertuples():
  ids=str(p.node_ids).split(',') if p.reachable else [];target=states.index(p.end)
  if ids:
   ix=[states.index(z) for z in ids];actual=sum(cost[i,j] for i,j in zip(ix[:-1],ix[1:]));ck(f'k{k}_{p.path_id}',ids[0]=='6' and ids[-1]==p.end and abs(actual-dist[source,target])<1e-12,actual)
  else:ck(f'k{k}_{p.path_id}_unreachable',not np.isfinite(dist[source,target]),'unreachable')
coord=pd.read_csv(a/'root_selection_coordinates.csv',index_col=0);raw=pd.read_csv(a/'k15/component_0_diffmap.csv',index_col=0).loc[coord.index];r=roots.iloc[0]
ck('DC1_orientation',np.allclose(coord.DC1,raw.DC1*r.DC1_sign,atol=1e-14),'exact from saved diffmap')
ck('DC2_orientation',np.allclose(coord.DC2,raw.DC2*r.DC2_sign,atol=1e-14),'exact from saved diffmap')
rho=raw.DC1.rank().corr(m.loc[raw.index,'score_memory_progenitor_associated'].rank());ck('root_sign_uses_fixed_memory',abs(rho-r.memory_rho_before_sign)<1e-12,rho)
c=coord.loc[m.cluster=='6'];q1=np.quantile(c.DC1,[.05,.25,.5,.75,.8,.95]);q2=np.quantile(c.DC2,[.05,.25,.5,.75,.95]);eligible=c[(c.DC1>=q1[4])&(c.DC1<=q1[5])&(c.DC2>=q2[0])&(c.DC2<=q2[4])]
if len(eligible)<3:eligible=c[(c.DC1>=q1[0])&(c.DC1<=q1[5])&(c.DC2>=q2[0])&(c.DC2<=q2[4])]
scale=np.array([q1[3]-q1[1],q2[3]-q2[1]]);scale[scale==0]=1;used=[]
for r in roots.itertuples():
 target=np.array([np.quantile(c.DC1,r.target_quantile),q2[2]]);dd=((eligible[['DC1','DC2']].to_numpy()-target)/scale)**2;dd=dd.sum(axis=1);rank=sorted(zip(dd,eligible.index),key=lambda z:(z[0],z[1]));key=next(key for _,key in rank if key not in used);used.append(key);ck('root_'+str(r.root)+'_independent_selection',key==r.cell_key,key)
pd.DataFrame(rows).to_csv(W/'tables/independent_graph_root_checks.csv',index=False)
tech=m.loc[roots.cell_key,['patient_unit_id','cluster','nCount','nFeature','layer','score_memory_progenitor_associated']].reset_index();tech.to_csv(W/'tables/root_technical_context.csv',index=False)
put(W/'receipts/independent_graph_checks.json',dict(status='PASS',checks=len(rows)));progress('独立图/根检查通过：'+str(len(rows))+'项；55条边完整、Floyd最短路径成本闭合、3根按预定分位规则可重现。');print('GRAPH_ROOT_CHECK_PASS',len(rows))
