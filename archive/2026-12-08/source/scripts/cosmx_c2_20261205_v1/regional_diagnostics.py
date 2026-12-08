"""Post-identity spatial diagnostics, explicitly not certified C2 abundance."""
from preflight_and_prepare import ROOT,RUN,TAB,dump,old_module
import json,sys,importlib.util
import pandas as pd
import numpy as np
assert json.loads((RUN/'identity_decision.json').read_text())['status']=='UNRESOLVED_C2_CORRESPONDENCE'
assert not (RUN/'regional_complete.json').exists()
m=old_module()
sys.path.insert(0,str(ROOT/'scripts'))
from verify_cosmx_qc_and_stroma_split_20261202 import centered_fov_perm
cl=pd.read_csv(TAB/'T03_primary_cell_clusters.csv',dtype={'cluster':str})
full=pd.read_csv(RUN/'inputs/Severe_S496626_full_tissue_context.csv.gz')
qc=full[full.pass_qc].copy()
anchors={1:(10.20,-.35),2:(10.70,4.65),3:(9.45,14.85)}
zs=[]
for sec,anchor in anchors.items():
 z=m.blind_zone_severe_section(qc[qc.section_id==sec].copy(),sec,anchor,.22)
 zs.append(z)
z=pd.concat(zs,ignore_index=True)
z=z.merge(cl,on='cell_key',how='left',validate='one_to_one')
assert z.cluster.notna().sum()==369
z['diagnostic_cluster0']=np.where(z.cluster.notna(),(z.cluster=='0').astype(int),np.nan)
s3=z[z.section_id==3].copy()
assert len(s3)==15942
zones=['1_Adv_ELS_Aggregate','3_Adv_NonAggregate','5_Plaque_Intima']
strict=s3[s3.is_Strict_CD8==1].copy()
assert [(int(strict.loc[strict.blind_zone==zn,'is_Early_Any4_NonCyto'].sum()),int((strict.blind_zone==zn).sum())) for zn in zones]==[(34,71),(6,27),(18,77)]
assert int((s3.blind_zone==zones[0]).sum())==2794
z.to_csv(RUN/'inputs/Severe_QC_allsections_frozen_zones.csv.gz',index=False)
keep=['cell_key','sample','fov','section_id','blind_zone','x_um','y_um','cluster','diagnostic_cluster0','nCount_RNA','nCount','nFeature','is_Strict_CD8','is_UltraClean_CD8','is_Early_Any4_NonCyto','is_Cyto_Eff','TCF7','CCR7','SELL','CD44','IL7R','GZMB','PRF1','GNLY','NKG7','GZMK','CCL5','ACTA2','COL1A1']
z[z.is_Strict_CD8==1][keep].to_csv(TAB/'T12_strict_cell_identity_region_crosswalk.csv',index=False)

def bh(p):
 p=np.asarray(p);o=np.argsort(p);q=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1];out=np.zeros(len(p));out[o]=np.minimum(1,q);return out
regions=[];tests=[];cros=[]
for scope,data in [('section3_primary',strict),('all3_sections_descriptive',z[z.is_Strict_CD8==1])]:
 for name,col in [('frozen_early_like','is_Early_Any4_NonCyto'),('mixed_cluster0_DIAGNOSTIC_NOT_C2','diagnostic_cluster0')]:
  for zn,d in data.groupby('blind_zone'):
   regions.append({'scope':scope,'definition':name,'zone':zn,'positive':int(d[col].sum()),'CD8_denominator':len(d),'fraction':float(d[col].mean()),'donors':1})
  if scope=='section3_primary':
   for zn in zones[1:]:
    a=data[data.blind_zone==zones[0]];b=data[data.blind_zone==zn]
    aa=int(a[col].sum());cc=int(b[col].sum())
    tests.append({'definition':name,'case_zone':zones[0],'control_zone':zn,'a':aa,'b':len(a)-aa,'c':cc,'d':len(b)-cc,
      'fisher_two_sided':m.fisher_exact_2x2_2sided(aa,len(a)-aa,cc,len(b)-cc),'statistical_unit':'cells within one donor; diagnostic only'})
 for (k,e),d in data.groupby(['cluster','is_Early_Any4_NonCyto']):
  cros.append({'scope':scope,'cluster':k,'old_early_like':int(e),'n':len(d)})
pd.DataFrame(regions).to_csv(TAB/'T13_region_counts_by_definition.csv',index=False)
t=pd.DataFrame(tests)
t['BH_q_two_region_tests_per_definition']=t.groupby('definition').fisher_two_sided.transform(lambda x:bh(x.to_numpy()))
t.to_csv(TAB/'T14_region_diagnostic_tests.csv',index=False)
pd.DataFrame(cros).to_csv(TAB/'T15_old_early_like_cluster_crosswalk.csv',index=False)

non_t=(s3[['CD3D','CD3E','CD3G','CD8A','CD8B','CD4']]==0).all(axis=1)
stroma=non_t&(s3[['DCN','LUM','COL1A1','PECAM1','ACKR1']].sum(axis=1)>=2)
partners={'B_cells':s3[(s3.is_Bcell_ref==1)&non_t], 'IL7_positive_stroma':s3[stroma&s3.IL7.ge(1)]}
advzones=['1_Adv_ELS_Aggregate','2_Adv_B_Enriched_Mild','3_Adv_NonAggregate']
adv=strict[strict.blind_zone.isin(advzones)].copy()
adv['diagnostic_vs_cyto']=np.where(adv.diagnostic_cluster0==1,1,np.where(adv.is_Cyto_Eff==1,0,-1))
nb=[]
for name,p in partners.items():
 adv[f'distance_{name}_um']=m.nearest_dist_grid(adv.x_um.to_numpy(),adv.y_um.to_numpy(),p.x_um.to_numpy(),p.y_um.to_numpy())
 for grp in ['diagnostic_cluster0','diagnostic_vs_cyto']:
  res=centered_fov_perm(adv,f'distance_{name}_um',grp,n_perm=2000,seed=20261202)
  nb.append({'identity':'mixed_cluster0_DIAGNOSTIC_NOT_C2','partner':name,'contrast':grp,'partner_cells':len(p),**res})
pd.DataFrame(nb).to_csv(TAB/'T16_diagnostic_neighborhood_permutation.csv',index=False)
adv[['cell_key','fov','blind_zone','diagnostic_cluster0','diagnostic_vs_cyto','distance_B_cells_um','distance_IL7_positive_stroma_um']].to_csv(TAB/'T17_diagnostic_cell_distances.csv',index=False)

# Other already available donors: measured marker coverage only, no forced label transfer.
other=[]
for name in ['Severe_S496626','Moderate_S496624','Mild_S496622']:
 d=pd.read_csv(RUN/'inputs'/f'{name}_T_context_counts.csv.gz').set_index('cell_key')
 md=pd.read_csv(RUN/'inputs'/f'{name}_blind_metadata.csv').set_index('cell_key')
 d=d.loc[md.index[md.is_Strict_CD8==1]]
 for g in ['TCF7','CCR7','SELL','CD44','IL7R','GZMB','PRF1','NKG7','CCL5']:
  other.append({'donor':name,'strict_CD8':len(d),'gene':g,'detected':int(d[g].gt(0).sum()),'fraction':float(d[g].gt(0).mean()),'assigned_C2':False})
pd.DataFrame(other).to_csv(TAB/'T18_three_donor_marker_coverage.csv',index=False)
dump(RUN/'regional_complete.json',{'pass':True,'old_strict_section3_recount_exact':True,'section3_QC_cells':len(s3),
 'section3_strict_CD8':len(strict),'region_blind_identity_file':'identity_decision.json','formal_C2_region_effect_estimated':False,
 'diagnostic_group_only':True,'neighborhood_partners':{k:len(v) for k,v in partners.items()},'old_files_written':False})
print(pd.DataFrame(regions).query("scope=='section3_primary'").to_string(index=False))
print(t.to_string(index=False))
print(pd.DataFrame(nb).to_string(index=False))
