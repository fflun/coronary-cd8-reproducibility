"""Prepare blinded descriptive evidence only, without automatic cell-type calling."""
from scripts.governance.gse260657_full_lineage01 import *
def main():
 verify_inputs()
 rr=rows(OUT/'blind_marker_counts.csv');mm=rows(OUT/'blind_marker_logexpression.csv');meta=rows(OUT/'blind_cells.csv')
 r={r['blind_id']:r for r in rr};m={r['blind_id']:r for r in mm}
 keys=read(OUT/'identity_key_do_not_review.json');old={(x['gsm'],x['cell']) for x in rows(LIN)}
 targets=[x['blind_id'] for x in keys if (x['gsm'],x['cell']) in old]
 save(OUT/'focus_keys_blind.json',targets)
 raw=np.array([[float(r[g]) for g in GENES] for r in rr]);logx=np.array([[float(r[g]) for g in GENES] for r in mm])
 # Cohort/global and plate-wise same-gene quantiles, not cell-type thresholds.
 summaries=[]
 for plate in ['ALL']+sorted({r['plate'] for r in meta}):
  use=np.ones(len(meta),dtype=bool) if plate=='ALL' else np.array([r['plate']==plate for r in meta])
  for j,g in enumerate(GENES):
   a=logx[use,j];summaries.append(dict(plate=plate,gene=g,n=int(use.sum()),nonzero=int((a>0).sum()),p25=float(np.quantile(a,.25)),median=float(np.median(a)),p75=float(np.quantile(a,.75)),p90=float(np.quantile(a,.9)),p99=float(np.quantile(a,.99)),maximum=float(a.max())))
 csvwrite(OUT/'marker_same_gene_distributions.csv',summaries)
 # Every cell has evidence, no generated type label. Top genes are display ordering only.
 cards=[]
 for a,b,c in zip(rr,mm,meta):
  bid=a['blind_id'];d=dict(blind_id=bid,plate=c['plate'],nfeature=c['detected_endogenous_features'],depth=c['endogenous_reads'])
  for role,genes in PROGRAMS.items():
   d[role]=' '.join(f'{g}:{a[g]}/{float(b[g]):.1f}' for g in genes)
  cards.append(d)
 csvwrite(OUT/'all_cell_evidence_cards.csv',cards)
 with (OUT/'focused_cards_compact.txt').open('x',encoding='utf-8') as f:
  for bid in targets:
   a=r[bid];b=m[bid]
   T=','.join(f'{float(b[g]):.1f}' for g in PROGRAMS['T_core'])
   S=','.join(f'{float(b[g]):.1f}' for g in ['LCK','ZAP70','TRAT1','CD2','CD5','BCL11B'])
   D=','.join(f'{float(b[g]):.1f}' for g in ['CD8A','CD8B','CD4'])
   gd=','.join(f'{float(b[g]):.1f}' for g in PROGRAMS['gamma_delta'])
   comps=[]
   for role in ['NK','myeloid','B_plasma','endothelial','mural_stroma']:
    gs=sorted(PROGRAMS[role],key=lambda g:float(b[g]),reverse=True)[:3]
    comps.append(role+':'+','.join(f'{g}={float(b[g]):.1f}' for g in gs))
   f.write(f'{bid} T[{T}] S[{S}] D[{D}] gd[{gd}] '+ ';'.join(comps)+'\n')
 # Variable receptor rows were predeclared; export only these from blinded staged binaries.
 mapping=read(OUT/'feature_mapping.json');allowed=[x for x in mapping if x['space_allowed']]
 family=[(i,x) for i,x in enumerate(allowed) if len(x['symbols'])==1 and re.match(r'^TR[DG]V',x['symbols'][0])]
 famout=[]
 for p,st in zip(read(OUT/'staging_plan.json'),read(OUT/'staging_manifest.json')):
  mat=np.memmap(ROOT/st['binary'],dtype='<i4',mode='r',shape=(len(allowed),p['n_cells']))
  for j,bid in enumerate(p['blind_ids']):
   vals=[(x['symbols'][0],int(mat[i,j])) for i,x in family if mat[i,j]>0]
   famout.append(dict(blind_id=bid,n_variable_features_detected=len(vals),variable_counts=';'.join(f'{g}:{v}' for g,v in vals)))
 csvwrite(OUT/'gamma_delta_variable_context.csv',famout)
 log('review_materials_complete',focus_cells=len(targets),all_evidence_cards=len(cards),no_auto_labels=True)
if __name__=='__main__':main()
