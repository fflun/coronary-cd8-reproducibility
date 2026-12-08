"""Independent consistency checks for the delivered numerical exports and figures."""
from pathlib import Path
import json,hashlib,re,math
import pandas as pd
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01';D=RUN/'remote'
REPORT=ROOT/'reports/罗论文独立重算_20261023_v1'
FIG=ROOT/'results/figures/LUO_UPSTREAM_RECOMPUTE_v1'
checks=[]
def check(ok,name):
 if not bool(ok):raise AssertionError(name)
 checks.append(name)
ctx=pd.read_csv(D/'cell_comparison.csv',keep_default_na=False)
check(len(ctx)==16323 and ctx.barcode.is_unique,'unique_16323_cells')
entry=pd.read_csv(RUN/'inputs/entry.csv',keep_default_na=False)
check(set(ctx.barcode)==set(entry.loc[entry.CD8_entry_reviewed_v1=='KEEP','barcode']),'exact_KEEP_membership')
old=pd.read_csv(RUN/'inputs/old_partition.csv',keep_default_na=False).set_index('barcode')
check((old.loc[ctx.barcode,'working_cluster'].to_numpy()==ctx.working_cluster.to_numpy()).all(),'old_labels_unchanged')
for name in ['old_umap_coordinates.csv','new_umap_coordinates.csv','old_harmony_coordinates.csv','new_harmony_coordinates.csv','new_pca_coordinates.csv']:
 d=pd.read_csv(D/name);check(d.barcode.equals(ctx.barcode),name+'_order');check(np.isfinite(d.iloc[:,1:].to_numpy()).all(),name+'_finite')
cross=pd.crosstab(ctx.working_cluster,ctx.new_cluster)
actual=pd.read_csv(D/'old_new_cluster_crosswalk.csv').pivot(index='working_cluster',columns='new_cluster',values='N').fillna(0).reindex(index=cross.index,columns=cross.columns,fill_value=0)
check(np.array_equal(cross.to_numpy(),actual.to_numpy()),'crosswalk_exact_recalculation')
def comb2(x):return (x*(x-1)/2).sum()
a=cross.to_numpy(dtype=float);n=a.sum();rows=a.sum(axis=1);cols=a.sum(axis=0)
expected=comb2(rows)*comb2(cols)/(n*(n-1)/2)
ari=(comb2(a)-expected)/((comb2(rows)+comb2(cols))/2-expected)
denom=rows[:,None]*cols[None,:];nz=a>0
mi=((a[nz]/n)*np.log(a[nz]*n/denom[nz])).sum()
entropy=lambda x: -((x/n)*np.log(x/n)).sum()
nmi=2*mi/(entropy(rows)+entropy(cols))
metrics=json.loads((D/'comparison_metrics.json').read_text())
check(abs(ari-metrics['adjusted_rand_index'])<1e-12,'ARI_independent_contingency_formula')
check(abs(nmi-metrics['normalized_mutual_information'])<1e-12,'NMI_independent_formula')
for ver,col in [('new','new_cluster'),('old','working_cluster')]:
 d=pd.read_csv(D/f'{ver}_cluster_sample_composition.csv',keep_default_na=False)
 expected=ctx.groupby([col,'dataset','sample_batch']).size().sort_index()
 observed=d.set_index([col,'dataset','sample_batch']).N.sort_index()
 check(expected.equals(observed),ver+'_sample_composition_recalculated')
expr=pd.read_csv(D/'cell_marker_expression.csv');check(expr.barcode.equals(ctx.barcode),'expression_order')
summ=pd.read_csv(D/'marker_expression_by_cluster.csv')
for ver in ['working_cluster','new_cluster']:
 s=summ[summ.version==ver]
 for cluster,indices in ctx.groupby(ver).groups.items():
  x=expr.iloc[indices,1:];p=s[s.cluster==cluster].set_index('gene').loc[x.columns]
  check(np.allclose(x.mean().to_numpy(),p.mean_log1p.to_numpy(),atol=1e-10),ver+'_'+cluster+'_mean_expression')
  check(np.allclose((x>0).mean().to_numpy(),p.pct_expressing.to_numpy(),atol=1e-10),ver+'_'+cluster+'_detection_fraction')
  check((p.cells==len(indices)).all(),ver+'_'+cluster+'_denominator')
neighbor=pd.read_csv(D/'neighbor_comparison_per_cell.csv')
check(neighbor.barcode.equals(ctx.barcode),'neighbor_order')
check(neighbor.neighbor_overlap_fraction.between(0,1).all(),'neighbor_overlap_bounds')
check(abs(neighbor.neighbor_overlap_fraction.mean()-metrics['k20_harmony_neighbor_overlap_mean'])<1e-12,'neighbor_summary')
for item in json.loads((RUN/'inputs/manifest.json').read_text(encoding='utf-8')):
 check(hashlib.sha256(Path(item['source']).read_bytes()).hexdigest()==item['sha256'],'original_input_unchanged_'+item['name'])
complete=json.loads((D/'numeric_complete.json').read_text())
check(complete['source_pre']==complete['source_post']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','remote_source_RDS_pre_post_receipt')
check(complete['counts_hash_unchanged'],'counts_hash_preserved_receipt')
for phase in ['preflight','compute','comparison']:
 check(json.loads((D/(phase+'_exit.json')).read_text())['exit_code']==0,phase+'_exit_zero')
for item in json.loads((RUN/'collection_receipt.json').read_text())['manifest']:
 check(hashlib.sha256((D/item['name']).read_bytes()).hexdigest()==item['sha256'],'transport_'+item['name'])
pngs=list(FIG.glob('*.png'));check(len(pngs)==7,'seven_png_figures')
for p in pngs:
 with Image.open(p) as im:check(im.width>=1500 and im.height>=1200,p.name+'_image_dimensions')
 check(p.with_suffix('.pdf').is_file() and p.with_suffix('.pdf').stat().st_size>10000,p.name+'_PDF_present')
html=(REPORT/'00_新旧图对比.html').read_text(encoding='utf-8')
for path in re.findall(r'(?:src|href)="([^"]+)"',html):
 if not path.startswith(('https:','http:','#')):check((REPORT/path).resolve().exists(),'html_link_'+path)
result=dict(status='DELIVERY_QA_PASS',checks=len(checks),items=checks,independent_ARI=float(ari),independent_NMI=float(nmi),scope='Numerical and artifact consistency; visual inspection is recorded separately; no new biological state certification.')
(REPORT/'交付核验回执.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({k:result[k] for k in ['status','checks','independent_ARI','independent_NMI']}))
