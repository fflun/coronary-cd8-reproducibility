"""Controller verification of existing mapping outputs, never a new NN search."""
from pathlib import Path
import argparse, json, datetime
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--mapping-dir',required=True)
parser.add_argument('--output',required=True)
args=parser.parse_args()
mapping=Path(args.mapping_dir)
out=Path(args.output)
assert not out.exists(), 'Do not overwrite a review result.'
checks=[]
def check(name,passed,detail=None):
    checks.append({'check':name,'pass':bool(passed),'detail':detail})
def table(name):return pd.read_csv(mapping/name,keep_default_na=False)

pred=table('author_predictions.csv')
support=table('class_support.csv')
ref_index=table('reference_index_labels.csv')
ref_nn=table('nn_toref_indices.csv')
ref_dist=table('nn_toref_distances.csv')
query_nn=table('nn_self_indices.csv')
query_dist=table('nn_self_distances.csv')
sem=json.loads((mapping/'support_semantics.json').read_text(encoding='utf-8-sig'))
labels=sem['label_order']
check('dimensions_and_label_order',len(pred)==16323 and len(labels)==7 and list(support.columns[1:])==labels)
barcodes=pred['barcode'].tolist()
check('unique_barcodes',len(set(barcodes))==16323)
for name,frame in [('support',support),('ref_nn',ref_nn),('ref_dist',ref_dist),('query_nn',query_nn),('query_dist',query_dist)]:
    check('row_order_'+name,frame['barcode'].tolist()==barcodes)
anchor=pd.read_csv(ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/canonical/expected_barcodes_clusters.csv',keep_default_na=False)
check('frozen_universe',set(anchor['barcode'])==set(barcodes) and len(anchor)==16323)
check('reference_index_order',len(ref_index)==10045 and np.array_equal(ref_index['index'].to_numpy(),np.arange(1,10046)))
ri=ref_nn.iloc[:,1:].to_numpy(dtype=int)-1
qi=query_nn.iloc[:,1:].to_numpy(dtype=int)-1
check('neighbor_bounds_and_k',ri.shape==(16323,5) and qi.shape==(16323,5) and ri.min()>=0 and ri.max()<10045 and qi.min()>=0 and qi.max()<16323)
ref_labels=ref_index['label'].to_numpy()
ext=np.column_stack([(ref_labels[ri]==label).sum(axis=1)/5 for label in labels])
weights=np.power(.9,np.arange(5))
reconstructed=np.einsum('nkl,k->nl',ext[qi],weights)/weights.sum()
actual=support.iloc[:,1:].to_numpy(dtype=float)
check('same_recorded_neighbors_reproduce_author_support',np.allclose(actual,reconstructed,rtol=0,atol=1e-12),float(np.max(np.abs(actual-reconstructed))))
check('support_range_and_sums',np.isfinite(actual).all() and actual.min()>=-1e-12 and actual.max()<=1+1e-12 and np.allclose(actual.sum(axis=1),1,rtol=0,atol=1e-12))
order=np.argsort(-actual,axis=1,kind='stable')
top1=actual[np.arange(len(pred)),order[:,0]]
top2=actual[np.arange(len(pred)),order[:,1]]
first=np.array(labels)[order[:,0]]
second=np.array(labels)[order[:,1]]
unassigned=top1<.2
author_na=pred['author_label'].isin(['','NA']).to_numpy()
conf=pd.to_numeric(pred['author_confidence'],errors='coerce').to_numpy()
check('author_label_confidence_and_NA',np.array_equal(author_na,unassigned) and np.array_equal(np.isnan(conf),unassigned) and np.array_equal(pred.loc[~unassigned,'author_label'].to_numpy(),first[~unassigned]) and np.allclose(conf[~unassigned],top1[~unassigned],rtol=0,atol=1e-12))
check('transparent_top2_margin',np.array_equal(pred['raw_top1'].to_numpy(),first) and np.array_equal(pred['top2'].to_numpy(),second) and np.allclose(pred['margin'].to_numpy(dtype=float),top1-top2,rtol=0,atol=1e-12))
ties=np.sum(np.abs(actual-top1[:,None])<=1e-12,axis=1)>1
reported=pred['top_tie'].astype(str).str.lower().eq('true').to_numpy()
check('explicit_ties',np.array_equal(ties,reported),int(ties.sum()))
d=ref_dist.iloc[:,1:].to_numpy(dtype=float)
check('descriptive_distances',np.isfinite(d).all() and (d>=0).all() and np.allclose(pred['reference_distance_min'].to_numpy(dtype=float),d.min(axis=1)) and np.allclose(pred['reference_distance_mean'].to_numpy(dtype=float),d.mean(axis=1)) and np.allclose(pred['reference_distance_median'].to_numpy(dtype=float),np.median(d,axis=1)))
check('OOD_not_claimed_calibrated',pred['OOD_status'].eq('NOT_CALIBRATED').all())
result={'task':'HUMAN-CD8-REFERENCE-MAP-01','scope':'Existing recorded outputs; no expression read or new NN query',
        'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'checks':checks,
        'label_counts':pred['author_label'].value_counts(dropna=False).to_dict(),
        'result':'PASS' if all(c['pass'] for c in checks) else 'NEEDS REVIEW'}
with out.open('x',encoding='utf-8') as stream:json.dump(result,stream,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False))
assert all(c['pass'] for c in checks)
