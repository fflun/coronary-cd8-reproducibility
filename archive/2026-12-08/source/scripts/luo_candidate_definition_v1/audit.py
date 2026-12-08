"""Read-only B5 definition review using frozen exports; no new biological gates."""
from pathlib import Path
import sys, json, hashlib
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd
import numpy as np
import fitz

T = ROOT / 'results/tables/LUO_B5_DEFINITION_CHECK_v1'
P = ROOT / 'reports/罗论文Stemlike发现逻辑与B5核查_20261114_v1'
T.mkdir(parents=True, exist_ok=True)
P.mkdir(parents=True, exist_ok=True)
assert not (P / '核查回执.json').exists(), 'Do not overwrite a completed review.'
# Minimal local interface check before opening research exports.
test = pd.DataFrame({'barcode': ['a', 'b'], 'x': [0, 2]}).set_index('barcode')
assert test.loc[['b', 'a'], 'x'].tolist() == [2, 0]
assert test.x.gt(0).mean() == 0.5
paths = {
 'crosswalk': ROOT / 'results/tables/PROJECT_CD8_STABILITY_v1/fixed12688_all_partition_crosswalk.csv.gz',
 'counts': ROOT / 'results/PROJECT_CD8_STABILITY_v1/run01/remote/fixed_panel_counts.csv.gz',
 'review': ROOT / 'results/tables/LUO_MAPPING_FIXED_v1/parent55719_cell_review_decisions.csv.gz',
 'protein': ROOT / 'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1/additional_TCR_memory_protein_cell_evidence.csv.gz',
 'profiles': ROOT / 'results/tables/PROJECT_CD8_STABILITY_v1/fixed_expression_new_clusters_by_sample.csv.gz',
 'pdf': ROOT / 'references/403007220014_罗仁飞_学位论文.pdf',
}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
before = {k: sha(p) for k, p in paths.items()}
def read(k):
 d = pd.read_csv(paths[k], low_memory=False).set_index('barcode')
 assert d.index.is_unique
 return d
c, raw, review, protein = (read(k) for k in ['crosswalk', 'counts', 'review', 'protein'])
ids = c.index[c.BASE_cluster.eq('LUO_V1_C5')]
assert len(c) == 12688 and len(ids) == 829 and set(ids) <= set(review.index) & set(protein.index)
x = raw.loc[ids]
a = review.loc[ids]
assert c.loc[ids, 'sample_batch'].equals(a.sample_batch)
core = ['CD3D', 'CD3E', 'CD8A', 'CD8B', 'TCF7', 'CCR7', 'SELL', 'CD44', 'LEF1', 'IL7R', 'NKG7', 'GZMK', 'GZMB', 'CCL5']
for g in core:
 assert np.array_equal(x[g], a['RNAcounts_' + g]), g
z = pd.read_csv(paths['profiles'])
z = z[z.arm.eq('BASE') & z.cluster.eq('LUO_V1_C5') & z.gene.isin(core)].copy()
qualified = z[z.cells.ge(10)]
assert qualified.sample_batch.nunique() == 20
rows = []
for g in core:
 q = qualified[qualified.gene.eq(g)]
 assert q['cells'].sum() <= len(x) and q.sample_batch.nunique() == 20
 rows.append(dict(gene=g, cells=len(x), RNA_detected_cells=int(x[g].gt(0).sum()),
  RNA_detected_pct=float(100*x[g].gt(0).mean()), samples_ge10=20,
  qualified_samples_any_detection=int(q.detected_pct.gt(0).sum()),
  sample_median_detection_pct=float(q.detected_pct.median()),
  sample_median_mean_log=float(q.mean_log_expression.median())))
pd.DataFrame(rows).to_csv(T / 'B5_paper_marker_evidence.csv', index=False)
z.to_csv(T / 'B5_paper_marker_by_sample.csv', index=False)
membership = a[['dataset', 'sample_batch', 'H30', 'review_disposition', 'author_cell_type', 'has_ADT']].copy()
membership['current_cluster'] = 'B5'
membership.to_csv(T / 'B5_existing_identity_evidence.csv.gz', compression='gzip')
allp = review.loc[c.index].join(protein.loc[c.index, [k for k in protein if k.startswith(('CLR_', 'counts_'))]], validate='one_to_one')
allp['BASE_cluster'] = c.BASE_cluster
proteins = ['CD3D.1', 'CD8A.1', 'CD4.1', 'CD44.1', 'CD45RA', 'CD45RO', 'CCR7.1', 'SELL.1', 'TCR.alpha.beta']
pr = []
ps = []
for cl, group in allp.groupby('BASE_cluster'):
 for f in proteins:
  vals = group['CLR_' + f]
  pr.append(dict(cluster=cl, protein=f, cells=len(group), measured_cells=int(vals.notna().sum()), median_CLR=float(vals.median()),
   q25_CLR=float(vals.quantile(.25)), q75_CLR=float(vals.quantile(.75)),
   nonzero_raw_counts=int(group['counts_' + f].gt(0).sum()), not_a_positivity_gate=True))
 if cl == 'LUO_V1_C5':
  for sample, q in group.groupby('sample_batch'):
   for f in proteins:
    ps.append(dict(sample_batch=sample, protein=f, cells=len(q), median_CLR=float(q['CLR_' + f].median()),
     nonzero_raw_counts=int(q['counts_' + f].gt(0).sum()), not_a_positivity_gate=True))
pd.DataFrame(pr).to_csv(T / 'BASE_protein_context.csv', index=False)
pd.DataFrame(ps).to_csv(T / 'B5_protein_by_sample.csv', index=False)
doc = fitz.open(paths['pdf'])
pages = [40, 41, 43, 44, 45, 48, 49, 50, 58, 59, 68]
text = '\n\n'.join(f'PDF {n}; printed {n-16}\n' + doc[n-1].get_text() for n in pages)
(P / '本次原PDF直接提取.txt').write_text(text, encoding='utf-8')
doc.close()
out = {'status': 'READ_ONLY_REVIEW_COMPLETE', 'candidate': 'BASE B5, not original author cluster5',
 'cells': len(ids), 'samples_any': int(a.sample_batch.nunique()), 'samples_ge10': 20,
 'RNA': rows, 'existing_identity_dispositions': a.review_disposition.value_counts().to_dict(),
 'CD8A_B_RNA_undetected': int(x.CD8A.add(x.CD8B).eq(0).sum()),
 'source_author_labels': a.author_cell_type.value_counts(dropna=False).to_dict(),
 'protein_B5': [q for q in pr if q['cluster']=='LUO_V1_C5'],
 'inputs': {k: {'path':str(p), 'sha256':before[k]} for k,p in paths.items()},
 'no_new_biological_threshold': True, 'no_formal_annotation_change': True,
 'new_clustering_or_UMAP': False, 'local_interface_check': 'PASS',
 'original_PDF_pages_reextracted': pages,
 'limits': ['RNA detection is not a protein positivity gate.', 'No validated pure naive reference is established by this review.',
            'Paper human description has no universal numerical cutoff.', 'This is current H30 B5, not an author-parameter refit.']}
assert before == {k:sha(p) for k,p in paths.items()}
(P / '核查回执.json').write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps({k:out[k] for k in ['status','cells','samples_ge10','RNA','existing_identity_dispositions','protein_B5']}, ensure_ascii=False, indent=2))
