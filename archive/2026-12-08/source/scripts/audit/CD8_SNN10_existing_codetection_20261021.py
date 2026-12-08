"""Read-only reuse of saved per-cell counts. No model, scores, or membership edits.
All combinations below are descriptive detection cross-tabs, NOT candidate rules.
"""
from pathlib import Path
import hashlib, json
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
REPAIR=Path('C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output')
OUT=ROOT/'results/CD8_SNN10_EXISTING_CODETECTION_20261021'
paths={
 'expression':ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz',
 'membership':REPAIR/'annotation_v2/cell_context.csv',
 'scores':ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv',
 'summary':REPAIR/'annotation_v2/canonical_source_group_evidence.csv',
}
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
pre={k:sha(p) for k,p in paths.items()}
assert not OUT.exists(), 'Never overwrite an existing run'
md=pd.read_csv(paths['membership'])
sc=pd.read_csv(paths['scores'])
assert len(md)==16323 and md.barcode.is_unique and sc.barcode.is_unique
assert set(md.barcode)==set(sc.barcode)
assert md.in_candidate127.sum()==127 and md.in_supporting473.sum()==473
genes=['TCF7','IL7R','LEF1','CCR7','SELL','GZMK','HLA-DRA','HLA-DRB1','CD69','NKG7','GZMB','SLAMF6','TOX','PDCD1']
raw=pd.read_csv(paths['expression'])
raw=raw[raw.gene.isin(genes)].copy()
assert not raw.duplicated(['barcode','gene']).any()
assert set(raw.barcode)==set(md.barcode)
ct=raw.pivot(index='barcode',columns='gene',values='counts').reindex(columns=genes)
assert ct.shape==(16323,len(genes)) and ct.notna().all().all()
assert (ct>=0).all().all() and ((ct%1)==0).all().all()
z=md.set_index('barcode').join(ct,validate='one_to_one')
scorecols=[c for c in sc if c.startswith('score_')]+['nFeature_RNA','nCount_RNA']
z=z.join(sc.set_index('barcode')[scorecols],validate='one_to_one')
groups=['SNN_WORK_'+str(i) for i in [0,3,6,10,13]]
z=z[z.working_cluster.isin(groups)].copy()
definitions={
 'TCF7_IL7R':['TCF7','IL7R'],
 'TCF7_IL7R_GZMK':['TCF7','IL7R','GZMK'],
 'TCF7_IL7R_HLADRB1':['TCF7','IL7R','HLA-DRB1'],
 'TCF7_IL7R_GZMK_HLADRB1':['TCF7','IL7R','GZMK','HLA-DRB1'],
 'TCF7_IL7R_GZMK_HLADRA_HLADRB1':['TCF7','IL7R','GZMK','HLA-DRA','HLA-DRB1'],
 'TCF7_IL7R_CD69':['TCF7','IL7R','CD69'],
 'TCF7_IL7R_CCR7_SELL':['TCF7','IL7R','CCR7','SELL'],
}
for name,gs in definitions.items(): z[name]=(z[gs]>0).all(axis=1)
checks=[]
old=pd.read_csv(paths['summary'])
for (ds,g),q in z.groupby(['dataset','working_cluster']):
 for gene in genes:
  ref=old[(old.dataset==ds)&(old.working_cluster==g)&(old.field==gene)&(old.layer=='counts')]
  assert len(ref)==1
  assert len(q)==int(ref.iloc[0]['n'])
  assert int((q[gene]>0).sum())==int(ref.iloc[0].n_detected)
  checks.append([ds,g,gene,len(q),int((q[gene]>0).sum()),True])
OUT.mkdir(parents=True)
z.to_csv(OUT/'cell_evidence.csv',index=True)
pd.DataFrame(checks,columns=['dataset','group','gene','n','detected','agrees_with_existing_summary']).to_csv(OUT/'reconciliation.csv',index=False)
def summarize(frame,keys):
 rows=[]
 for key,q in frame.groupby(keys,dropna=False):
  if not isinstance(key,tuple): key=(key,)
  r=dict(zip(keys,key));r.update(n=len(q),units=q.sample_batch.nunique())
  for name in definitions:
   r[name+'_n']=int(q[name].sum());r[name+'_pct']=100*q[name].mean()
   r[name+'_positive_units']=q.loc[q[name],'sample_batch'].nunique()
  for name in scorecols: r[name+'_median']=q[name].median()
  rows.append(r)
 return pd.DataFrame(rows)
summarize(z,['dataset','working_cluster']).to_csv(OUT/'by_source_group.csv',index=False)
summarize(z,['dataset','sample_batch','working_cluster']).to_csv(OUT/'by_sample_group.csv',index=False)
summarize(z,['working_cluster']).to_csv(OUT/'by_group.csv',index=False)
# Leave the previously documented dominant source unit out of descriptive tallies only.
no37=z[z.sample_batch.ne('GSE314596_sample37')]
summarize(no37,['dataset','working_cluster']).to_csv(OUT/'without_sample37_descriptive.csv',index=False)
manifest=[dict(input=k,path=str(p),sha256=pre[k],post_same=sha(p)==pre[k]) for k,p in paths.items()]
assert all(r['post_same'] for r in manifest)
(OUT/'receipt.json').write_text(json.dumps(dict(scope='EXISTING_COUNTS_CODETECTION_ONLY_NO_NEW_SCORES',definitions=definitions,detection='saved counts > 0, not protein positivity or candidate selection',frozen_cells=16323,candidate=127,supporting=473,checked_source_group_gene_rows=len(checks),inputs=manifest),indent=2),encoding='utf-8')
pd.DataFrame([dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in OUT.iterdir() if p.is_file()]).to_csv(OUT/'output_manifest.csv',index=False)
print(summarize(z[z.dataset.eq('GSE314596')],['working_cluster'])[['working_cluster','n','units','TCF7_IL7R_n','TCF7_IL7R_GZMK_HLADRB1_n','TCF7_IL7R_GZMK_HLADRB1_pct','TCF7_IL7R_GZMK_HLADRB1_positive_units']].to_string(index=False))
print('SAMPLE10 DETAILS (group 10):')
print(pd.read_csv(OUT/'by_sample_group.csv').query("working_cluster == 'SNN_WORK_10'")[[ 'sample_batch','n','TCF7_IL7R_n','TCF7_IL7R_GZMK_HLADRB1_n']].to_string(index=False))
print('READ_ONLY_RECONCILIATION_PASS',len(checks))
