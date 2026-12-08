"""Independent export, marker-summary, membership and delivery checks; no scientific refit."""
from pathlib import Path
import json,hashlib,re
import numpy as np
import pandas as pd
from PIL import Image
import pymupdf as fitz
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_SEPARATION_DIAG_v1/run01';D=RUN/'remote';P=ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote';R=ROOT/'reports/罗论文分离原因诊断_20261023_v1';F=ROOT/'results/figures/LUO_SEPARATION_DIAG_v1'
checks=[]
def check(ok,name):
 if not bool(ok):raise AssertionError(name)
 checks.append(name)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
cfg=json.loads((RUN/'config.json').read_text(encoding='utf-8'));pre=json.loads((D/'preflight.json').read_text());done=json.loads((D/'diagnostic_complete.json').read_text())
check(pre['status']=='PREFLIGHT_PASS' and pre['real_research_input_read']==False,'synthetic_preflight_not_real_data')
for phase in ['preflight','analysis']:check(json.loads((D/f'{phase}_exit.json').read_text())['exit_code']==0,phase+'_exit0')
for n,h in pre['code_hashes'].items():check(sha(D/n)==h,'executed_preflight_binding_'+n)
check(sha(RUN/'config.json')==sha(D/'config.json'),'local_remote_frozen_config')
for item in json.loads((RUN/'parent_manifest.json').read_text()):check(sha(P/item['name'])==item['sha256'],'parent_local_unchanged_'+item['name'])
for item in json.loads((RUN/'collection_receipt.json').read_text())['manifest']:check(sha(D/item['name'])==item['sha256'],'collected_hash_'+item['name'])
markers=json.loads((D/'markers_complete.json').read_text());check(markers['source_sha256_before']==markers['source_sha256_after']=='691461d12906bd5c969ac31211fe2fcb16543c929bad5cc8a06444ec2d12fa0d','parent_RDS_unchanged_remote_receipt')
check(markers['statistical_significance_tested']==False,'descriptive_not_significance')
ctx=pd.read_csv(P/'cell_comparison.csv',keep_default_na=False).set_index('barcode',drop=False);check(len(ctx)==16323 and ctx.index.is_unique and ctx.new_cluster.nunique()==13,'fixed_16323_13_labels')
um=pd.read_csv(D/'umap_metrics.csv');check(len(um)==38 and sum(um.kind=='global')==6 and sum(um.group_field=='dataset')==4 and sum(um.group_field=='sample_batch')==28,'all_38_predefined_embeddings')
check(set(um.loc[um.kind=='global','id'])=={x['id'] for x in cfg['umap_runs']},'six_fixed_presets_only')
for row in um.itertuples():
 z=pd.read_csv(D/'embeddings'/f'{row.id}.csv').set_index('barcode');expected=ctx if row.kind=='global' else ctx[ctx[row.group_field]==row.group]
 check(z.index.tolist()==expected.index.tolist(),row.id+'_exact_membership_and_order')
 check(len(z)==row.n_cells and np.isfinite(z.to_numpy()).all(),row.id+'_finite_and_denominator')
 for c in ['same_new_cluster','same_dataset','same_sample_batch','cosine_highdim_k20_recall']:check(0<=getattr(row,c)<=1,row.id+'_'+c+'_bounded')
 check(-1<=row.cluster_silhouette<=1,row.id+'_silhouette_bounded')
baseline=pd.read_csv(D/'embeddings/Harmony_n30_d03.csv').iloc[:,1:].to_numpy();old=pd.read_csv(P/'new_umap_coordinates.csv').iloc[:,1:].to_numpy()
maxerr=float(np.max(np.abs(baseline-old)));check(maxerr<1e-6,'baseline_reproduces_parent_coordinates_directly')
receipts=json.loads((D/'embedding_receipts.json').read_text());check(len(receipts)==38 and all(x['receipt']['numba_threads']==1 for x in receipts),'single_numba_thread_each_embedding')
groups=pd.read_csv(D/'group_manifest.csv');check(sum(groups.group_field=='dataset')==5 and sum(groups.group_field=='sample_batch')==49,'all_sources_samples_enumerated')
skip=pd.read_csv(D/'subset_embedding_skips.csv')
for field,n in [('dataset',100),('sample_batch',200)]:
 counts=ctx.groupby(field).size();check(set(um.loc[um.group_field==field,'group'])==set(counts[counts>=n].index),field+'_embedding_threshold_applied_to_all')
 check(set(skip.loc[skip.group_field==field,'group'])==set(counts[counts<n].index),field+'_skips_complete')
within=pd.read_csv(D/'within_group_highdim_metrics.csv');check(len(within)==108,'both_spaces_all_54_groups')
for row in within.itertuples():
 sub=ctx[ctx[row.group_field]==row.group];size=sub.groupby('new_cluster').size();valid=size[size>=5]
 check(row.n_cells==len(sub) and row.k==min(20,len(sub)-1),f'{row.group}_{row.space}_group_size_k')
 expected_na=valid.sum()<50 or len(valid)<2;check(pd.isna(row.cluster_silhouette)==expected_na,f'{row.group}_{row.space}_silhouette_NA_reason')
 check(pd.isna(row.same_new_cluster)==(len(sub)==1),f'{row.group}_{row.space}_neighbor_NA_reason')
alladj=pd.read_csv(D/'all_cluster_adjacency.csv');pairs=pd.read_csv(D/'adjacent_pairs.csv');check(len(alladj)==78,'all_13_choose_2_pairs')
bridge=.5*(alladj.edges_a_to_b/(20*alladj.n_a)+alladj.edges_b_to_a/(20*alladj.n_b));check(np.allclose(bridge,alladj.bridge_fraction,atol=1e-14),'adjacency_independent_directional_formula')
check(pairs[['cluster_a','cluster_b']].equals(alladj.head(8)[['cluster_a','cluster_b']]),'top8_pair_order')
a=pd.read_csv(D/'adjacent_marker_all_genes.csv');summ=pd.read_csv(D/'adjacent_marker_summary.csv').set_index('pair_id');unit=pd.read_csv(D/'sample_cluster_pseudobulk_units.csv');panel=pd.read_csv(D/'adjacent_panel_by_batch.csv')
expectedunits=ctx.groupby(['sample_batch','new_cluster','dataset']).size().sort_index();actual=unit.set_index(['sample_batch','new_cluster','dataset']).cells.sort_index();check(expectedunits.equals(actual),'pseudobulk_unit_membership_counts')
expr=pd.read_csv(P/'cell_marker_expression.csv').set_index('barcode');check(expr.index.equals(ctx.index),'expression_barcode_order')
qc=pd.read_csv(D/'adjacent_depth_summary.csv').set_index('pair_id')
for pair in pairs.itertuples():
 b=a[a.pair_id==pair.pair_id].set_index('gene');check(len(b)==13777 and b.index.is_unique,pair.pair_id+'_all_genes_unique')
 ua=unit[(unit.new_cluster==pair.cluster_a)&(unit.cells>=10)];ub=unit[(unit.new_cluster==pair.cluster_b)&(unit.cells>=10)];matched=set(ua.sample_batch)&set(ub.sample_batch)
 check(int(summ.loc[pair.pair_id,'matched_batches'])==len(matched),pair.pair_id+'_matched_batch_count')
 check(set(panel.loc[panel.pair_id==pair.pair_id,'sample_batch'])==matched,pair.pair_id+'_matched_batch_identity')
 passed=(len(matched)>=3)&(b.median_delta_log2CPM.abs()>=.5)&(b.same_direction_fraction>=.75)&(b[['pct_a','pct_b']].max(axis=1)>=.1)
 check(passed.equals(b.descriptive_filter_pass),pair.pair_id+'_independent_descriptive_filter')
 check((b.pct_a.between(0,1)&b.pct_b.between(0,1)&b.same_direction_fraction.between(0,1)).all(),pair.pair_id+'_fractions_bounded')
 check(int((passed&~b.ribosomal_mitochondrial).sum())==int(summ.loc[pair.pair_id,'non_ribo_mito_genes_passing']),pair.pair_id+'_nontechnical_summary')
 check(int((passed&b.panel_gene).sum())==int(summ.loc[pair.pair_id,'panel_genes_passing']),pair.pair_id+'_panel_summary')
 check(np.array_equal(b.ribosomal_mitochondrial.to_numpy(),b.index.str.match(r'^(RPL|RPS|MT-)')),pair.pair_id+'_technical_gene_flag')
 for gene,vals in panel[panel.pair_id==pair.pair_id].groupby('gene'):
  med=vals.delta_log2CPM.median();direction=(np.sign(vals.delta_log2CPM)==np.sign(med)).mean()
  check(abs(med-b.loc[gene,'median_delta_log2CPM'])<1e-10,pair.pair_id+'_'+gene+'_paired_median')
  check(abs(direction-b.loc[gene,'same_direction_fraction'])<1e-10,pair.pair_id+'_'+gene+'_paired_direction')
 for side,label in [('a',pair.cluster_a),('b',pair.cluster_b)]:
  sub=ctx[ctx.new_cluster==label];observed=b.loc[expr.columns,'pct_'+side]
  check(np.allclose((expr.loc[sub.index]>0).mean(),observed,atol=1e-12),pair.pair_id+'_'+side+'_independent_panel_detection')
  for field in ['nCount','nFeature']:check(abs(pd.to_numeric(sub[field+'_RNA']).median()-qc.loc[pair.pair_id,f'median_{field}_{side}'])<1e-10,pair.pair_id+'_'+side+'_'+field+'_median')
co=pd.read_csv(D/'marker_neighbor_coherence.csv');check((expr.CD4==0).all() and co[co.gene=='CD4'].neighbor_mean_absolute_z_difference.isna().all(),'CD4_zero_variance_NA_not_missing_gene')
check(sha(ROOT/'references/403007220014_罗仁飞_学位论文.pdf')=='a78aec5518e0b0bcfda885fe3297b63a724f19bf17dad0b5ac69f21d74bf15f8','Luo_PDF_source_preserved')
manifest=json.loads((R/'figure_manifest.json').read_text(encoding='utf-8'));check(len(manifest)==24,'12_png_and_12_pdf')
for item in manifest:
 p=Path(item['path']);check(sha(p)==item['sha256'],'figure_hash_'+p.name)
 if p.suffix=='.png':
  with Image.open(p) as im:check(im.width>=2000 and im.height>=1000,'image_size_'+p.name)
 else:
  with fitz.open(p) as doc:check(len(doc)==1 and len(doc[0].get_text())>100,'pdf_readable_'+p.name)
page=(R/'00_原因诊断与对照图.html').read_text(encoding='utf-8')
for link in re.findall(r'(?:src|href)="([^"]+)"',page):
 if link=='交付核验回执.json':continue  # This receipt is created only after all checks pass.
 if not link.startswith(('https:','http:','#')):check((R/link).resolve().exists(),'html_link_'+link)
for pmc in ['PMC7318784','PMC7641189','PMC9286288','PMC11446450']:
 d=json.loads((R/'literature'/f'{pmc}.json').read_text(encoding='utf-8'));check(d['available'] and not d['truncated'] and len(d['full_text'])>5000,'full_main_text_'+pmc)
result=dict(status='DELIVERY_QA_PASS',checks=len(checks),items=checks,baseline_max_absolute_difference=maxerr,scope='Membership, fixed configuration, hashes, independent descriptive marker summaries and paired contrasts, PDF/image/link integrity. Does not certify biological identities or absence of overcorrection.')
(R/'交付核验回执.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8');print(json.dumps({k:result[k] for k in ['status','checks','baseline_max_absolute_difference']}))
