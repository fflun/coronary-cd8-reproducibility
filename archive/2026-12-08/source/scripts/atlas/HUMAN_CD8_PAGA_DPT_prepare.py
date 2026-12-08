"""Freeze implementation details and immutable inputs before any new graph results."""
import csv,json,hashlib,shutil,datetime
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_PAGA_DPT_01_v1';IN=RUN/'inputs';IN.mkdir(exist_ok=False)
def sha(p):return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
sources={
 'taskbook.txt':'reports/tasks/HUMAN-CD8-PAGA-DPT-01_authorized_drive_task_20261016.txt',
 'cells.csv':'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv',
 'features.csv':'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_full_gene_feature_inventory_v1.csv',
 'cluster_annotations.csv':'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_cluster_decisions_reviewed_v1.csv',
 'phaseB_freeze.json':'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_reviewed_v1_freeze.json',
 'programs_old.csv':'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_program_feature_coverage.csv',
 'gene_sets41.json':'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/inputs/gene_sets41.json',
 'leading_edge.csv':'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_leading_edge_genes_v1.csv',
 'definition.csv':'results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/inputs/definition.csv'}
protected=[]
for name,rel in sources.items():
 p=ROOT/rel;shutil.copy2(p,IN/name);protected.append(dict(path=rel,bytes=p.stat().st_size,sha256=sha(p)))
for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(ROOT/name,RUN/(name+'.start_snapshot'))
sets=json.loads((IN/'gene_sets41.json').read_text())
old=list(csv.DictReader((IN/'programs_old.csv').open(encoding='utf-8-sig')))
programs={x['program']:dict(genes=x['genes'].split(';'),method='reuse_frozen_score',column='score_'+x['program']) for x in old if x['program'] in ['memory_progenitor_associated','cytotoxic','exhaustion_associated']}
for name,key in [('MYC','HALLMARK_MYC_TARGETS_V1'),('central_memory','Central.memory'),('Tpex','Progenitor.exhausted')]:programs[name]=dict(genes=sets[key],method='mean_existing_RNA_log1pCP10K',source=key)
edges=list(csv.DictReader((IN/'leading_edge.csv').open(encoding='utf-8-sig')))
focus=['CD8+.EM','CD8+.cytotoxic','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_MYC_TARGETS_V1','REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION']
genes=sorted({r['gene'] for r in edges if r['pathway'] in focus}|{g for p in programs.values() for g in p['genes']})
display=sorted({r['gene'] for r in edges if r['pathway'] in focus})
cfg=dict(task='HUMAN-CD8-PAGA-DPT-01',authorized=True,drive_id='135Y5O49rfZtvr5pp6OKSM4zn1Epm2VIS',freeze_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),seed=253903,k_values=[15,30],pca_dims=30,metric='euclidean',neighbors_method='umap',neighbor_transformer='sklearn_exact',paga_model='v1.2',use_rna_velocity=False,display_thresholds=[.05,.10],exclude_C6_from_DPT=True,core_graph='induced_subgraph_of_same_k_global_graph_no_new_neighbor_search',diffmap_n_comps=15,dpt_n_dcs=10,dpt_n_branchings=0,root_state='1',root_basis='frozen IL7R/LTB mixed memory annotation; exploratory anchor, NOT pure naive',root_reference_k=15,root_quantiles=[.825,.875,.925],root_rule='largest non-C6 connected component containing C1; orient nontrivial DC1 positively to frozen memory score; DC2 max-absolute-coordinate cell positive (barcode tie); C1 DC1 80-95 percentile and DC2 5-95 percentile; choose unique closest cells to three DC1 target quantiles and median DC2, distances scaled by C1 IQR; if fewer than 3 eligible, use same 5-95 non-outlier region; if still fewer than 3, stop for root insufficiency, do not invent',roots_same_across_k=True,primary_figure='k15 root2 fixed before outcome; others complete',paths='positive-weight global PAGA C0-C5; shortest -log(weight) path C1 to each other state, lexicographic ties; no forced path to disconnected endpoints; no C6 bridge; paths are topology descriptions not DPT branches',window_width=.05,window_step=.01,window_closed='left-closed right-open; final window includes 1',kde='scipy gaussian_kde Scott bandwidth; reflect at 0/1 and renormalize numerical integral on 0-1 separately per group; constants/less than 2 values NA',loess=dict(engine='skmisc.loess',span=.5,degree=2,family='gaussian',surface='direct',iterations=1,grid_points=101,duplicates='average tied x with count weights; no jitter; fail -> NA reason'),scaling='raw frozen score or existing logdata; Z ddof1 and minmax computed over all non-C6 core once, never per path or root; constants raw retained and transformed NA',paga_path=dict(n_avg=50,normalize_to_zero_one=False,use_raw=False,group_order='topology path then within-state DPT; not guaranteed globally monotone',heatmap_pages_rows=20),workers=2,inner_threads=1,total_memory_gib=12,programs=programs,export_symbols=genes,contribution_genes=display,contribution_source=f'fixed union leading edges of {focus}',spliced_unspliced_used=False,clinical_analysis=False,DE_refit=False)
(IN/'config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'protected_inputs.json').write_text(json.dumps(protected,indent=2),encoding='utf-8')
(RUN/'input_manifest.json').write_text(json.dumps([dict(path=p.name,bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(IN.iterdir())],indent=2))
print(json.dumps(dict(inputs=len(sources),export_genes=len(genes),contribution_genes=len(display),programs=list(programs))))
