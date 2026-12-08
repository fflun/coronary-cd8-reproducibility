"""LUO_UMAP_SEPARATION_v1: build frozen run directory, config and staged inputs (local only)."""
from pathlib import Path
import json, hashlib, shutil
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
for p in ['logs', 'administrative_before', 'remote', 'inputs']:
    (RUN / p).mkdir(parents=True, exist_ok=True)


def sha(p):
    with open(p, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


ctx_path = ROOT / 'results/LUO_AUTHOR_CODE_RUN_v1/run01/remote/cell_context.csv'
pat_path = ROOT / 'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/full_cd8/cell_values_scores.csv.gz'
ctx = pd.read_csv(ctx_path, keep_default_na=False, low_memory=False)
assert len(ctx) == 16323 and ctx.barcode.is_unique

# Pre-compute pooled batch column (<20 cells merged per dataset as approved in B5)
bc_counts = ctx.groupby('sample_batch')['barcode'].transform('size')
ctx['harmony_batch_pooled20'] = ctx['sample_batch'].where(bc_counts >= 20, ctx['dataset'] + '_lt20_pooled')

cells = ctx[['barcode', 'dataset', 'sample_batch', 'harmony_batch_pooled20', 'new_cluster', 'working_cluster',
             'nCount_RNA', 'nFeature_RNA', 'scrublet_score_available', 'scrublet_score',
             'scrublet_high_gt_0_2']].copy()
cells.to_csv(RUN / 'inputs/cells.csv', index=False)

pat = pd.read_csv(pat_path, usecols=['cell_key', 'patient', 'sampleID'])
assert len(pat) == 13330 and pat.cell_key.is_unique
assert set(pat.cell_key) == set(ctx.barcode[ctx.dataset == 'GSE314596'])
pat.to_csv(RUN / 'inputs/patients.csv', index=False)

state_map_7 = {
    'LUO_V1_C7': 'TCF7hi_Naive_like',
    'LUO_V1_C0': 'GZMK_Tem',
    'LUO_V1_C1': 'GZMK_Tem',
    'LUO_V1_C3': 'GZMK_Tem',
    'LUO_V1_C9': 'GZMK_Tem',
    'LUO_V1_C2': 'IL7R_Cytotoxic',
    'LUO_V1_C5': 'IL7R_Cytotoxic',
    'LUO_V1_C6': 'HLAII_Activated',
    'LUO_V1_C8': 'Terminal_Cytotoxic',
    'LUO_V1_C11': 'Cycling',
    'LUO_V1_C12': 'IFN_Response',
    'LUO_V1_C4': 'Source_Undetermined',
    'LUO_V1_C10': 'Source_Undetermined',
}
state_map_8_c9sep = dict(state_map_7, LUO_V1_C9='Memory_Effector_Boundary_C9')
assert set(state_map_7) == set(ctx.new_cluster)

dissociation = [
    'FOS', 'FOSB', 'JUN', 'JUNB', 'JUND', 'ATF3', 'EGR1', 'EGR2', 'EGR3', 'EGR4',
    'NR4A1', 'NR4A2', 'NR4A3', 'IER2', 'IER3', 'IER5', 'IER5L', 'DUSP1', 'DUSP2', 'DUSP5',
    'ZFP36', 'ZFP36L1', 'PPP1R15A', 'BAG3', 'SOCS3', 'CEBPD', 'GADD45A', 'GADD45B', 'GADD45G',
    'KLF4', 'KLF6', 'DDIT3', 'DDIT4', 'HSPH1', 'HSPB1', 'HSPD1', 'HSPE1', 'HSP90AA1', 'HSP90B1',
    'HSPA1A', 'HSPA1B', 'HSPA2', 'HSPA5', 'HSPA6', 'CRYAB', 'SERPINH1', 'MT1G', 'MT1E', 'MT1X', 'MT2A'
]

cfg = dict(
    task='LUO_UMAP_SEPARATION_v1',
    date='2026-10-26',
    authorization='User approved artifact 罗方法迁移与UMAP分离方案_v1.md and instructed 继续 on 2026-10-26',
    parent='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01',
    source='/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds',
    source_sha256='691461d12906bd5c969ac31211fe2fcb16543c929bad5cc8a06444ec2d12fa0d',
    adt_cache='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds',
    adt_cache_sha256='1321f6d43947d21f5fffbaac81eaff377945d788c527de2a9edee1f03ea7c3af',
    adt_source_sha256='f7803eb404cbed5eb8941a06d068da58f084a104db80a17e6ec3e8df2465ff89',
    tcell_parent='/home/data/t130627/coronary_Tcell/atlas/objects/atlas_Tcells_annotated.rds',
    tcell_parent_md5='b67b6fb6eb175330897497dd49b8ee6e',
    tcell_reviewed_csv='/home/data/t130627/coronary_Tcell/atlas/results/tables/atlas_T_reviewed_v1_cell_labels.csv',
    tcell_reviewed_md5='1da6591667cbf9b2324cbf12e2cc93f6',
    python='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python',
    versions=dict(Seurat='5.6.0', harmony='2.0.5', umap='0.5.12', uwot='0.2.4'),
    seed=20260827,
    isotypes=['Rat.IgG1.lambda', 'Hamster.IgG', 'Mouse.IgG2a', 'Mouse.IgG1', 'Mouse.IgG2b',
              'Rat.IgG1.k', 'Rat.IgG2a', 'Rat.IgG2c', 'Rat.IgG2b'],
    qc=dict(
        percent_mt_max={'GSE314596': 20.0, 'default': 15.0},
        scrublet_flag_field='scrublet_high_gt_0_2',
        heterotypic_rna=dict(
            B=dict(
                genes=['MS4A1', 'CD79A', 'CD79B', 'CD19', 'BANK1', 'CD22', 'JCHAIN', 'MZB1',
                       'IGKC', 'IGHM', 'IGHG1', 'IGHA1', 'IGLC2', 'IGLC3'],
                required_any=['MS4A1', 'CD79A', 'CD79B', 'CD19', 'BANK1', 'CD22'],
                min_genes=2, min_umi=3),
            myeloid=dict(
                genes=['LYZ', 'CST3', 'S100A8', 'S100A9', 'CD14', 'C1QA', 'C1QB', 'C1QC',
                       'CD68', 'FCN1', 'CSF1R', 'MS4A7', 'MARCO'],
                required_any=['LYZ', 'S100A8', 'S100A9', 'CD14', 'C1QA', 'C1QB', 'C1QC', 'CD68', 'FCN1', 'CSF1R', 'MARCO'],
                min_genes=2, min_umi=4),
            stromal_endo=dict(
                genes=['COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM', 'ACTA2', 'MYH11', 'TAGLN', 'VWF', 'CDH5', 'CLDN5'],
                required_any=['COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM', 'MYH11', 'VWF', 'CDH5', 'CLDN5'],
                min_genes=2, min_umi=3),
            rbc=dict(
                genes=['HBB', 'HBA1', 'HBA2'],
                required_any=['HBB', 'HBA1', 'HBA2'],
                min_genes=2, min_umi=5),
            platelet=dict(
                genes=['PPBP', 'PF4', 'GP9', 'ITGA2B'],
                required_any=['PPBP', 'PF4', 'GP9'],
                min_genes=2, min_umi=3),
        ),
        adt_gse314596=dict(
            min_adt_umi=50,
            cd4_dominant=dict(cd4_min_clr=1.5, cd8a_max_clr=1.0),
            b_doublet=dict(cd19_min_clr=1.5, ms4a1_min_clr=1.5),
            myeloid_doublet=dict(cd14_min_clr=2.0, itgam_min_clr=1.5),
        ),
        total_removal_cap=0.10,
        single_rule_pause=0.05,
        rationale=(
            'scDblFinder is not installed on staru06-server and running artificial-doublet simulation on pre-sorted '
            'CD8-only subsets without whole-tissue capture libraries creates false homotypic CD8+CD8 doublets '
            '(documented in cell_context.csv real_DF_impact=UNRESOLVED_CAPTURE_LOADING). Therefore we reuse whole-library '
            'Scrublet flags on GSE314596 + whole-library DoubletFinder singlets on GSE184073 + recomputed percent.mt + '
            'explicit multi-gene RNA & CITE-seq ADT heterotypic doublet/lineage gates. PECAM1 excluded from endothelial '
            'gate because CD31+ naive CD8 T cells physiologically express PECAM1.'
        ),
    ),
    mask=dict(
        regex=[
            '^MT-', '^MTRNR', '^RP[SL][0-9]', '^RPLP', '^RPSA$',
            '^HB(A1|A2|B|D|E1|G1|G2|M|Q1|Z)$',
            '^IG[HKL][VDJC]', '^IGH[GAMDE]', '^IGLL',
            '^TR[ABGD][VJ][0-9]', '^TRDC$', '^TRGC[12]$',
            '^HSPA', '^HSP90', '^HSPB', '^HSPD', '^HSPE', '^HSPH', '^DNAJ', '^TTTY'
        ],
        genes=sorted(set(dissociation + [
            'JCHAIN', 'MZB1', 'CD79A', 'CD79B', 'MS4A1', 'FCRL5', 'POU2AF1', 'TNFRSF17',
            'S100B', 'TYROBP', 'FABP4', 'CFD', 'MGP', 'CLDN5', 'VWF', 'MYH11', 'APOE', 'APOA1',
            'XIST', 'TSIX', 'JPX', 'FTX', 'RPS4Y1', 'RPS4Y2', 'DDX3Y', 'UTY', 'USP9Y',
            'KDM5D', 'EIF1AY', 'ZFY', 'TXLNGY', 'NLGN4Y', 'PRKY',
            'MALAT1', 'NEAT1', 'KCNQ1OT1', 'MEG3', 'MIAT'
        ])),
        scope='masked ONLY from VariableFeatures candidate pool; full 13,777-gene RNA matrix preserved for scoring & markers',
    ),
    xds_min_cells=200,
    arms=dict(
        A1_QC=dict(hvg='pooled_unmasked', n=2000, batch_col='sample_batch'),
        A2_QC_MASK=dict(hvg='pooled_masked', n=2000, batch_col='sample_batch'),
        A3_QC_MASK_XDS2000=dict(hvg='dataset_masked', n=2000, batch_col='harmony_batch_pooled20'),
        A4_QC_MASK_XDS3000=dict(hvg='dataset_masked', n=3000, batch_col='harmony_batch_pooled20'),
    ),
    upstream=dict(
        scale_max=10, pcs=30, theta=2, sigma=0.1, lambda_=1, max_iter=20,
        k=20, prune=1.0 / 15.0, resolutions=[0.6, 2.0]
    ),
    wnn=dict(
        rna_arm='A3_QC_MASK_XDS2000',
        adt_pcs=20,
        adt_harmony_batch='sample_batch',
        k_nn=20,
        resolution=0.6,
        umap_min_dist=[0.1, 0.3],
    ),
    umap=dict(
        n_neighbors=30, metric='cosine', n_epochs=500, learning_rate=1.0, spread=1.0,
        repulsion_strength=1.0, negative_sample_rate=5, set_op_mix_ratio=1.0,
        local_connectivity=1.0, init='spectral'
    ),
    umap_min_dist=[0.3, 0.1],
    tmap=dict(
        scope='atlas_Tcells_annotated.rds reviewed keep_for_subtype_analysis==TRUE minus QC-excluded CD8 cells',
        hvg='dataset_masked', n=2000, pcs=30, batch_col='harmony_batch_pooled20',
        resolution=0.8, min_dist=[0.3, 0.1]
    ),
    state_map_7=state_map_7,
    state_map_8_c9sep=state_map_8_c9sep,
    state_majority=0.50,
    resources=dict(cpu_total=4, umap_workers=2, harmony_cores=4, memory_GiB=48),
    proteins=[
        'CD45RA', 'CD45RO', 'CCR7.1', 'SELL.1', 'IL7R.1', 'CD27.1', 'CD28.1', 'FAS.1', 'CD44.1',
        'KLRG1.1', 'B3GAT1.1', 'CX3CR1.1', 'PDCD1.1', 'TIGIT.1', 'HAVCR2.1', 'LAG3.1',
        'CD38.1', 'HLA-DR', 'HLAII', 'CD69.1', 'ITGAE.1', 'CXCR3.1', 'CXCR6.1',
        'KLRB1.1', 'KLRD1.1', 'FCGR3A.1', 'NCAM1.1', 'CD8A.1', 'CD4.1', 'CD3D.1',
        'TCR.alpha.beta', 'TCR.gamma.delta', 'CD19.1', 'MS4A1.1', 'CD14.1', 'ITGAM.1',
        'CCR5.1', 'CD2.1', 'CD7.1', 'SLAMF6.1', 'CXCR5.1', 'ICOS.1', 'ENTPD1.1', 'TNFRSF9.1', 'IL2RB.1'
    ],
    dispersion_proteins=[
        'CD45RA', 'CD45RO', 'CCR7.1', 'SELL.1', 'IL7R.1', 'CD27.1', 'CD28.1', 'FAS.1',
        'CD44.1', 'KLRG1.1', 'B3GAT1.1', 'CX3CR1.1', 'PDCD1.1', 'HLA-DR', 'CD38.1'
    ],
    gating=dict(
        markers=['CD45RA', 'CD45RO', 'CCR7.1', 'FAS.1', 'PDCD1.1'],
        min_patient_cells=50,
        min_separation_sd=1.0,
        note='per-patient cluster-blind 2-component GMM on CLR; fallback to pooled bimodal valley if patient n<50; operational'
    ),
    contrasts=[
        ['LUO_V1_C7', 'REST'],
        ['LUO_V1_C9', 'LUO_V1_C1'],
        ['LUO_V1_C9', 'LUO_V1_C0'],
        ['LUO_V1_C9', 'LUO_V1_C7'],
        ['LUO_V1_C3', 'LUO_V1_C1'],
        ['LUO_V1_C8', 'REST'],
        ['LUO_V1_C2', 'LUO_V1_C5'],
    ],
    contrast_min_cells=10,
    key_rna=[
        'TCF7', 'LEF1', 'SELL', 'CCR7', 'IL7R', 'CD44', 'MAL', 'ACTN1', 'TPT1',
        'GZMK', 'NKG7', 'CCL5', 'GZMA', 'GZMB', 'PRF1', 'GNLY', 'FGFBP2', 'FCGR3A', 'CX3CR1', 'KLRD1', 'KLRG1',
        'HLA-DRA', 'HLA-DRB1', 'CD74', 'PDCD1', 'TOX', 'HAVCR2', 'TIGIT', 'LAG3',
        'ZNF683', 'ITGAE', 'CXCR6', 'KLRB1', 'SLC4A10', 'TRDC',
        'MKI67', 'TOP2A', 'IFIT1', 'ISG15', 'MX1',
        'FOS', 'JUN', 'ATF3', 'NR4A1', 'NR4A3', 'HSPA1A', 'HSPA2', 'DDIT3',
        'MACF1', 'TTN', 'PDE4DIP', 'MALAT1', 'NEAT1', 'MS4A1'
    ],
    main_arm_rule=(
        'Among A1-A4, eligible if median protein relative dispersion <= A0_BASE and |rho(PC1,nFeature)| < A0_BASE '
        'and cross-batch marker median correlation >= A0_BASE - 0.02; pick arm with lowest protein relative dispersion '
        '(tie-break: higher 30D state silhouette). If none eligible, keep A0_BASE coordinates with state colouring.'
    ),
    red_lines=[
        'no UMAP coordinate cropping',
        'no post-hoc visual bridge-cluster deletion',
        'no supervised UMAP disguised as unsupervised',
        'no mixing CD4 cells into CD8-only map',
        'no seed or parameter shopping'
    ]
)

(RUN / 'config.json').write_text(json.dumps(cfg, ensure_ascii=False, indent=2), encoding='utf-8')
for name in ['AGENTS.md', 'PROJECT_CURRENT.md', 'STATUS.md']:
    dst = RUN / 'administrative_before' / name
    if not dst.exists():
        shutil.copy2(ROOT / name, dst)
man = [dict(path=str(p.relative_to(ROOT)), sha256=sha(p), bytes=p.stat().st_size) for p in [ctx_path, pat_path]]
(RUN / 'local_input_manifest.json').write_text(json.dumps(man, indent=2))
print('FROZEN CONFIG READY:', RUN / 'config.json')
print('Total cells:', len(cells), 'Raw batches:', cells.sample_batch.nunique(), 'Pooled20 batches:', cells.harmony_batch_pooled20.nunique())
