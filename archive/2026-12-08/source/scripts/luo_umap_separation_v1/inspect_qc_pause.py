"""Read-only diagnostic inspection of the Stage 1 QC cap pause on staru06-server."""
from pathlib import Path
import sys, json

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
sys.path.insert(0, str(ROOT / 'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN

REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UMAP_SEPARATION_v1/run01'

code = 'root=' + repr(REMOTE) + '\n' + r'''
from pathlib import Path
import json
import pandas as pd
import numpy as np

r = Path(root)
qc = pd.read_csv(r / 'cd8_qc_flags.csv.gz')
adt = pd.read_csv(r / 'gse314596_cd8_adt_clr.csv.gz')
rna = pd.read_csv(r / 'cd8_key_rna_lognorm.csv.gz', usecols=['barcode', 'MS4A1'])
by_cl = pd.read_csv(r / 'qc_exclusion_by_old_cluster_dataset.csv')

m = qc.merge(adt[['barcode', 'ADT_UMI', 'CLR_CD4.1', 'CLR_CD8A.1', 'CLR_CD3D.1', 'CLR_CD19.1', 'CLR_MS4A1.1', 'CLR_CD14.1', 'CLR_ITGAM.1']], on='barcode', how='left')
m = m.merge(rna, on='barcode', how='left')

rule_cols = [c for c in qc.columns if c.startswith('rule_')]
cl_breakdown = {}
for rc in rule_cols + ['any_exclude']:
    vc = qc.loc[qc[rc], 'old_cluster'].value_counts().head(6).to_dict()
    cl_breakdown[rc] = {k: int(v) for k, v in vc.items()}

gse = m[m.dataset == 'GSE314596']
b_flagged_gse = gse[gse.rule_het_rna_B]
cd4_flagged_gse = gse[gse.rule_adt_cd4_dominant]

quant_cols = ['CLR_CD4.1', 'CLR_CD8A.1', 'CLR_CD3D.1', 'CLR_CD19.1', 'CLR_MS4A1.1', 'CLR_CD14.1', 'CLR_ITGAM.1']
quants = {}
for c in quant_cols:
    quants[c] = {str(q): float(gse[c].quantile(q)) for q in [0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.98, 0.99, 0.995]}

# Check true bimodal CD4+CD8- vs CD8A low tail
cd4_diff_test = {}
for cd4_t, cd8_t in [(1.5, 1.0), (1.8, 0.8), (2.0, 0.8), (2.0, 0.6), (2.2, 0.8)]:
    ok = (gse.ADT_UMI >= 50) & (gse['CLR_CD4.1'] >= cd4_t) & (gse['CLR_CD8A.1'] < cd8_t)
    cd4_diff_test[f'cd4>={cd4_t}_cd8<{cd8_t}'] = int(ok.sum())

b_adt_check = dict(
    n_b_rna_flagged_gse=int(len(b_flagged_gse)),
    median_CLR_CD19_in_b_rna_flagged=float(b_flagged_gse['CLR_CD19.1'].median()),
    q95_CLR_CD19_in_b_rna_flagged=float(b_flagged_gse['CLR_CD19.1'].quantile(0.95)),
    median_CLR_MS4A1_in_b_rna_flagged=float(b_flagged_gse['CLR_MS4A1.1'].median()),
    q95_CLR_MS4A1_in_b_rna_flagged=float(b_flagged_gse['CLR_MS4A1.1'].quantile(0.95)),
    n_CLR_CD19_gt_1_2=int((gse['CLR_CD19.1'] >= 1.2).sum()),
    n_CLR_MS4A1_gt_1_2=int((gse['CLR_MS4A1.1'] >= 1.2).sum()),
    n_both_CD19_MS4A1_gt_1_0=int(((gse['CLR_CD19.1'] >= 1.0) & (gse['CLR_MS4A1.1'] >= 1.0)).sum()),
    n_MS4A1_rna_pos_in_all=int((m['MS4A1'] > 0).sum()),
)

out = dict(
    cl_breakdown=cl_breakdown,
    adt_quantiles_gse314596=quants,
    b_adt_check=b_adt_check,
    cd4_threshold_scan=cd4_diff_test,
    by_cluster_exclusion=by_cl.sort_values('n_excluded', ascending=False).head(15).to_dict(orient='records'),
)
print(json.dumps(out))
'''

try:
    raw = transport.request('inspect_qc_pause01', code, timeout=90)
except RuntimeError:
    d = RUN / 'logs/inspect_qc_pause01'
    rc = json.loads((d / '1_receipt.json').read_text())
    err = (d / '1_stderr.log').read_text(errors='replace')
    raw = (d / '1_stdout.log').read_bytes()
    assert rc['exit_code'] in (3221225477, 3221226356) and 'debug1: Exit status 0' in err
    json.loads(raw)

res = json.loads(raw)
(RUN / 'qc_pause_diagnostic.json').write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding='utf-8')
print(json.dumps(res, indent=2, ensure_ascii=False))
