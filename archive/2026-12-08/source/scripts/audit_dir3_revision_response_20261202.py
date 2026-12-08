"""Read-only checks of revised Direction 3 deliverables; writes an isolated audit receipt."""
from pathlib import Path
import hashlib
import itertools
import json
import math
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / 'results/DIRECTION3_CLONE_AND_SYMPTOM_IL7R_20261202_v1/tables'
OUT = ROOT / 'reports/方案三克隆与临床独立复核_20261202_v1'

def p_t_df4(t):
    z = abs(t) / math.sqrt(t*t + 4)
    return 1 - 1.5*z + 0.5*z**3

# Synthetic verification before reading research-derived tables.
assert p_t_df4(0) == 1
assert abs(p_t_df4(2.7764451051977987) - .05) < 1e-10
assert np.array(list(itertools.product([-1, 1], repeat=5))).shape == (32, 5)

sources = [TAB / 'T3B2_PerPatient_IL7_Deltas_GSE309462_GSE253903.csv',
           ROOT / 'results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_library_design_v1.csv',
           TAB / 'T3A2_Kitagawa_Decomposition_PerPatient.csv',
           TAB / 'T3A3_CloneSize_Architecture_PerPatient.csv',
           TAB / 'T3B4_Deconfounded_Unbiased_IL7_PerPatient.csv']
patient, design, decomp, architecture, scores = [pd.read_csv(x) for x in sources]
subset = patient[patient.cohort.str.startswith('GSE253903')]
for _, row in subset.iterrows():
    for field, state in [('n_Early', 'Candidate'), ('n_GZMK', 'Reference')]:
        expected = design.loc[design.library_id.eq(row.patient+'__'+state), 'n_cells'].item()
        assert row[field] == expected
counts = subset.drop_duplicates('patient')[['n_Early', 'n_GZMK']].sum().to_dict()
gz = decomp[decomp.entry.eq('Strict_RNA_CD8') & decomp.gene_or_score.eq('log_GZMK')]
d = gz.contrib_plasticity.to_numpy()
se = d.std(ddof=1)/math.sqrt(len(d))
signs = np.array(list(itertools.product([-1, 1], repeat=len(d))))
p_flip = float((np.abs((signs*d).mean(axis=1)) >= abs(d.mean())-1e-12).mean())
paired = architecture[architecture.entry.eq('Strict_RNA_CD8') & architecture.PID.isin(['B','C','D','F'])]
means = paired.groupby('size_bin')[['pct_Early_Any4','pct_Cyto_Pos']].mean()

# Theoretical whole-library binomial SD / expected total. The production code
# samples pathway genes only; these are precision diagnostics, not observed totals.
libs = scores.drop_duplicates(['cohort','patient']).copy()
libs['target'] = libs[['lib_Early','lib_Ref']].min(axis=1)
libs['large'] = libs[['lib_Early','lib_Ref']].max(axis=1)
libs['relative_sd_percent'] = 100*np.sqrt((1-libs.target/libs.large)/libs.target)
precision = libs.groupby('cohort').agg(min_target=('target','min'),
    max_target=('target','max'), max_relative_sd_percent=('relative_sd_percent','max'))
receipt = {
    'scope':'Read-only small-table checks; no labels, thresholds, or analysis outputs changed.',
    'versions':{'numpy':np.__version__, 'pandas':pd.__version__},
    'GSE253903_all_exported_counts_match_frozen_library_design':True,
    'GSE253903_unique_patient_totals':counts,
    'GZMK_from_rounded_per_patient_table':{'n':len(d),'mean_contribution':float(d.mean()),
        'paired_t_p':p_t_df4(float(d.mean()/se)), 'two_sided_sign_flip_p':p_flip,
        'sign_flip_minimum_for_five_nonzero_same_sign_pairs':2/32,
        't_model_95_percent_CI':[float(d.mean()-2.7764451051977987*se),float(d.mean()+2.7764451051977987*se)],
        'n_weighted_negative':int((d<0).sum()),
        'n_equal_clone_negative':int((gz.within_clone_plasticity_eqclone<0).sum()),
        'n_depth_adjusted_beta_negative':int((gz.within_clone_FE_depth_adj_beta<0).sum())},
    'four_patient_architecture_means':means.to_dict(orient='index'),
    'hypothetical_whole_library_binomial_precision':precision.to_dict(orient='index'),
    'precision_scope':'Not an empirical binomial-versus-hypergeometric score comparison; total SD does not bound all pathway score differences.',
    'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources}}
OUT.mkdir(parents=True, exist_ok=True)
dest = OUT / '修订验收数字_20261202.json'
assert not dest.exists(), 'Keep previous audit receipt; choose a new version.'
dest.write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in receipt.items() if k!='source_sha256'},ensure_ascii=False,indent=2))
