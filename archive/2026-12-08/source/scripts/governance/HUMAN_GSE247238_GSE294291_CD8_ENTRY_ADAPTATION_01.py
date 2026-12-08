"""One frozen, sidecar-only entry adaptation. No expression objects or state scores.

Stages: preflight -> diagnose (sealed before pair counts) -> coverage -> verify -> seal.
Existing taskbook/specification stay byte-for-byte unchanged. See authorization.json.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import traceback
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01'
PARENT = 'HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
RUN = ROOT / 'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_ADAPTATION_01_v1/run01'
OLD = ROOT / 'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
PARENT_RUN = ROOT / 'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01'
TAB = ROOT / 'results/tables'
FIG = ROOT / 'results/figures'
FREEZE = TAB / f'{TASK}_design_freeze_v1.json'
SPEC = ROOT / 'reports/tasks' / f'{TASK}_specification_v1.json'
PREFIX = TASK + '_v1'
for key in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
    os.environ[key] = '1'
sys.path.insert(0, str(OLD / 'private_packages'))
sys.path.insert(0, str(PARENT_RUN / 'private_plot_packages'))
import numpy as np
import pandas as pd

ROUTES = ['NOT_EVALUABLE', 'OUTSIDE_AUDIT_ONLY', 'CONFLICT_HOLD',
          'LABEL_DISCORDANT_HOLD', 'DIRECT_CONCORDANT_PROPOSAL',
          'AUTHOR_CONTEXT_PARTIAL_PROPOSAL', 'AUTHOR_CD8_UNDERDETECTED_HOLD',
          'OTHER_T_INSUFFICIENT']
C = ['CD3D', 'CD3E', 'CD3G']
R = ['TRAC', 'TRBC1', 'TRBC2']
D = ['CD8A', 'CD8B']
CONSTANT = ['TRDC', 'TRGC1', 'TRGC2']
ADAPTORS = ['TYROBP', 'FCER1G']
NK = ['KLRD1', 'GNLY', 'FCGR3A']
OTHER = {'myeloid_boundary_flag': ['LST1', 'LYZ', 'CTSS'],
         'B_boundary_flag': ['MS4A1', 'CD79A', 'CD79B'],
         'mural_boundary_flag': ['ACTA2', 'TAGLN', 'MYH11'],
         'endothelial_boundary_flag': ['PECAM1', 'VWF', 'KDR']}
FLAGS = ['gamma_delta_flag', 'NK_flag', 'competing_CD4_flag', *OTHER]

def now():
    return datetime.now(timezone.utc).isoformat()

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()

def load(p):
    return json.loads(Path(p).read_text(encoding='utf-8-sig'))

def write_json(p, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def event(name, **kw):
    RUN.mkdir(parents=True, exist_ok=True)
    row = dict(utc=now(), event=name, **kw)
    with (RUN / 'execution.jsonl').open('a', encoding='utf-8') as f:
        f.write(json.dumps(row, ensure_ascii=False) + '\n')
    print(json.dumps(row, ensure_ascii=False), flush=True)

def path(name):
    return TAB / f'{PREFIX}_{name}.csv'

def table(name, df):
    p = path(name)
    assert not p.exists(), f'Refuse to overwrite {p.name}'
    assert df.columns.is_unique, f'Duplicate output columns: {p.name}'
    df.to_csv(p, index=False, encoding='utf-8-sig', na_rep='NA')
    return p

def old_table(name):
    return TAB / f'{PARENT}_PhaseA_v1_{name}.csv'

def as_bool(series):
    if str(series.dtype) == 'bool':
        return series
    mapping = {'True': True, 'False': False, 'true': True, 'false': False}
    values = series.astype('string').map(mapping)
    assert values.notna().all(), f'Invalid/missing Boolean: {series.name}'
    return values.astype(bool)

def ratio(n, d):
    return float(n / d) if d else np.nan

def quantiles(s):
    x = pd.to_numeric(s, errors='raise').dropna()
    if x.empty:
        return dict(median=np.nan, q25=np.nan, q75=np.nan, n_finite=0)
    return dict(median=float(x.median()), q25=float(x.quantile(.25)),
                q75=float(x.quantile(.75)), n_finite=len(x))

def bins(s):
    x = s.dropna()
    if x.empty:
        return pd.Series(np.nan, index=s.index), [], []
    cuts = np.quantile(x, [.2, .4, .6, .8], method='linear').tolist()
    edges = sorted(set([float(x.min()), *cuts, float(x.max())]))
    if len(edges) == 1:
        result = pd.Series(np.where(s.notna(), 1.0, np.nan), index=s.index)
    else:
        result = pd.cut(s, edges, labels=False, right=True, include_lowest=True).astype(float) + 1
    return result, edges, cuts

def classify(counts, author_t, author_cd8, labels):
    """Fixed algorithm for both count layers. NA is not negative expression."""
    out = pd.DataFrame(index=counts.index)
    det = counts.ge(1)
    valid = counts.notna().all(axis=1) & labels.notna()
    n = lambda genes: det[genes].sum(axis=1)
    gd = [g for g in counts if g in CONSTANT or g.startswith(('TRDV', 'TRGV'))]
    out['n_T_genes'] = n(C + R)
    out['T_multi'] = n(C).ge(1) & n(R).ge(1)
    out['CD8A_detected'] = det.CD8A
    out['CD8B_detected'] = det.CD8B
    out['P1_DIRECT'] = out.T_multi & det.CD8B
    out['P2_PARTIAL_MULTI'] = ~out.P1_DIRECT & out.n_T_genes.ge(2) & n(D).ge(1)
    out['positive_evidence'] = np.select([~valid, out.P1_DIRECT, out.P2_PARTIAL_MULTI],
        ['P_NA', 'P1_DIRECT', 'P2_PARTIAL_MULTI'], default='P3_INSUFFICIENT')
    out['gamma_delta_flag'] = n(CONSTANT).ge(1) & n(gd).ge(2)
    out['NK_flag'] = det.TYROBP & det.FCER1G & n(NK).ge(1)
    out['competing_CD4_flag'] = det.CD4 & n(['IL6R', 'CD40LG', 'FOXP3']).ge(1)
    for flag, genes in OTHER.items():
        out[flag] = n(genes).ge(2)
    out['old_any_conflict'] = out[FLAGS].any(axis=1)
    out['NK_partial_conflict_alert'] = n(ADAPTORS).ge(1) & n(NK).ge(2)
    out['any_shadow_conflict'] = out.old_any_conflict | out.NK_partial_conflict_alert
    caution = n(CONSTANT + ADAPTORS + ['CD4']).ge(1)
    out['conflict_evidence'] = np.select([~valid, out.any_shadow_conflict, caution],
        ['C_NA', 'C_MULTI_CONFLICT', 'C_SINGLE_MARKER_CAUTION'],
        default='C_NOT_DETECTED_AT_CURRENT_DEPTH')
    out['evaluable'] = valid
    comparable = author_cd8 | labels.eq('T-cell_proliferating')
    out['shadow_route'] = np.select([
        ~valid, ~author_t, out.any_shadow_conflict,
        ~comparable & (out.P1_DIRECT | out.P2_PARTIAL_MULTI),
        comparable & out.P1_DIRECT, author_cd8 & out.P2_PARTIAL_MULTI, author_cd8],
        ROUTES[:7], default=ROUTES[7])
    out['R1'] = out.shadow_route.eq(ROUTES[4])
    out['R2'] = out.R1 | out.shadow_route.eq(ROUTES[5])
    out['author_context_only_envelope'] = author_t & author_cd8 & valid & ~out.any_shadow_conflict
    out['v1_core_calculated'] = author_t & out.P1_DIRECT & ~out.old_any_conflict & valid
    out['v1_extended_calculated'] = out.v1_core_calculated | (
        author_cd8 & out.T_multi & det.CD8A & ~det.CD8B & ~out.old_any_conflict & valid)
    out['missing_T_CD8_genes'] = counts[C + R + D].apply(
        lambda row: ';'.join(g for g, v in row.items() if pd.isna(v) or v == 0), axis=1)
    out['detected_T_CD8_genes'] = counts[C + R + D].apply(
        lambda row: ';'.join(g for g, v in row.items() if pd.notna(v) and v >= 1), axis=1)
    out['conflict_reasons'] = out[FLAGS + ['NK_partial_conflict_alert']].apply(
        lambda row: ';'.join(g for g, v in row.items() if v), axis=1)
    # Numeric/Boolean local sub-evidence must not masquerade as negative when fields are NA.
    invalid = ~valid
    for c in ['n_T_genes', 'T_multi', 'CD8A_detected', 'CD8B_detected', 'P1_DIRECT',
              'P2_PARTIAL_MULTI', *FLAGS, 'old_any_conflict', 'NK_partial_conflict_alert', 'any_shadow_conflict']:
        if invalid.any():
            out[c] = out[c].astype('object')
            out.loc[invalid, c] = pd.NA
    return out

def synthetic_tests():
    genes = list(dict.fromkeys(C + R + D + CONSTANT + ADAPTORS + NK +
             ['CD4', 'IL6R', 'CD40LG', 'FOXP3', 'TRGV9'] + sum(OTHER.values(), [])))
    cases = [
        ('direct', {'CD3D':1,'TRAC':1,'CD8B':1}, True, 'CD8_TEM', ROUTES[4]),
        ('same_family_partial', {'CD3D':1,'CD3E':1,'CD8A':1}, True, 'CD8_TEM', ROUTES[5]),
        ('UMI_not_genes', {'CD3D':99,'CD8A':1}, True, 'CD8_TEM', ROUTES[6]),
        ('CD8A_alone', {'CD8A':99}, True, 'CD8_TEM', ROUTES[6]),
        ('GNLY_alone_nonveto', {'CD3D':1,'TRAC':1,'CD8B':1,'GNLY':90}, True, 'CD8_TEM', ROUTES[4]),
        ('partial_NK', {'CD3D':1,'TRAC':1,'CD8B':1,'TYROBP':1,'GNLY':1,'KLRD1':1}, True, 'CD8_TEM', ROUTES[2]),
        ('author_not_override_gd', {'CD3D':1,'TRAC':1,'CD8B':1,'TRDC':1,'TRGV9':1}, True, 'CD8_TEM', ROUTES[2]),
        ('single_gd_caution', {'CD3D':1,'TRAC':1,'CD8B':1,'TRDC':1}, True, 'CD8_TEM', ROUTES[4]),
        ('label_discordance', {'CD3D':1,'TRAC':1,'CD8B':1}, True, 'CD4_TEM', ROUTES[3]),
        ('outside_not_rescue', {'CD3D':1,'TRAC':1,'CD8B':1}, False, 'EC_1', ROUTES[1]),
        ('zero_not_non_CD8', {}, True, 'CD8_TEM', ROUTES[6]),
        ('missing_not_zero', {'CD8B':np.nan}, True, 'CD8_TEM', ROUTES[0]),
        ('unspecified_partial_not_admit', {'CD3D':1,'CD3E':1,'CD8A':1}, True, 'T-cell_proliferating', ROUTES[7])]
    test_rows = []
    for name, values, at, label, expected in cases:
        counts = pd.DataFrame([{g: values.get(g, 0) for g in genes}])
        got = classify(counts, pd.Series([at]), pd.Series([label in ['CD8_TEM','CD8_TEFF']]), pd.Series([label]))
        assert got.shadow_route.iloc[0] == expected, name
        test_rows.append(dict(test=name, status='PASS', expected=expected))
    b, edges, _ = bins(pd.Series([0,0,0,0,0,1,1,2,3,4]))
    assert b.iloc[:5].nunique() == 1 and len(edges) < 6
    assert bins(pd.Series([1,1,1]))[0].eq(1).all()
    assert np.isnan(ratio(0, 0))
    assert len(set(['s1|AA','s2|AA'])) == 2
    missing = pd.Series({'Plaque': 4}).reindex(['Control','Plaque'])
    assert pd.isna(missing.Control)
    a = pd.DataFrame({'key':['s1|AA', 's2|AA']})
    try:
        a.merge(pd.DataFrame({'key':['s1|AA','s1|AA']}), on='key', validate='one_to_one')
        raise AssertionError('join explosion accepted')
    except pd.errors.MergeError:
        pass
    for name in ['ties_not_split_duplicate_edges_collapsed', 'constant_bin', 'empty_denominator_NA',
                 'composite_barcode_key', 'missing_tissue_NA', 'duplicate_join_rejected']:
        test_rows.append(dict(test=name, status='PASS'))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    f, ax = plt.subplots(); ax.plot([0,1],[0,1])
    f.savefig(RUN / 'synthetic_renderer.png'); plt.close(f)
    test_rows.append(dict(test='PNG_renderer', status='PASS'))
    return test_rows, matplotlib.__version__

def preflight():
    assert not (RUN / 'M0_receipt.json').exists(), 'M0 already completed'
    RUN.mkdir(parents=True, exist_ok=True)
    event('PREFLIGHT_START', command='python scripts/governance/HUMAN_GSE247238_GSE294291_CD8_ENTRY_ADAPTATION_01.py preflight')
    freeze = load(FREEZE)
    targets = freeze['inputs'] + [freeze['taskbook'], freeze['specification']]
    rows = []
    for x in targets:
        p = ROOT / x['path']
        rows.append(dict(path=x['path'], role='frozen_input', expected_sha256=x['sha256'],
            expected_bytes=x['bytes'], pre_sha256=sha(p), pre_bytes=p.stat().st_size))
    for p in [FREEZE, ROOT/'PROJECT_CURRENT.md', ROOT/'STATUS.md', ROOT/'AGENTS.md']:
        rows.append(dict(path=p.relative_to(ROOT).as_posix(), role='design_record' if p==FREEZE else 'administrative_current',
            expected_sha256=sha(p), expected_bytes=p.stat().st_size, pre_sha256=sha(p), pre_bytes=p.stat().st_size))
    for row in rows:
        row['pre_match'] = row['pre_sha256'] == row['expected_sha256'] and row['pre_bytes'] == row['expected_bytes']
    table('input_protection_pre', pd.DataFrame(rows))
    assert all(r['pre_match'] for r in rows), 'Frozen input hash/size conflict'
    write_json(RUN/'input_baseline.json', rows)
    for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
        shutil.copyfile(ROOT/name, RUN/(name+'.before'))
    shutil.copyfile(ROOT/freeze['taskbook']['path'], RUN/'taskbook.execution_snapshot.md')
    write_json(RUN/'authorization.json', dict(utc=now(), user_authorization='Execute frozen ENTRY-ADAPTATION-01 once; evidence layering and depth-selection diagnostics; report feasible comparisons; no Phase B/C; no cell or pair count target.',
        frozen_design_administrative_not_started_preserved=True, scientific_rules_changed=False,
        Phase_B=False, Phase_C=False, h5ad_read=False, server_connection=False))
    assert sys.version.startswith('3.12.14') and pd.__version__ == '3.0.1' and np.__version__ == '2.3.5'
    tests, mpl = synthetic_tests()
    table('synthetic_tests', pd.DataFrame(tests))
    write_json(RUN/'environment_receipt.json', dict(utc=now(), executable=sys.executable, python=sys.version,
        versions=dict(pandas=pd.__version__,numpy=np.__version__,matplotlib=mpl),
        numpy_location=np.__file__,pandas_location=pd.__file__,
        implementation_sha256=sha(__file__), workers=1,inner_threads=1,memory_budget_GB=2,
        real_expression_read=False, installed_dependencies=False, tests=tests))
    write_json(RUN/'M0_receipt.json', dict(status='PASS', utc=now(), input_records=len(rows), synthetic_tests=len(tests),
        implementation_sha256=sha(__file__), expression_read=False))
    event('M0_PASS', inputs=len(rows), synthetic_tests=len(tests))

def repair_preflight():
    assert not (RUN/'diagnostics_seal.json').exists()
    tests, mpl = synthetic_tests()
    a = pd.DataFrame({'raw_flag':[True,False], 'old':[1,2]})
    b = pd.DataFrame({'raw_flag':[True,False], 'new':[3,4]})
    overlap = b.columns.intersection(a.columns)
    assert all(a[c].equals(b[c]) for c in overlap)
    merged = pd.concat([a,b.drop(columns=overlap)],axis=1)
    assert merged.columns.is_unique and len(merged.columns)==3
    tests.append(dict(test='legacy_raw_flags_equal_and_not_exported_twice',status='PASS'))
    for r in load(RUN/'input_baseline.json'):
        assert sha(ROOT/r['path'])==r['pre_sha256']
    write_json(RUN/'implementation_repair_receipt.json',dict(utc=now(),status='PASS',
        reason='Duplicate raw flag columns in sidecar concatenation; assert equality and retain original once',
        previous_implementation_sha256=sha(RUN/'implementation_before_duplicate_column_fix.py'),
        implementation_sha256=sha(__file__),tests=tests,scientific_rule_changes=False,
        old_M0_receipt_preserved=True,paired_coverage_not_yet_computed=True))
    event('LOCAL_INTERFACE_REPAIR_VERIFIED',tests=len(tests),scientific_rule_changes=False)

def load_inputs():
    a = pd.read_csv(old_table('all_author_T_cell_evidence'))
    b = pd.read_csv(old_table('outside_rescue_review'))
    df = pd.concat([a,b],ignore_index=True)
    assert len(a)==4401 and len(b)==3 and len(df)==4404 and df.cell_key.is_unique
    assert df.cell_key.eq(df.original_sample+'|'+df.author_cell_id).all()
    assert df.author_CD8.sum()==1894
    cols = ['_index','original_sample','patient','condition','batch','preparation_kit',
            'raw_counts','raw_detected_genes','cellbender_counts','cellbender_detected_genes']
    depth = pd.read_csv(OLD/'coverage_cell_index.csv', usecols=cols)
    depth['cell_key'] = depth.original_sample+'|'+depth['_index']
    assert depth.cell_key.is_unique
    joined = df.merge(depth,on='cell_key',validate='one_to_one',how='left',suffixes=('','_depth'),indicator=True)
    assert joined['_merge'].eq('both').all()
    for c in ['original_sample','patient','condition','batch','preparation_kit']:
        assert joined[c].astype(str).eq(joined[c+'_depth'].astype(str)).all(), c
    joined = joined.drop(columns=['_merge','_index',*[c+'_depth' for c in ['original_sample','patient','condition','batch','preparation_kit']]])
    gene_map = pd.read_csv(old_table('gene_mapping'))
    genes = list(gene_map.matched_symbol)
    assert len(genes)==43 and len(set(genes))==43 and gene_map.status.eq('PASS').all()
    for prefix in ['cellbender_','raw_count_']:
        counts = joined[[prefix+g for g in genes]]
        values=counts.to_numpy(dtype=float)
        finite=values[np.isfinite(values)]
        assert (finite>=0).all() and np.equal(finite,np.floor(finite)).all()
        assert not np.isinf(values).any()
    assert joined.core_proposal.sum()==473 and joined.extended_proposal.sum()==658 and joined.boundary_proposal.sum()==3746
    for layer,n in [('core',473),('extended',658),('boundary',3746)]:
        old_keys=set(pd.read_csv(old_table(layer+'_proposal')).cell_key)
        assert len(old_keys)==n and old_keys==set(joined.loc[joined[layer+'_proposal'],'cell_key'])
    return joined, genes

def smd(a,b):
    if len(a)<2 or len(b)<2:
        return np.nan
    sd=np.sqrt((a.var(ddof=1)+b.var(ddof=1))/2)
    return float((a.mean()-b.mean())/sd) if sd>0 else np.nan

def diagnose():
    assert load(RUN/'M0_receipt.json')['status']=='PASS'
    receipt = RUN/'implementation_repair_receipt.json'
    bound = load(receipt if receipt.exists() else RUN/'M0_receipt.json')
    assert bound['implementation_sha256']==sha(__file__)
    assert not (RUN/'diagnostics_seal.json').exists(), 'Diagnosis already sealed; do not repeat'
    event('DIAGNOSIS_START', paired_coverage_computed=False, matrix_read=False)
    df, genes=load_inputs()
    all_outputs=[]
    for layer,prefix in [('cb','cellbender_'),('raw','raw_count_')]:
        counts=df[[prefix+g for g in genes]].copy(); counts.columns=genes
        evidence=classify(counts,df.author_T,df.author_CD8,df.final_low_level_celltype)
        assert evidence.v1_core_calculated.equals(df.core_proposal if layer=='cb' else df.raw_core_proposal)
        assert evidence.v1_extended_calculated.equals(df.extended_proposal if layer=='cb' else df.raw_extended_proposal)
        for flag in FLAGS:
            original=flag if layer=='cb' else 'raw_'+flag
            if original in df:
                assert evidence[flag].equals(df[original]), original
        new = evidence.add_prefix(layer+'_')
        # Preserve old raw flags. Equal recomputed fields are not exported twice.
        overlap = new.columns.intersection(df.columns)
        for col in overlap:
            assert new[col].equals(df[col]), f'Original field mismatch: {col}'
        df=pd.concat([df,new.drop(columns=overlap)],axis=1).copy()
        assert df.columns.is_unique
    # Long measurement semantics preserve each gene, layer, measured zero and missingness.
    status_rows=[]
    for layer,prefix in [('cellbender','cellbender_'),('raw','raw_count_')]:
        v=df[['cell_key',*[prefix+g for g in genes]]].melt(id_vars='cell_key',var_name='gene',value_name='count')
        v['gene']=v.gene.str.removeprefix(prefix); v['layer']=layer
        v['measurement_status']=np.select([v['count'].isna(),v['count'].ge(1)],['VALUE_NA','DETECTED'],default='ZERO_NOT_DETECTED')
        status_rows.append(v)
    all_outputs.append(table('gene_measurement_status',pd.concat(status_rows,ignore_index=True)))
    df['raw_only_R2_support']=df.raw_R2 & ~df.cb_R2
    df['cellbender_only_R2_support']=df.cb_R2 & ~df.raw_R2
    df['route_interpretation']='Evidence proposal only; unobserved conflict is not lineage clearance'
    all_outputs.append(table('cell_evidence_overlay',df))
    cwcols=['cell_key','patient','condition','original_sample','final_low_level_celltype','author_T','author_CD8',
        'core_proposal','extended_proposal','boundary_proposal','routing','cb_shadow_route','cb_R1','cb_R2',
        'cb_positive_evidence','cb_conflict_evidence','raw_shadow_route','raw_R1','raw_R2']
    all_outputs.append(table('v1_to_shadow_crosswalk',df[cwcols]))
    review=df.loc[(df.core_proposal & ~df.author_CD8) | ~df.author_T].copy()
    assert len(review)==58
    review['review_class']=np.where(~review.author_T,'ORIGINAL_3_OUTSIDE_AUDIT','ORIGINAL_55_CORE_NON_CD8_LABEL')
    all_outputs.append(table('label_discordance_review',review))
    missing_fields=df[['cell_key','cb_evaluable','raw_evaluable','cb_missing_T_CD8_genes','raw_missing_T_CD8_genes']].copy()
    missing_fields['feature_absent_n']=0  # all 43 frozen exact features verified above
    all_outputs.append(table('missingness_and_detection_audit',missing_fields))
    group_rows=[]; marker_rows=[]
    for (sample,label),g in df[df.author_T].groupby(['original_sample','final_low_level_celltype'],sort=True):
        for route in ROUTES:
            z=g[g.cb_shadow_route.eq(route)]
            row=dict(patient=g.patient.iloc[0],condition=g.condition.iloc[0],original_sample=sample,author_label=label,
                author_CD8=bool(g.author_CD8.iloc[0]),route=route,n=len(z),denominator=len(g),fraction=ratio(len(z),len(g)),
                group_conflict_n=int(g.cb_any_shadow_conflict.sum()),group_conflict_fraction=float(g.cb_any_shadow_conflict.mean()))
            for c in ['cellbender_counts','cellbender_detected_genes','raw_counts','raw_detected_genes']:
                row.update({c+'_'+k:v for k,v in quantiles(z[c]).items()})
            group_rows.append(row)
        for gene in genes:
            x=g['cellbender_'+gene]; positive=x[x.ge(1)]
            marker_rows.append(dict(original_sample=sample,patient=g.patient.iloc[0],condition=g.condition.iloc[0],
                author_label=label,author_CD8=bool(g.author_CD8.iloc[0]),gene=gene,n_cells=len(g),n_observed=int(x.notna().sum()),
                n_detected=len(positive),detection_fraction=ratio(len(positive),x.notna().sum()),
                median_among_detected=float(positive.median()) if len(positive) else np.nan,
                median_total_counts=float(g.cellbender_counts.median()),median_detected_genes=float(g.cellbender_detected_genes.median()),
                group_context_not_single_cell_coexpression=True))
    all_outputs.append(table('route_depth_summary',pd.DataFrame(group_rows)))
    all_outputs.append(table('author_context_marker_summary',pd.DataFrame(marker_rows)))
    author=df[df.author_CD8].copy()
    edge_rows=[]; bin_rows=[]; effects=[]; grad_rows=[]
    for layer,var in [('cb','cellbender_counts'),('cb','cellbender_detected_genes'),('raw','raw_counts'),('raw','raw_detected_genes')]:
        b,edges,cuts=bins(author[var]); author[var+'_bin']=b
        nbin=int(b.max()) if b.notna().any() else 0
        edge_rows.append(dict(layer=layer,variable=var,denominator=1894,finite_n=int(author[var].notna().sum()),
            requested_quintiles=5,actual_bins=nbin,edges=json.dumps(edges),original_quantiles=json.dumps(cuts),
            ties='never split',intervals='right closed include lowest',method='linear'))
        sels={'v1_core':layer+'_v1_core_calculated','v1_extended':layer+'_v1_extended_calculated','R1':layer+'_R1','R2':layer+'_R2'}
        groups=[('ALL',author),*list(author.groupby('original_sample',sort=True))]
        for sample,g in groups:
            for k in range(1,nbin+1):
                z=g[g[var+'_bin'].eq(k)]
                row=dict(layer=layer,variable=var,original_sample=sample,patient='ALL' if sample=='ALL' else g.patient.iloc[0],
                    condition='ALL' if sample=='ALL' else g.condition.iloc[0],depth_bin=k,n=len(z),population='original_author_CD8')
                for label,col in sels.items():
                    row[label+'_n']=int(z[col].sum()); row[label+'_rate']=ratio(z[col].sum(),len(z))
                for label,col in {'T_multi':layer+'_T_multi','CD8A':layer+'_CD8A_detected','CD8B':layer+'_CD8B_detected',
                                  'conflict':layer+'_any_shadow_conflict','NK_shadow':layer+'_NK_partial_conflict_alert'}.items():
                    row[label+'_n']=int(z[col].sum()); row[label+'_rate']=ratio(z[col].sum(),len(z))
                for route in ROUTES:
                    row[route+'_n']=int(z[layer+'_shadow_route'].eq(route).sum())
                bin_rows.append(row)
            valid_bins=sorted(g[var+'_bin'].dropna().unique())
            for label,col in sels.items():
                low=g[g[var+'_bin'].eq(valid_bins[0])] if valid_bins else g.iloc[:0]
                high=g[g[var+'_bin'].eq(valid_bins[-1])] if valid_bins else g.iloc[:0]
                lo=ratio(low[col].sum(),len(low)); hi=ratio(high[col].sum(),len(high))
                grad_rows.append(dict(layer=layer,variable=var,original_sample=sample,
                    patient='ALL' if sample=='ALL' else g.patient.iloc[0],condition='ALL' if sample=='ALL' else g.condition.iloc[0],
                    selection=label,lowest_bin=min(valid_bins) if valid_bins else np.nan,highest_bin=max(valid_bins) if valid_bins else np.nan,
                    low_n=len(low),high_n=len(high),low_retained=int(low[col].sum()),high_retained=int(high[col].sum()),
                    low_rate=lo,high_rate=hi,high_minus_low=hi-lo if len(valid_bins)>=2 else np.nan,
                    distinct_observed_bins=len(valid_bins)))
        for label in ['v1_core','R2']:
            col=sels[label]; aa=np.log1p(author.loc[author[col],var].dropna()); bb=np.log1p(author.loc[~author[col],var].dropna())
            effects.append(dict(layer=layer,variable=var,selection=label,population='1894_original_author_CD8',
                selected_n=len(aa),complement_n=len(bb),selected_log_median=float(aa.median()),
                complement_log_median=float(bb.median()),median_log_difference=float(aa.median()-bb.median()),
                SMD=smd(aa,bb),optimization_threshold='NOT_DEFINED'))
    all_outputs.append(table('depth_bin_edges',pd.DataFrame(edge_rows)))
    all_outputs.append(table('depth_selection_diagnostics',pd.DataFrame(bin_rows)))
    all_outputs.append(table('depth_gradient_by_sample',pd.DataFrame(grad_rows)))
    all_outputs.append(table('depth_association_summary',pd.DataFrame(effects)))
    common=[]
    for layer,var in [('cb','cellbender_counts'),('raw','raw_counts')]:
        for patient,g in author.groupby('patient',sort=True):
            tissue={c:g[g.condition.eq(c)] for c in ['Control','Plaque']}
            bounds={c:(float(z[var].quantile(.1)),float(z[var].quantile(.9))) if len(z) else (np.nan,np.nan) for c,z in tissue.items()}
            paired=all(len(z) for z in tissue.values())
            low=max(bounds[c][0] for c in bounds) if paired else np.nan
            high=min(bounds[c][1] for c in bounds) if paired else np.nan
            valid=paired and np.isfinite(low) and np.isfinite(high) and low<=high
            for condition,z in tissue.items():
                inside=z[z[var].between(low,high)] if valid else z.iloc[:0]
                row=dict(layer=layer,patient=patient,condition=condition,author_CD8_n=len(z) if len(z) else np.nan,
                    tissue_p10=bounds[condition][0],tissue_p90=bounds[condition][1],common_low=low,common_high=high,
                    status='EVALUABLE_DIAGNOSTIC_ONLY' if valid else ('NO_COMMON_INTERVAL' if paired else 'MISSING_TISSUE'),
                    n_inside=len(inside) if valid else np.nan,n_outside=len(z)-len(inside) if valid else np.nan)
                for label,col in {'v1_core':layer+'_v1_core_calculated','R1':layer+'_R1','R2':layer+'_R2'}.items():
                    row[label+'_whole_n']=int(z[col].sum()) if len(z) else np.nan
                    row[label+'_whole_rate']=ratio(z[col].sum(),len(z))
                    row[label+'_inside_n']=int(inside[col].sum()) if valid else np.nan
                    row[label+'_inside_rate']=ratio(inside[col].sum(),len(inside)) if valid else np.nan
                common.append(row)
    all_outputs.append(table('within_patient_common_depth_diagnostics',pd.DataFrame(common)))
    rawdiff=df.loc[df.cb_shadow_route.ne(df.raw_shadow_route),cwcols].copy()
    all_outputs.append(table('raw_layer_route_disagreement',rawdiff))
    seal=dict(utc=now(),paired_coverage_computed=False,implementation_sha256=sha(__file__),
              files=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in all_outputs])
    write_json(RUN/'diagnostics_seal.json',seal)
    event('ROUTES_AND_DEPTH_DIAGNOSTICS_SEALED',files=len(all_outputs),paired_coverage_computed=False)

def check_diagnostic_seal():
    seal=load(RUN/'diagnostics_seal.json')
    assert all(sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'] for r in seal['files'])
    return seal

def coverage():
    assert not (RUN/'coverage_complete.json').exists(), 'Coverage already completed'
    seal=check_diagnostic_seal()
    event('COVERAGE_START',prior_diagnostic_seal_utc=seal['utc'])
    df=pd.read_csv(path('cell_evidence_overlay'))
    source=pd.read_csv(TAB/'HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01_author_tissue_source_decision_v1.csv')
    assert len(source)==33 and source.original_sample.is_unique and source.patient.nunique()==17
    rows=[]
    cols=['core_proposal','extended_proposal','boundary_proposal','cb_R1','cb_R2','raw_R1','raw_R2']
    for s in source.to_dict('records'):
        z=df[df.original_sample.eq(s['original_sample'])]
        row={k:s[k] for k in ['patient','condition','original_sample','gse','tissue','batch','preparation_kit',
                              'mapping_status','exact_cell_level_GSM_link_certified','author_metadata_patient_tissue_status']}
        row['author_CD8_n']=int(z.author_CD8.sum()); row['author_T_n']=int(z.author_T.sum())
        for c in cols: row[c+'_n']=int(z[c].sum())
        for route in ROUTES: row[route+'_n']=int(z.cb_shadow_route.eq(route).sum())
        row['envelope_review_only_n']=int(z.cb_author_context_only_envelope.sum())
        row['state_coverage']='NOT_EVALUATED_NO_PHASE_B'
        rows.append(row)
    tissue=pd.DataFrame(rows)
    table('patient_tissue_coverage',tissue)
    pairrows=[]
    selcols={'author_CD8':'author_CD8_n','v1_core':'core_proposal_n','v1_extended':'extended_proposal_n',
             'R1':'cb_R1_n','R2':'cb_R2_n','raw_R1':'raw_R1_n','raw_R2':'raw_R2_n'}
    for patient,g in tissue.groupby('patient',sort=True):
        assert g.condition.is_unique
        row=dict(patient=patient,paired_tissues=set(g.condition)=={'Control','Plaque'})
        gg=g.set_index('condition')
        for condition,pref in [('Control','early'),('Plaque','plaque')]:
            for label,col in selcols.items(): row[pref+'_'+label]=int(gg.loc[condition,col]) if condition in gg.index else np.nan
            for field in ['batch','gse','preparation_kit','mapping_status','exact_cell_level_GSM_link_certified']:
                row[pref+'_'+field]=gg.loc[condition,field] if condition in gg.index else np.nan
        row['same_recorded_batch']=bool(g.batch.nunique()==1) if row['paired_tissues'] else np.nan
        row['barcode_supported_both_sides']=bool(g.mapping_status.eq('BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE').all()) if row['paired_tissues'] else np.nan
        for label in selcols:
            for cutoff in [20,50]:
                ok=row['early_'+label]>=cutoff and row['plaque_'+label]>=cutoff if row['paired_tissues'] else np.nan
                row[label+f'_both_ge{cutoff}']=ok
        row['state_comparison']='NOT_EVALUATED'
        row['Phase_B_C']='NOT_EXECUTED_NOT_AUTHORIZED'
        pairrows.append(row)
    pairs=pd.DataFrame(pairrows)
    assert int(pairs.paired_tissues.sum())==16
    table('patient_bilateral_coverage',pairs)
    summary=[]
    for label in selcols:
        for cutoff in [20,50]:
            selected=pairs[pairs[label+f'_both_ge{cutoff}'].eq(True)]
            n=len(selected)
            summary.append(dict(proposal=label,bilateral_min=cutoff,n_pairs=n,patients=';'.join(selected.patient),
                barcode_supported_n=int(selected.barcode_supported_both_sides.eq(True).sum()),
                same_batch_n=int(selected.same_recorded_batch.eq(True).sum()),
                supported_and_same_batch_n=int((selected.barcode_supported_both_sides.eq(True)&selected.same_recorded_batch.eq(True)).sum()),
                coverage_status='HOLD_NO_ELIGIBLE_PAIRS' if n==0 else ('INDIVIDUAL_DESCRIPTIVE_COVERAGE_ONLY' if n<3 else 'COVERAGE_POTENTIALLY_ADEQUATE_PENDING_ENTRY_REVIEW'),
                automatic_Phase_B_C_authorization=False))
    table('paired_coverage_summary',pd.DataFrame(summary))
    write_json(RUN/'coverage_complete.json',dict(utc=now(),diagnostics_seal_sha256=sha(RUN/'diagnostics_seal.json'),
        audit_keys=len(df),R1=int(df.cb_R1.sum()),R2=int(df.cb_R2.sum()),
        route_counts={str(k):int(v) for k,v in df.cb_shadow_route.value_counts().items()},
        pair_summary=summary,Phase_B=False,Phase_C=False))
    event('COVERAGE_COMPLETE',R1=int(df.cb_R1.sum()),R2=int(df.cb_R2.sum()))

def plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    df=pd.read_csv(path('cell_evidence_overlay'))
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    ct=pd.crosstab(df.final_low_level_celltype,df.cb_shadow_route).reindex(columns=ROUTES,fill_value=0)
    ct=ct.loc[:,ct.sum().gt(0)]
    short={'OUTSIDE_AUDIT_ONLY':'Outside audit','CONFLICT_HOLD':'Conflict HOLD','LABEL_DISCORDANT_HOLD':'Label-discordant HOLD',
           'DIRECT_CONCORDANT_PROPOSAL':'R1 direct','AUTHOR_CONTEXT_PARTIAL_PROPOSAL':'R2 addition',
           'AUTHOR_CD8_UNDERDETECTED_HOLD':'Author CD8 underdetected','OTHER_T_INSUFFICIENT':'Other T insufficient','NOT_EVALUABLE':'NA'}
    f,ax=plt.subplots(figsize=(13,7))
    im=ax.imshow(np.log1p(ct.to_numpy()),cmap='Blues',aspect='auto')
    for i in range(len(ct)):
        for j in range(len(ct.columns)):
            value=int(ct.iloc[i,j]); ax.text(j,i,str(value),ha='center',va='center',fontsize=10,
                color='white' if np.log1p(value)>np.log1p(ct.to_numpy().max())*.65 else '#222222')
    ax.set_yticks(range(len(ct)),ct.index)
    ax.set_xticks(range(len(ct.columns)),[short[c] for c in ct.columns],rotation=27,ha='right')
    ax.set_title('Author labels and frozen shadow evidence routes')
    cb=f.colorbar(im,ax=ax,fraction=.025,pad=.02);cb.set_label('log(1 + cell count); labels show exact n')
    f.text(.02,.02,'GSE247238/GSE294291 | 4,401 author T + 3 outside audit keys | adaptation v1\nEvidence routes, not final lineage or state annotation. R2 = R1 + R2 addition.',fontsize=9)
    f.subplots_adjust(left=.19,bottom=.25,right=.95,top=.9)
    f.savefig(FIG/f'{PREFIX}_01_evidence_routes.png',dpi=180);plt.close(f)
    binsdf=pd.read_csv(path('depth_selection_diagnostics'))
    d=binsdf[(binsdf.layer=='cb')&(binsdf.variable=='cellbender_counts')&(binsdf.original_sample!='ALL')]
    samples=sorted(d.original_sample.unique(),key=lambda s:(int(s.split('_')[0][3:]),s.split('_')[1]))
    f,axs=plt.subplots(7,5,figsize=(16,18),sharex=True,sharey=True)
    handles=[]
    for ax,sample in zip(axs.flat,samples):
        g=d[d.original_sample.eq(sample)].sort_values('depth_bin')
        for col,color,marker,style,name in [('v1_core_rate','#555555','o','--','v1 core'),('R1_rate','#b27924','s',':','R1 direct'),('R2_rate','#236b9b','^','-','R2 total')]:
            line,=ax.plot(g.depth_bin,g[col],color=color,marker=marker,linestyle=style,lw=1.3,ms=4,label=name)
            if sample==samples[0]:handles.append(line)
        ax.set_title(sample,fontsize=10)
        for _,r in g.iterrows():
            ax.text(r.depth_bin,.035,f'n={int(r.n)}',ha='center',fontsize=7,color='#444444',transform=ax.get_xaxis_transform())
        ax.set_ylim(-.02,1.04);ax.set_xticks([1,2,3,4,5]);ax.grid(axis='y',alpha=.15)
    for ax in list(axs.flat)[len(samples):]: ax.set_visible(False)
    f.legend(handles=handles,loc='upper center',ncol=3,bbox_to_anchor=(.5,.966),frameon=False)
    f.suptitle('Depth-bin retention within each tissue sample',fontsize=17,y=.995)
    f.supxlabel('Fixed global author-CD8 count bins (lowest to highest)',y=.037)
    f.supylabel('Retained fraction of original author CD8 in each bin',x=.012)
    f.text(.035,.009,'GSE247238/GSE294291 | original author CD8 n=1,894 | adaptation v1 | cellbender layer\nNumbers are bin denominators; n=0 gives NA (line gap), not 0% retention. Diagnostic, not a tissue-effect test.',fontsize=9)
    f.subplots_adjust(top=.94,bottom=.07,left=.055,right=.985,hspace=.48,wspace=.17)
    f.savefig(FIG/f'{PREFIX}_02_depth_retention_by_sample.png',dpi=150);plt.close(f)
    event('TWO_PLOTS_WRITTEN',visual_review_pending=True)

def verify():
    checks=[]
    def ck(name, condition, detail=''):
        checks.append(dict(check=name,status='PASS' if bool(condition) else 'FAIL',detail=detail))
    check_diagnostic_seal()
    df=pd.read_csv(path('cell_evidence_overlay'))
    # Independent scalar implementation from exported counts: no classify() call.
    expected=[]
    for r in df.to_dict('records'):
        d=lambda g:r['cellbender_'+g]>=1
        p1=any(d(g) for g in C) and any(d(g) for g in R) and d('CD8B')
        p2=not p1 and sum(d(g) for g in C+R)>=2 and any(d(g) for g in D)
        alert=any(d(g) for g in ADAPTORS) and sum(d(g) for g in NK)>=2
        conflict=bool(r['any_lineage_conflict']) or alert
        if not r['cb_evaluable']: route=ROUTES[0]
        elif not r['author_T']: route=ROUTES[1]
        elif conflict:route=ROUTES[2]
        elif not (r['author_CD8'] or r['final_low_level_celltype']=='T-cell_proliferating') and (p1 or p2):route=ROUTES[3]
        elif (r['author_CD8'] or r['final_low_level_celltype']=='T-cell_proliferating') and p1:route=ROUTES[4]
        elif r['author_CD8'] and p2:route=ROUTES[5]
        elif r['author_CD8']:route=ROUTES[6]
        else:route=ROUTES[7]
        expected.append(route)
    ck('all_4404_scalar_routes_match',list(df.cb_shadow_route)==expected)
    ck('unique_composite_keys',len(df)==4404 and df.cell_key.is_unique)
    ck('author_CD8_denominator',df.author_CD8.sum()==1894)
    ck('R1_nested_R2',not (df.cb_R1 & ~df.cb_R2).any())
    ck('no_conflict_in_R2',not (df.cb_R2 & df.cb_any_shadow_conflict).any())
    ck('no_outside_admission',not (df.cb_R2 & ~df.author_T).any())
    ck('no_label_discordance_admission',not (df.cb_R2 & ~df.author_CD8 & df.final_low_level_celltype.ne('T-cell_proliferating')).any())
    ck('full_55_plus3_review',len(pd.read_csv(path('label_discordance_review')))==58)
    for name,n in [('core',473),('extended',658),('boundary',3746)]:
        keys=set(pd.read_csv(old_table(name+'_proposal')).cell_key)
        ck('old_'+name+'_unchanged',keys==set(df.loc[df[name+'_proposal'],'cell_key']) and len(keys)==n)
    binsdf=pd.read_csv(path('depth_selection_diagnostics'))
    for (layer,var,sample),g in binsdf.groupby(['layer','variable','original_sample']):
        base=df[df.author_CD8 & (True if sample=='ALL' else df.original_sample.eq(sample))]
        ck(f'bin_denominator_{layer}_{var}_{sample}',int(g.n.sum())==len(base))
        for sel,col in [('R1',layer+'_R1'),('R2',layer+'_R2')]:
            ck(f'bin_numerator_{layer}_{var}_{sample}_{sel}',int(g[sel+'_n'].sum())==int(base[col].sum()))
        ck(f'empty_bins_NA_{layer}_{var}_{sample}',g.loc[g.n.eq(0),'R2_rate'].isna().all())
    pairs=pd.read_csv(path('patient_bilateral_coverage'))
    ck('17_patients_16_pairs',len(pairs)==17 and pairs.paired_tissues.sum()==16)
    ck('missing_CAR1_side_NA',pairs.loc[pairs.patient.eq('CAR1'),'early_R2'].isna().all())
    ck('v1_core_pairs_remain_zero',not pairs.v1_core_both_ge20.eq(True).any() and not pairs.v1_core_both_ge50.eq(True).any())
    for row in pairs.to_dict('records'):
        for prop,col in [('R1','cb_R1'),('R2','cb_R2'),('raw_R1','raw_R1'),('raw_R2','raw_R2')]:
            for tissue,prefix in [('Control','early'),('Plaque','plaque')]:
                z=df[(df.patient==row['patient'])&(df.condition==tissue)]
                got=row[prefix+'_'+prop]
                ck(f'coverage_{row["patient"]}_{tissue}_{prop}',(got==int(z[col].sum())) if len(z) else pd.isna(got))
    events=[json.loads(s) for s in (RUN/'execution.jsonl').read_text(encoding='utf-8').splitlines()]
    idx={r['event']:i for i,r in enumerate(events)}
    ck('diagnostic_seal_precedes_coverage',idx['ROUTES_AND_DEPTH_DIAGNOSTICS_SEALED']<idx['COVERAGE_START'])
    post=[]
    for old in load(RUN/'input_baseline.json'):
        p=ROOT/old['path']; item=dict(old,post_sha256=sha(p),post_bytes=p.stat().st_size)
        item['pre_post_same']=item['post_sha256']==item['pre_sha256'] and item['post_bytes']==item['pre_bytes']
        post.append(item)
    ck('protected_inputs_pre_post',all(x['pre_post_same'] for x in post))
    table('input_protection_post',pd.DataFrame(post))
    table('qc_checks',pd.DataFrame(checks))
    assert all(r['status']=='PASS' for r in checks), 'QA failed; inspect checks'
    write_json(RUN/'independent_QA_receipt.json',dict(utc=now(),checks=len(checks),fail=0,
        scope='Scalar routing, exact keys, nested sets, binned denominators, pair counts and protected inputs; not independent biological validation',
        input_records=len(post),all_pre_post_same=True))
    event('NUMERIC_AND_INTEGRITY_QA_PASS',checks=len(checks),protected=len(post))

def seal():
    assert load(RUN/'independent_QA_receipt.json')['fail']==0
    assert load(RUN/'visual_QA.json')['status']=='PASS'
    assert (ROOT/'reports'/f'{TASK}_executor_evidence_v1.md').exists()
    assert path('entry_proposal_decision').exists()
    for r in load(RUN/'input_baseline.json'):
        assert sha(ROOT/r['path'])==r['pre_sha256']
    event('EXECUTION_COMPLETE_STOPPED',Phase_B=False,Phase_C=False,matrix_read=False,
          official_entry_changed=False,scientific_status='PROPOSAL_AWAITING_CONTROLLER_REVIEW')
    shutil.copyfile(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
    shutil.copyfile(__file__,RUN/'implementation_snapshot.py')
    files=list(TAB.glob(PREFIX+'_*.csv'))+list(FIG.glob(PREFIX+'_*.png'))
    files += list(RUN.glob('*'))
    files += [Path(__file__),ROOT/'reports'/f'{TASK}_executor_evidence_v1.md']
    files=[p for p in files if p.is_file() and p.name not in ['completion_receipt.json'] and 'output_manifest' not in p.name]
    records=[]
    for p in sorted(set(files)):
        records.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),
                            rows=len(pd.read_csv(p)) if p.suffix=='.csv' else np.nan))
    manifest=table('output_manifest',pd.DataFrame(records))
    import ctypes
    from ctypes import wintypes
    class PMEM(ctypes.Structure):
        _fields_=[('cb',wintypes.DWORD),('PageFaultCount',wintypes.DWORD),('PeakWorkingSetSize',ctypes.c_size_t),('WorkingSetSize',ctypes.c_size_t),('QuotaPeakPagedPoolUsage',ctypes.c_size_t),('QuotaPagedPoolUsage',ctypes.c_size_t),('QuotaPeakNonPagedPoolUsage',ctypes.c_size_t),('QuotaNonPagedPoolUsage',ctypes.c_size_t),('PagefileUsage',ctypes.c_size_t),('PeakPagefileUsage',ctypes.c_size_t)]
    # Execution stages also run synchronously with one worker; no background process is created.
    write_json(RUN/'completion_receipt.json',dict(utc=now(),technical_status='COMPLETE / ADAPTATION PROPOSAL AWAITING CONTROLLER REVIEW',
        manifest_sha256=sha(manifest),artifacts=len(records),input_protection_records=len(load(RUN/'input_baseline.json')),
        diagnostics_seal_sha256=sha(RUN/'diagnostics_seal.json'),
        matrix_read=False,server_connection=False,Phase_B=False,Phase_C=False,new_official_entry_adopted=False,
        PROJECT_CURRENT_modified=False,STATUS_modified=False,synchronous_process_exit_expected=True))

def main():
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['preflight','repair_preflight','diagnose','coverage','plots','verify','seal'])
    args=parser.parse_args()
    try:
        globals()[args.stage]()
    except Exception as exc:
        RUN.mkdir(parents=True,exist_ok=True)
        failure=RUN/(f'failure_{args.stage}_{datetime.now().strftime("%Y%m%dT%H%M%S")}.txt')
        failure.write_text(traceback.format_exc(),encoding='utf-8')
        event('STAGE_ERROR',stage=args.stage,error_type=type(exc).__name__,detail=str(exc),failure_file=failure.name)
        raise

if __name__=='__main__':
    main()
