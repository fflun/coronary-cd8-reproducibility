"""Authorized Phase C-D, exact frozen per-cell export only; never reads/writes RDS."""
from __future__ import annotations
import os
for env_name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[env_name] = '1'
import argparse
import hashlib
import json
import platform
import shutil
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
BASE = 'HUMAN-GSE253903-CD8-ENTRY-STATE-01'
PARENT = BASE + '_PhaseB_'
PREFIX = BASE + '_PhaseCD_'
RUN = ROOT / 'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_cd_run01'
TAB = ROOT / 'results/tables'
FIG = ROOT / 'results/figures'
LOG = ROOT / ('logs/' + PREFIX + 'execution.log')
TASK = ROOT / ('reports/tasks/' + BASE + '_PhaseCD_method_lock_v1.md')
PROGRAMS = {
    'memory_progenitor_associated': 'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2'.split(),
    'effector_memory': 'GZMK CCL5 NKG7 GZMH'.split(),
    'cytotoxic': 'PRF1 GZMB FGFBP2 GNLY'.split(),
    'exhaustion_associated': 'PDCD1 TIGIT TOX ENTPD1 LAG3 HAVCR2'.split(),
    'cycling': 'MKI67 TOP2A STMN1'.split(),
}
LABELS = {'memory_progenitor_associated': 'Memory / progenitor-associated',
          'effector_memory': 'Effector-memory', 'cytotoxic': 'Cytotoxic',
          'exhaustion_associated': 'Exhaustion-associated', 'cycling': 'Cycling'}
MEM4 = ['TCF7', 'LEF1', 'CCR7', 'IL7R']
TERM2 = ['GZMB', 'FGFBP2']
ORDER = ['A_strong_pattern_candidate', 'B_intermediate_pattern_candidate',
         'C_effector_like_pattern', 'U_unresolved_pattern', 'HOLD_C6_mixed_RNA']
COLORS = ['#307C98', '#79B7B0', '#C88649', '#BFC5CE', '#905D83']
CHECKS = []

def now(): return datetime.now(timezone.utc).isoformat()
def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''): h.update(b)
    return h.hexdigest()
def js(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False), encoding='utf-8')
def log(message):
    LOG.parent.mkdir(parents=True, exist_ok=True)
    line = now() + ' ' + message
    with LOG.open('a', encoding='utf-8') as f: f.write(line + '\n')
    print(line, flush=True)
def check(name, passed, detail=''):
    CHECKS.append(dict(check=name, status='PASS' if bool(passed) else 'FAIL', detail=str(detail)))
    if not passed: raise RuntimeError(name + ': ' + str(detail))
def save(df, suffix):
    path = TAB / (PREFIX + suffix)
    if path.exists(): raise FileExistsError(path)
    compression = {'method': 'gzip', 'mtime': 0} if suffix.endswith('.gz') else None
    df.to_csv(path, index=False, na_rep='NA', float_format='%.12g', compression=compression)
    return path
def read(suffix): return pd.read_csv(TAB / (PARENT + suffix), keep_default_na=False)
def input_paths():
    return [TASK, Path(__file__),
        TAB / (PARENT + 'output_manifest.json'),
        TAB / (PARENT + 'reviewed_v1_freeze.json'),
        TAB / (PARENT + 'cell_annotations_reviewed_v1.csv'),
        TAB / (PARENT + 'cluster_decisions_reviewed_v1.csv'),
        TAB / (PARENT + 'extended_canonical_cell_evidence.csv.gz'),
        TAB / (PARENT + 'core_cell_metadata_three_resolutions.csv.gz'),
        TAB / (PARENT + 'extended_membership_no_label_transfer.csv'),
        TAB / (PARENT + 'top20_positive_descriptive_markers.csv'),
        TAB / (BASE + '_entry_reviewed_v1_freeze.json'),
        *[TAB / (BASE + '_CD8_' + t + '_reviewed_v1.csv') for t in ['core', 'extended', 'boundary']],
        ROOT / 'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01/remote/finalize/receipt.json',
        ROOT / 'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/remote/prepare/sample_design.csv']

def preflight():
    if (RUN / 'method_freeze.json').exists(): raise RuntimeError('Existing run; inspect before resume')
    RUN.mkdir(parents=True, exist_ok=True)
    log('M0 START; local exact export route; no SSH/RDS; no scores previously calculated')
    log('Initial optional scipy import probe failed: ModuleNotFoundError. scipy is not a required dependency; numpy-rank Pearson and matplotlib KDE are the fixed implementation.')
    versions = dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__)
    toy = np.array([[0., 2.], [1., 4.], [2., 6.]])
    z = (toy - toy.mean(0)) / toy.std(0, ddof=1)
    check('toy_mean_z', np.allclose(z.mean(0), 0) and np.allclose(z.std(0, ddof=1), 1))
    check('toy_type7', np.quantile([0, 1, 2, 3], .75, method='linear') == 2.25)
    check('toy_midrank', pd.Series([0, 0, 3]).rank(method='average', pct=True).tolist() == [.5, .5, 1.])
    check('toy_spearman', np.isclose(pd.Series([1, 4, 8]).rank().corr(pd.Series([7, 10, 11]).rank()), 1))
    fig, ax = plt.subplots(figsize=(3, 2)); ax.violinplot([[0, 1, 2], [1, 2, 4]], showmedians=True)
    fig.savefig(RUN / 'environment_toy.png', dpi=100); plt.close(fig)
    check('toy_violin_rendered', (RUN / 'environment_toy.png').stat().st_size > 1000)
    original = json.loads((TAB / (PARENT + 'output_manifest.json')).read_text(encoding='utf-8'))
    verified = []
    for a in original['artifacts']:
        if a.get('role') == 'ADMINISTRATIVE_POINT_IN_TIME': continue
        p = ROOT / a['path']
        check('parent_artifact_' + str(len(verified)), p.exists() and p.stat().st_size == a['bytes'] and sha(p) == a['sha256'], a['path'])
        verified.append({'path': a['path'], 'sha256': a['sha256']})
    frozen = json.loads((TAB / (PARENT + 'reviewed_v1_freeze.json')).read_text(encoding='utf-8'))
    for a in frozen['authoritative_sidecars']:
        p = ROOT / a['path']; check('reviewed_sidecar_' + p.name, sha(p) == a['sha256'])
    current = []
    for p in input_paths():
        check('input_exists_' + p.name, p.is_file())
        current.append(dict(path=str(p.relative_to(ROOT)), bytes=p.stat().st_size, sha256=sha(p)))
    for name in ['PROJECT_CURRENT.md', 'STATUS.md', 'AGENTS.md']:
        if (ROOT / name).exists(): shutil.copy2(ROOT / name, RUN / ('pre_' + name))
    js(RUN / 'environment_receipt.json', dict(status='ENVIRONMENT_TOY_PASS', versions=versions,
       scientific_data_read_before_environment_pass=False, local_workers=4, internal_threads=1,
       total_cpu_budget=4, memory_soft_budget_gb=2, server_operations=0,
       prior_optional_probe='scipy unavailable; not required by frozen method'))
    js(RUN / 'method_freeze.json', dict(task=BASE + '_PHASE_CD', frozen_at_utc=now(), inputs=current,
       parent_artifacts=verified, programs=PROGRAMS, seed=20260920, score='core_fixed_mean_gene_z_ddof1',
       method_taskbook_sha256=sha(TASK), status='AUTHORIZED_METHOD_FROZEN_BEFORE_SCORE_READ'))
    pd.DataFrame(CHECKS).to_csv(RUN / 'm0_checks.csv', index=False)
    log(f'M0 PASS; {len(verified)} parent scientific artifacts; {len(current)} inputs frozen; {len(CHECKS)} checks')

def source_q(frame, field, q):
    return frame.groupby('gsm', sort=False)[field].transform(lambda x: x.quantile(q, interpolation='linear'))

def marker_summary(frame, expr, counts, group, genes, kind):
    rows = []
    for keys, d in frame.groupby(group, sort=True, dropna=False):
        if not isinstance(keys, tuple): keys = (keys,)
        idx = d.index
        for g in genes:
            rows.append({**dict(zip(group, keys)), 'gene': g, 'n': len(idx),
                'n_detected': int((counts.loc[idx, g] > 0).sum()),
                'detection_fraction': float((counts.loc[idx, g] > 0).mean()),
                'mean_existing_logdata': float(expr.loc[idx, g].mean()),
                'median_existing_logdata': float(expr.loc[idx, g].median()),
                'evidence_role': kind.get(g, 'SAME_RNA_SUPPLEMENTARY_NOT_INDEPENDENT')})
    return pd.DataFrame(rows)

def figure_worker(job):
    name = job
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11,
                         'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})
    core = pd.read_csv(TAB / (PREFIX + 'core_cell_scores_and_layers.csv.gz'))
    if name == '01_program_violins':
        fig, axes = plt.subplots(2, 3, figsize=(13.8, 7.5)); axes = axes.flat
        for ax, p in zip(axes, PROGRAMS):
            vals = [core.loc[core.cluster == c, 'score_' + p].to_numpy() for c in range(7)]
            v = ax.violinplot(vals, positions=range(7), showmedians=True, showextrema=False, widths=.8)
            for b in v['bodies']: b.set_facecolor('#417B99'); b.set_alpha(.65)
            ax.set_xticks(range(7), ['C' + str(c) for c in range(7)]); ax.set_title(LABELS[p]); ax.set_ylabel('Fixed-core mean gene z')
            ax.axhline(0, color='#999999', lw=.6)
        fig.delaxes(axes[-1]); fig.suptitle('GSE253903 | 2,698 frozen core cells | unchanged Phase B clusters', fontsize=13)
        fig.text(.02, .015, 'C6 remains mixed-RNA unresolved. Scores are relative RNA descriptions, not identity certification. Phase C-D v1', fontsize=9)
        fig.tight_layout(rect=[0, .045, 1, .95])
    elif name == '02_program_featureplots':
        fig, axes = plt.subplots(2, 3, figsize=(13.8, 8)); axes = axes.flat
        for ax, p in zip(axes, PROGRAMS):
            val = core['score_' + p]; lo, hi = val.quantile([.02, .98]); order = np.argsort(val.to_numpy())
            h = ax.scatter(core.UMAP1.iloc[order], core.UMAP2.iloc[order], c=val.iloc[order], s=5, linewidths=0, cmap='viridis', vmin=lo, vmax=hi, rasterized=True)
            ax.set_title(LABELS[p]); ax.set_xlabel('Saved UMAP 1'); ax.set_ylabel('Saved UMAP 2'); fig.colorbar(h, ax=ax, shrink=.75)
        fig.delaxes(axes[-1]); fig.suptitle('Program scores on the saved CD8 UMAP (no embedding recomputation)', fontsize=13)
        fig.text(.02, .015, 'Color limits: 2nd-98th percentiles per program; full numerical scores retained. No Tpex-positive cutoff. Phase C-D v1', fontsize=9)
        fig.tight_layout(rect=[0, .045, 1, .95])
    elif name == '03_cluster_program_heatmap':
        d = pd.read_csv(TAB / (PREFIX + 'cluster_program_summary.csv'))
        mat = d.pivot(index='cluster', columns='program', values='median_score').reindex(columns=PROGRAMS)
        fig, ax = plt.subplots(figsize=(9.2, 5.5)); vmax = max(abs(mat.to_numpy()).max(), .1)
        h = ax.imshow(mat, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
        ax.set_xticks(range(5), [LABELS[p].replace(' / ', '/').replace('-associated', '\nassociated') for p in PROGRAMS], rotation=25, ha='right')
        ns = core.groupby('cluster').size(); ax.set_yticks(range(7), [f'C{c} (n={ns[c]})' for c in range(7)])
        for (i, j), v in np.ndenumerate(mat.to_numpy()): ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=9)
        fig.colorbar(h, ax=ax, label='Median fixed-core program z'); ax.set_title('Relative program patterns | not a new state partition')
        fig.text(.02, .01, 'Across-program magnitudes are descriptive only. C6 remains mixed-RNA unresolved. Phase C-D v1', fontsize=9)
        fig.tight_layout(rect=[0, .045, 1, 1])
    elif name == '04_candidate_layers':
        fig, axes = plt.subplots(1, 3, figsize=(15, 5))
        for lab, col in zip(ORDER, COLORS):
            d = core[core.exploratory_layer == lab]; axes[0].scatter(d.UMAP1, d.UMAP2, s=6, c=col, label=f'{lab.split("_")[0]}: {len(d)}', linewidths=0, rasterized=True)
        axes[0].legend(frameon=False, fontsize=9); axes[0].set(xlabel='Saved UMAP 1', ylabel='Saved UMAP 2', title='Exploratory layers (A/B are candidates only)')
        for ax, key, title in [(axes[1], 'cluster', 'Cluster distribution'), (axes[2], 'gsm', 'Source distribution (not donor)')]:
            t = pd.crosstab(core[key], core.exploratory_layer).reindex(columns=ORDER, fill_value=0)
            t.plot.bar(stacked=True, color=COLORS, ax=ax, legend=False, width=.8)
            ax.set_title(title); ax.set_ylabel('Core cells'); ax.set_xlabel('')
            if key == 'gsm': ax.set_xticklabels([str(x)[-3:] for x in t.index], rotation=45); ax.set_xlabel('GSM8029xxx')
            else: ax.tick_params(axis='x', rotation=0)
        fig.suptitle('A/B/C/U are overlapping-biology operational patterns, not certified cell types', fontsize=12)
        fig.tight_layout(rect=[0, .04, 1, .94]); fig.text(.02, .01, 'A/B rules fixed before scoring; definition-marker plots are internal consistency evidence only. Phase C-D v1', fontsize=9)
    elif name == '05_candidate_marker_dotplot':
        d = pd.read_csv(TAB / (PREFIX + 'candidate_marker_evidence.csv'))
        genes = ['TCF7','LEF1','CCR7','IL7R','GZMB','FGFBP2','PDCD1','TOX','TIGIT','CD27','CD28','FOS','JUNB','MKI67']
        present = [x for x in ORDER if x in set(d.exploratory_layer)]
        fig, ax = plt.subplots(figsize=(12, 4.6))
        for i, lab in enumerate(present):
            r = d[d.exploratory_layer == lab].set_index('gene').loc[genes]
            h = ax.scatter(range(len(genes)), [i]*len(genes), s=180*r.detection_fraction, c=r.mean_existing_logdata, cmap='viridis', vmin=0, vmax=d.mean_existing_logdata.max(), edgecolors='#777777', linewidths=.3)
        ax.set_xticks(range(len(genes)), genes, rotation=45, ha='right'); ax.set_yticks(range(len(present)), [x.split('_')[0] for x in present]); ax.invert_yaxis()
        ax.set_title('Candidate-pattern marker evidence | same RNA, not independent validation'); fig.colorbar(h, ax=ax, label='Mean log1p(CPTT)')
        for frac in [.25,.5,1.]: ax.scatter([], [], s=180*frac, c='#999999', label=f'{frac:.0%} detected')
        ax.legend(loc='upper left', bbox_to_anchor=(1.20, 1), frameon=False, fontsize=9)
        fig.text(.02, .01, 'Dot size = counts > 0 fraction. First six genes are candidate-definition evidence. Phase C-D v1', fontsize=9)
        fig.tight_layout(rect=[0, .05, .93, 1])
    elif name == '06_Tpex_context_not_identity':
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
        h = axes[0].scatter(core.UMAP1, core.UMAP2, c=core.Tpex_candidate_score, cmap='viridis', s=6, linewidths=0, rasterized=True)
        fig.colorbar(h, ax=axes[0], label='Relative four-axis score'); axes[0].set(xlabel='Saved UMAP 1', ylabel='Saved UMAP 2', title='Tpex-related context score (not probability)')
        d = pd.read_csv(TAB / (PREFIX + 'Tpex_context_by_cluster.csv'))
        axes[1].bar(d.cluster.astype(str), d.n_triple_detected, color='#607F92'); axes[1].set(xlabel='Frozen cluster', ylabel='Cells with all three transcripts detected', title='TCF7 + PDCD1 + TOX co-detection')
        fig.text(.02, .01, 'No positive cutoff or final Tpex list. Zero RNA counts do not exclude a biological state. Phase C-D v1', fontsize=9)
        fig.tight_layout(rect=[0, .055, 1, 1])
    elif name == '07_source_program_heatmaps':
        d = pd.read_csv(TAB / (PREFIX + 'cluster_source_program_summary.csv'))
        fig, axes = plt.subplots(1, 3, figsize=(14, 5.8))
        for ax, p in zip(axes, ['memory_progenitor_associated', 'effector_memory', 'cytotoxic']):
            m = d[d.program == p].pivot(index='gsm', columns='cluster', values='median_score').reindex(columns=range(7))
            masked = np.ma.masked_invalid(m.to_numpy()); v = max(np.nanmax(abs(m.to_numpy())), .1)
            cmap = plt.get_cmap('RdBu_r').copy(); cmap.set_bad('#DADADA')
            h = ax.imshow(masked, cmap=cmap, vmin=-v, vmax=v, aspect='auto')
            ax.set_xticks(range(7), ['C'+str(i) for i in range(7)]); ax.set_yticks(range(len(m)), [s[-3:] for s in m.index]); ax.set_ylabel('GSM8029xxx'); ax.set_title(LABELS[p]); fig.colorbar(h, ax=ax, shrink=.65)
        fig.suptitle('Source-level descriptive medians | gray = no cells / NA', fontsize=13)
        fig.text(.02,.01,'Small source-cluster strata remain visible; count thresholds apply only to contrasts, not membership. Phase C-D v1',fontsize=9)
        fig.tight_layout(rect=[0,.045,1,.94])
    elif name == '08_extended_sensitivity':
        d = pd.read_csv(TAB / (PREFIX + 'core_extended_source_sensitivity.csv'))
        fig, axes = plt.subplots(1, 3, figsize=(14, 4.9))
        for ax, p in zip(axes, ['memory_progenitor_associated', 'effector_memory', 'cytotoxic']):
            v = d[d.program == p].set_index('gsm').sort_index(); x = np.arange(len(v))
            for field, col, label in [('median_core','#307C98','Core'),('median_extended_only','#C88649','Extended-only'),('median_extended','#66746B','Extended (nested)')]:
                ax.plot(x,v[field],marker='o',markersize=3,lw=1,color=col,label=label)
            ax.set_xticks(x,[s[-3:] for s in v.index],rotation=45); ax.set_xlabel('GSM8029xxx'); ax.set_ylabel('Median fixed-core program z'); ax.set_title(LABELS[p]); ax.axhline(0,color='#BBBBBB',lw=.5)
        axes[0].legend(frameon=False,fontsize=8); fig.suptitle('Same score baseline for core 2,698 and extended 4,088', fontsize=13)
        fig.text(.02,.01,'Extended-only = 1,390; no cluster transfer or candidate rescue. Nested sets are not independent comparison groups. Phase C-D v1',fontsize=9)
        fig.tight_layout(rect=[0,.055,1,.94])
    else: raise ValueError(name)
    stem = FIG / (PREFIX + name)
    fig.savefig(str(stem)+'.png', dpi=220, facecolor='white')
    fig.savefig(str(stem)+'.pdf', facecolor='white')
    plt.close(fig)
    return name

def analysis():
    lock = json.loads((RUN / 'method_freeze.json').read_text(encoding='utf-8'))
    for a in lock['inputs']:
        p = ROOT / a['path']; check('pre_hash_' + p.name, p.stat().st_size == a['bytes'] and sha(p) == a['sha256'])
    if (TAB / (PREFIX + 'core_cell_scores_and_layers.csv.gz')).exists(): raise RuntimeError('Existing scientific outputs; no overwrite')
    log('C1 START; frozen exact per-cell panel read; no remote/RDS read')
    e = read('extended_canonical_cell_evidence.csv.gz').set_index('cell_key', drop=False)
    m = read('core_cell_metadata_three_resolutions.csv.gz').set_index('cell_key', drop=False)
    ann = pd.read_csv(TAB / (PARENT + 'cell_annotations_reviewed_v1.csv'), keep_default_na=False).set_index('cell_key', drop=False)
    dec = pd.read_csv(TAB / (PARENT + 'cluster_decisions_reviewed_v1.csv'), keep_default_na=False)
    members = {k: pd.read_csv(TAB / (BASE + '_CD8_' + k + '_reviewed_v1.csv'), keep_default_na=False) for k in ['core','extended','boundary']}
    corekeys = members['core'].cell_key.tolist(); extkeys = members['extended'].cell_key.tolist(); boundary = set(members['boundary'].cell_key)
    check('membership_sizes', [len(members[x]) for x in ['core','extended','boundary']] == [2698,4088,617])
    check('unique_keys', all(v.cell_key.is_unique for v in members.values()) and e.index.is_unique and m.index.is_unique and ann.index.is_unique)
    check('zero_loss_gain_exports', set(corekeys) == set(m.index) == set(ann.index) and set(extkeys) == set(e.index))
    check('nested_and_boundary', set(corekeys) < set(extkeys) and not (set(extkeys) & boundary))
    e = e.loc[extkeys]; m = m.loc[corekeys]; ann = ann.loc[corekeys]
    check('partition_exact', np.array_equal(m['phaseB_cluster_res0.4'].astype(int), ann.cluster.astype(int)))
    check('source_mapping_exact', np.array_equal(e.loc[corekeys,'gsm'], m.gsm) and np.array_equal(m.gsm,ann.gsm))
    genes = sorted(set(g for v in PROGRAMS.values() for g in v))
    allgenes = [c[6:] for c in e.columns if c.startswith('count_')]
    check('program_features_exact', set(genes).issubset(allgenes) and all('existing_logdata_'+g in e for g in allgenes))
    expr = e[['existing_logdata_'+g for g in allgenes]].astype(float); expr.columns = allgenes
    counts = e[['count_'+g for g in allgenes]].astype(float); counts.columns = allgenes
    check('expression_finite_nonnegative', np.isfinite(expr.to_numpy()).all() and (expr.to_numpy() >= 0).all())
    check('counts_integer_nonnegative', np.isfinite(counts.to_numpy()).all() and (counts.to_numpy()>=0).all() and np.array_equal(counts.to_numpy(),np.rint(counts.to_numpy())))
    error = np.max(abs(np.log1p(counts.loc[corekeys].to_numpy()*10000/m.nCount.to_numpy()[:,None])-expr.loc[corekeys].to_numpy()))
    check('existing_data_full_library_closure', error < 1e-12, error)
    mu = expr.loc[corekeys,genes].mean(); sd = expr.loc[corekeys,genes].std(ddof=1)
    baseline = pd.DataFrame({'gene':genes,'core_mean_logdata':mu,'core_sd_logdata_ddof1':sd}).reset_index(drop=True)
    baseline['status'] = np.where(baseline.core_sd_logdata_ddof1 > 0,'SCORABLE','UNSCORABLE_ZERO_VARIANCE')
    save(baseline,'gene_standardization_baseline.csv')
    z = (expr[genes]-mu)/sd.replace(0,np.nan)
    scores = e[['cell_key','gsm']].copy()
    coverage=[]
    for p, gg in PROGRAMS.items():
        valid=[g for g in gg if sd[g]>0]; ok=len(valid)>=2 and len(valid)/len(gg)>=.6
        coverage.append(dict(program=p,expected_genes=len(gg),scorable_genes=len(valid),genes=';'.join(gg),status='PASS' if ok else 'UNSCORABLE'))
        scores['score_'+p]=z[valid].mean(axis=1) if ok else np.nan
    save(pd.DataFrame(coverage),'program_feature_coverage.csv')
    check('program_scoring_coverage', all(c['status']=='PASS' for c in coverage))
    check('candidate_required_features_scorable', all(sd[g]>0 for g in set(MEM4+TERM2+['PDCD1','TOX'])))
    scores['core']=scores.index.isin(corekeys)
    source_meta = pd.read_csv(input_paths()[-1],keep_default_na=False)
    check('source_metadata_unique', source_meta.gsm.is_unique and set(scores.gsm)==set(source_meta.gsm) and len(source_meta)==12)
    core = scores.loc[corekeys].copy()
    for col in ['cluster','base_working_state','overlay','clinical_patient_id']:
        core[col]=ann[col]
    core.cluster=core.cluster.astype(int)
    for col in ['nCount','nFeature','percent_mt','scrublet_score','UMAP1','UMAP2']:
        core[col]=m[col].astype(float)
    core['stem_like_candidate_score']=z.loc[corekeys,MEM4].mean(axis=1)-z.loc[corekeys,TERM2].mean(axis=1)
    core['terminal_two_gene_z']=z.loc[corekeys,TERM2].mean(axis=1)
    core['memory4_detected']=(counts.loc[corekeys,MEM4]>0).sum(axis=1)
    core['TCF7_or_LEF1_detected']=(counts.loc[corekeys,['TCF7','LEF1']]>0).any(axis=1)
    threshold_rows=[]
    fields=['stem_like_candidate_score','score_memory_progenitor_associated','terminal_two_gene_z','score_effector_memory','score_cytotoxic']
    for gsm,d in core.groupby('gsm',sort=True):
        for f in fields:
            for q in [.5,.75]: threshold_rows.append(dict(gsm=gsm,n_core=len(d),field=f,quantile=q,value=d[f].quantile(q,interpolation='linear')))
        for g in TERM2: threshold_rows.append(dict(gsm=gsm,n_core=len(d),field='existing_logdata_'+g,quantile=.5,value=expr.loc[d.index,g].quantile(.5,interpolation='linear')))
    save(pd.DataFrame(threshold_rows),'prespecified_quantile_thresholds.csv')
    low_term=pd.Series(True,index=core.index)
    for g in TERM2:
        v=expr.loc[corekeys,g]; median=v.groupby(core.gsm).transform(lambda x:x.quantile(.5,interpolation='linear')); low_term &= v<=median
    a=(core.stem_like_candidate_score>=source_q(core,'stem_like_candidate_score',.75)) & (core.score_memory_progenitor_associated>=source_q(core,'score_memory_progenitor_associated',.75)) & (core.memory4_detected>=3) & core.TCF7_or_LEF1_detected & low_term
    b=(~a) & (core.stem_like_candidate_score>=source_q(core,'stem_like_candidate_score',.5)) & (core.score_memory_progenitor_associated>=source_q(core,'score_memory_progenitor_associated',.5)) & (core.memory4_detected>=2) & core.TCF7_or_LEF1_detected & (core.terminal_two_gene_z<=source_q(core,'terminal_two_gene_z',.5))
    effdet=(counts.loc[corekeys,PROGRAMS['effector_memory']+PROGRAMS['cytotoxic']]>0).sum(axis=1)
    c=(~a)&(~b)&((core.score_effector_memory>=source_q(core,'score_effector_memory',.75)) | (core.score_cytotoxic>=source_q(core,'score_cytotoxic',.75))) & (effdet>=2)
    core['pre_C6_rule_layer']=np.select([a,b,c],ORDER[:3],default=ORDER[3])
    core['exploratory_layer']=core.pre_C6_rule_layer.where(core.cluster!=6,ORDER[4])
    check('C6_hold_preserved', (core.loc[core.cluster==6,'exploratory_layer']==ORDER[4]).all() and (core.cluster==6).sum()==20)
    log('C2 scoring complete; one fixed stratification; no threshold search')
    percentiles=[]
    for g in ['TCF7','PDCD1','TOX']:
        v=expr.loc[corekeys,g]; rank=v.groupby(core.gsm).rank(method='average',pct=True)
        core['context_rank_'+g]=rank; core['count_'+g]=counts.loc[corekeys,g].astype(int); percentiles.append(rank)
    core['context_rank_memory']=core.groupby('gsm').score_memory_progenitor_associated.rank(method='average',pct=True)
    percentiles.append(core.context_rank_memory)
    core['Tpex_candidate_score']=np.prod(np.stack(percentiles),axis=0)**.25
    core['TCF7_PDCD1_TOX_codetected']=(counts.loc[corekeys,['TCF7','PDCD1','TOX']]>0).all(axis=1)
    core['identity_status']='EXPLORATORY_RNA_PATTERN_NOT_CERTIFIED_IDENTITY'
    core['Tpex_positive_status']='NOT_DEFINED_NO_FINAL_LIST'
    save(core.reset_index(drop=True),'core_cell_scores_and_layers.csv.gz')
    save(scores.reset_index(drop=True),'extended_cell_program_scores.csv.gz')
    ranktable=core.reset_index(drop=True).sort_values(['stem_like_candidate_score','cell_key'],ascending=[False,True]).head(50).copy()
    ranktable.insert(0,'rank',np.arange(1,len(ranktable)+1)); save(ranktable,'top50_score_rank_not_identity.csv')
    save(core[core.cluster==6].reset_index(drop=True),'C6_scores_hold_not_target.csv')
    summary=[]
    for c,d in core.groupby('cluster',sort=True):
        for p in PROGRAMS:
            v=d['score_'+p]; summary.append(dict(cluster=c,n=len(d),program=p,mean_score=v.mean(),median_score=v.median(),q25=v.quantile(.25),q75=v.quantile(.75)))
    cs=pd.DataFrame(summary); save(cs,'cluster_program_summary.csv')
    source_rows=[]
    for (c,gsm),d in core.groupby(['cluster','gsm'],sort=True):
        for p in PROGRAMS:
            source_rows.append(dict(cluster=c,gsm=gsm,n=len(d),program=p,median_score=d['score_'+p].median(),mean_score=d['score_'+p].mean(),median_nCount=d.nCount.median(),median_nFeature=d.nFeature.median()))
    ss=pd.DataFrame(source_rows); save(ss,'cluster_source_program_summary.csv')
    for group,suffix in [('cluster','candidate_by_cluster.csv'),('gsm','candidate_by_source.csv')]:
        tab=pd.crosstab(core[group],core.exploratory_layer).reindex(columns=ORDER,fill_value=0)
        tab['n_core']=tab.sum(axis=1);tab['n_A_plus_B']=tab[ORDER[0]]+tab[ORDER[1]];tab['A_plus_B_fraction_core']=tab.n_A_plus_B/tab.n_core
        save(tab.reset_index(),suffix)
    for group,suffix in [('cluster','Tpex_context_by_cluster.csv'),('gsm','Tpex_context_by_source.csv')]:
        rows=[]
        for k,d in core.groupby(group,sort=True):
            rows.append({group:k,'n':len(d),'median_context_score':d.Tpex_candidate_score.median(),'n_TCF7_detected':int((d.count_TCF7>0).sum()),'n_PDCD1_detected':int((d.count_PDCD1>0).sum()),'n_TOX_detected':int((d.count_TOX>0).sum()),'n_triple_detected':int(d.TCF7_PDCD1_TOX_codetected.sum()),'n_triple_A_or_B':int((d.TCF7_PDCD1_TOX_codetected & d.exploratory_layer.isin(ORDER[:2])).sum()),'interpretation':'CO_DETECTION_ONLY_NOT_TPEX_LIST'})
        save(pd.DataFrame(rows),suffix)
    evidence_role={g:'CANDIDATE_DEFINITION_INTERNAL_CONSISTENCY' for g in PROGRAMS['memory_progenitor_associated']+TERM2}
    evidence_role.update({g:'SAME_RNA_CONTEXT_NOT_INDEPENDENT' for g in PROGRAMS['exhaustion_associated']})
    marker_genes=list(dict.fromkeys(genes+['CD27','CD28','FOS','JUNB','NR4A1','CD69','HLA-DRA','CD74']))
    save(marker_summary(core,expr,counts,['exploratory_layer'],marker_genes,evidence_role),'candidate_marker_evidence.csv')
    save(marker_summary(core,expr,counts,['cluster'],marker_genes,evidence_role),'cluster_marker_evidence.csv')
    save(marker_summary(core,expr,counts,['cluster','gsm'],marker_genes,evidence_role),'cluster_source_marker_evidence.csv.gz')
    log('C3 complete; continuous context and codetection only; no Tpex positive labels')
    contrast=[]; interpretations=[]; concentrated=[]
    all_gsm=sorted(core.gsm.unique())
    for cl,d in core.groupby('cluster',sort=True):
        nc=d.groupby('gsm').size(); dominant=nc.idxmax(); others=d[d.gsm!=dominant]
        for p in PROGRAMS:
            field='score_'+p; overall_delta=d[field].median()-core.loc[core.cluster!=cl,field].median(); valid=[]
            for gsm in all_gsm:
                inside=d[d.gsm==gsm]; rest=core[(core.gsm==gsm)&(core.cluster!=cl)]; ok=len(inside)>=5 and len(rest)>=5
                delta=inside[field].median()-rest[field].median() if ok else np.nan
                contrast.append(dict(cluster=cl,gsm=gsm,program=p,n_cluster=len(inside),n_rest=len(rest),evaluable=ok,median_delta=delta,note='SAME_SOURCE_DESCRIPTIVE_NOT_DONOR_INFERENCE'))
                if ok:valid.append(delta)
            concordant=sum(np.sign(v)==np.sign(overall_delta) for v in valid)
            interpretations.append(dict(cluster=cl,program=p,n_cluster=len(d),sources_nonzero=len(nc),dominant_source=dominant,dominant_source_n=int(nc.max()),dominant_fraction=nc.max()/len(d),n_contrast_evaluable_sources=len(valid),n_same_direction_as_pooled=concordant,pooled_median_delta=overall_delta,interpretation='SOURCE_ASSOCIATED_NOT_UNIFORM' if cl==2 else ('SOURCE_CONCENTRATED_DESCRIPTIVE_ONLY' if cl in [3,4] else 'SOURCE_LEVEL_DESCRIPTION_NOT_DONOR_REPLICATION')))
        if cl in [2,3,4]:
            for sourcegroup,dd in [('dominant_source',d[d.gsm==dominant]),('all_other_sources_pooled',others)]:
                for p in PROGRAMS:concentrated.append(dict(cluster=cl,source_group=sourcegroup,dominant_gsm=dominant,n=len(dd),measure=p,kind='program',value=dd['score_'+p].median()))
                for g in marker_genes:concentrated.append(dict(cluster=cl,source_group=sourcegroup,dominant_gsm=dominant,n=len(dd),measure=g,kind='detection_fraction',value=(counts.loc[dd.index,g]>0).mean()))
    save(pd.DataFrame(contrast),'same_source_cluster_contrasts.csv')
    save(pd.DataFrame(interpretations),'source_aware_interpretation.csv')
    save(pd.DataFrame(concentrated),'C2_C3_C4_dominant_vs_other.csv')
    composition=pd.crosstab(core.cluster,core.gsm).reindex(index=range(7),columns=all_gsm,fill_value=0)
    save(composition.reset_index(),'cluster_source_counts.csv')
    depth=[]
    for group,dd in [('ALL_CORE',core),*list(core.groupby('gsm',sort=True))]:
        for p in PROGRAMS:
            for f in ['nCount','nFeature']:
                xx=np.log1p(dd[f]) if f=='nCount' else dd[f]
                rho=xx.rank(method='average').corr(dd['score_'+p].rank(method='average')) if xx.nunique()>1 and dd['score_'+p].nunique()>1 else np.nan
                depth.append(dict(source=group,n=len(dd),program=p,covariate='log1p_'+f if f=='nCount' else f,spearman_rho=rho,p_value='NOT_COMPUTED_NO_CELL_INFERENCE'))
    save(pd.DataFrame(depth),'depth_score_sensitivity.csv')
    log('C4 complete; source-aware summaries including C2/C3/C4 and non-inferential depth checks')
    sens=[]
    for gsm,dd in scores.groupby('gsm',sort=True):
        co=dd[dd.core]; extra=dd[~dd.core]
        for p in PROGRAMS:
            f='score_'+p; mc=co[f].median(); me=extra[f].median(); ma=dd[f].median()
            sens.append(dict(gsm=gsm,program=p,n_core=len(co),n_extended_only=len(extra),n_extended=len(dd),median_core=mc,median_extended_only=me,median_extended=ma,delta_extended_minus_core=ma-mc,delta_extra_minus_core=me-mc,nesting='CORE_SUBSET_OF_EXTENDED_NO_INDEPENDENT_TEST'))
    save(pd.DataFrame(sens),'core_extended_source_sensitivity.csv')
    extann=read('extended_membership_no_label_transfer.csv').set_index('cell_key')
    oldrows=[]
    for (gsm,oc,tier),keys in extann.groupby(['gsm','original_coarse_cluster','exclusive_tier']).groups.items():
        for p in PROGRAMS:oldrows.append(dict(gsm=gsm,original_coarse_cluster=oc,entry_tier=tier,n=len(keys),program=p,median_score=scores.loc[keys,'score_'+p].median(),new_partition='NOT_CREATED'))
    save(pd.DataFrame(oldrows),'extended_old_coarse_context.csv')
    nested_error=np.max(abs(core[['score_'+p for p in PROGRAMS]].to_numpy()-scores.loc[corekeys,['score_'+p for p in PROGRAMS]].to_numpy()))
    check('core_scores_identical_in_extended', nested_error==0,nested_error)
    check('finite_scores',np.isfinite(scores[['score_'+p for p in PROGRAMS]].to_numpy()).all())
    check('layer_closure',core.exploratory_layer.value_counts().sum()==2698)
    check('cluster_counts_unchanged',core.groupby('cluster').size().to_dict()=={0:946,1:708,2:404,3:303,4:241,5:76,6:20})
    check('no_extended_only_cluster_transfer',set(core.cell_key).isdisjoint(set(extkeys)-set(corekeys)))
    save(pd.DataFrame([dict(cell_key=k,in_core=k in set(corekeys),in_extended=True,in_boundary=k in boundary) for k in extkeys]),'membership_closure.csv.gz')
    log('C5 complete; fixed-baseline nested comparison; extended-only not screened for candidates')
    meta=source_meta.copy(); nco=core.groupby('gsm').size(); nex=scores.groupby('gsm').size()
    meta['n_core']=meta.gsm.map(nco);meta['n_extended']=meta.gsm.map(nex)
    meta['condition_interpretation']='SYMPTOM_STATUS_WITHIN_CAROTID_PLAQUE_NOT_HEALTHY_CONTROL'
    meta['independent_patient_verified']=False;meta['disease_inference_authorized']=False;meta['pseudobulk_authorized']=False
    save(meta,'sample_metadata_disease_preparation.csv')
    missing=[]
    for col in ['clinical_patient_id','symptom','age','sex','race','pooling','technical_replicate','processing_date']:
        bad=meta[col].astype(str).str.match('(?i)^(NA|UNKNOWN|NOT_|NO_SEPARATE)')|meta[col].eq('')
        missing.append(dict(field=col,n_sources=12,n_recorded_nonplaceholder=int((~bad).sum()),n_unknown_or_unconfirmed=int(bad.sum()),status='REQUIRES_SOURCE_SEMANTIC_REVIEW' if bad.any() else 'RECORDED_NOT_CAUSAL_ADJUSTMENT_VALIDATED'))
    save(pd.DataFrame(missing),'metadata_completeness.csv')
    atlas=dec.copy();atlas=atlas.rename(columns={'n':'cell_number','base_working_state':'frozen_working_state'})
    med=cs.pivot(index='cluster',columns='program',values='median_score')
    atlas['relative_max_median_program']=atlas.cluster.map(med.idxmax(axis=1));atlas['dominant_program_caveat']='RELATIVE_MAX_ONLY_NOT_BIOLOGICAL_ACTIVITY_COMPARISON'
    layers=core.groupby('cluster').exploratory_layer.value_counts().unstack(fill_value=0).reindex(columns=ORDER,fill_value=0)
    for lab in ORDER:atlas[lab]=atlas.cluster.map(layers[lab])
    mt=marker_summary(core,expr,counts,['cluster'],['GZMK','IL7R','TCF7','PRF1','MKI67','PDCD1'],evidence_role)
    atlas['marker_detection_description']=atlas.cluster.map(mt.groupby('cluster').apply(lambda d:';'.join(f'{r.gene} {r.detection_fraction:.1%}' for r in d.itertuples()),include_groups=False))
    save(atlas,'CD8_state_atlas.csv')
    log('D complete; metadata/plan only; no condition comparison, disease test, DE or pseudobulk')
    out_summary=dict(task=BASE+'_PHASE_CD',status='NUMERICAL_EXECUTION_COMPLETE_NOT_TPEX_CERTIFICATION',
        core=2698,extended=4088,extended_only=1390,boundary=617,clusters=7,
        layers={str(k):int(v) for k,v in core.exploratory_layer.value_counts().items()},
        pre_C6_layers={str(k):int(v) for k,v in core.loc[core.cluster==6,'pre_C6_rule_layer'].value_counts().items()},
        A_B_total=int(core.exploratory_layer.isin(ORDER[:2]).sum()),
        TCF7_PDCD1_TOX_codetected=int(core.TCF7_PDCD1_TOX_codetected.sum()),
        triple_in_A_B=int((core.TCF7_PDCD1_TOX_codetected & core.exploratory_layer.isin(ORDER[:2])).sum()),
        triple_in_C6=int(core.loc[core.cluster==6,'TCF7_PDCD1_TOX_codetected'].sum()),
        n_sources=12,clinical_patient_id='NA_NOT_LINKED',disease_tests=0,UMAP_recomputed=False,
        boundary_admissions=0,RDS_reads=0,RDS_writes=0,server_connections=0,
        mean_z_baseline='FROZEN_CORE_2698',raw_logdata_closure_max_error=float(error),
        core_extended_score_max_error=float(nested_error))
    js(RUN/'numerical_summary.json',out_summary)
    save(pd.DataFrame(CHECKS),'numerical_qc.csv')
    log('FIGURES START; 4 independent workers x 1 internal thread; unique output paths')
    jobs=['01_program_violins','02_program_featureplots','03_cluster_program_heatmap','04_candidate_layers','05_candidate_marker_dotplot','06_Tpex_context_not_identity','07_source_program_heatmaps','08_extended_sensitivity']
    with ProcessPoolExecutor(max_workers=4) as pool:
        for result in pool.map(figure_worker,jobs):log('FIGURE_COMPLETE '+result)
    post=[]
    for a in lock['inputs']:
        p=ROOT/a['path'];same=p.stat().st_size==a['bytes'] and sha(p)==a['sha256'];post.append({**a,'post_sha256':sha(p),'same':same});check('post_input_'+p.name,same)
    for a in lock['parent_artifacts']:check('post_parent_'+a['path'],sha(ROOT/a['path'])==a['sha256'])
    save(pd.DataFrame(post),'input_integrity_pre_post.csv')
    save(pd.DataFrame(CHECKS),'execution_qc.csv')
    js(RUN/'execution_receipt.json',dict(status='C1_C2_C3_C4_C5_D_EXECUTION_COMPLETE',finished_utc=now(),checks=len(CHECKS),failures=0,plots=8,plot_formats=['PNG','PDF'],method_sha256=sha(TASK),script_sha256=sha(__file__),input_hashes_unchanged=len(post),no_disease=True,no_Mouse=True,no_final_Tpex_list=True))
    log('EXECUTION COMPLETE; new independent layer only; awaiting controller synthesis and visual QA')

if __name__ == '__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['preflight','run']);args=p.parse_args()
    try:
        preflight() if args.stage=='preflight' else analysis()
    except Exception:
        log('ERROR\n'+traceback.format_exc())
        if RUN.exists():pd.DataFrame(CHECKS).to_csv(RUN/('failed_'+args.stage+'_checks.csv'),index=False)
        raise
