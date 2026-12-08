"""Authorized M0 + Phase A only. Read-only source H5AD; no state scoring.

Run with the Python executable recorded in the inherited environment receipt.
Subcommands: preflight, run, verify, seal. All outputs are new sidecars.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01'
OLD = ROOT / 'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
RUN = ROOT / 'results/HUMAN_GSE247238_GSE294291_CD8_ENTRY_PAIRED_STATE_01_v1/run01'
PREFIX = TASK + '_PhaseA_v1'
FREEZE = ROOT / 'results/tables' / (TASK + '_design_freeze_v1.json')
TABLES = ROOT / 'results/tables'
FIGS = ROOT / 'results/figures'
REPORT = ROOT / 'reports' / (TASK + '_PhaseA_executor_evidence_v1.md')
sys.path.insert(0, str(OLD / 'private_packages'))
sys.path.insert(0, str(RUN / 'private_plot_packages'))
for thread_var in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS']:
    os.environ[thread_var] = '1'

def now():
    return datetime.now(timezone.utc).isoformat()

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(2**20), b''):
            h.update(b)
    return h.hexdigest()

def jwrite(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + '\n', encoding='utf-8')

def event(name, **kw):
    RUN.mkdir(parents=True, exist_ok=True)
    row = dict(utc=now(), event=name, **kw)
    with (RUN / 'execution.jsonl').open('a', encoding='utf-8') as f:
        f.write(json.dumps(row, ensure_ascii=False) + '\n')
    print(json.dumps(row, ensure_ascii=False), flush=True)

def table(name, df):
    p = TABLES / (PREFIX + '_' + name + '.csv')
    df.to_csv(p, index=False, encoding='utf-8-sig', na_rep='NA')
    return p

def extract(g, cols):
    """Read selected columns; CSC does not read unrelated expression columns."""
    import numpy as np
    shape = tuple(g.attrs['shape'])
    typ = g.attrs['encoding-type']
    out = np.zeros((shape[0], len(cols)), dtype=np.float64)
    ptr = g['indptr'][:]
    if typ == 'csc_matrix':
        for k, col in enumerate(cols):
            a, b = int(ptr[col]), int(ptr[col+1])
            idx, vals = g['indices'][a:b], g['data'][a:b]
            assert (idx >= 0).all() and (idx < shape[0]).all()
            assert len(set(idx.tolist())) == len(idx), 'duplicate sparse cell/gene coordinates'
            out[idx, k] = vals
    elif typ == 'csr_matrix':
        # Synthetic interface test only; actual frozen input is CSC.
        lookup = {c: k for k, c in enumerate(cols)}
        for row in range(shape[0]):
            a, b = int(ptr[row]), int(ptr[row+1])
            for col, val in zip(g['indices'][a:b], g['data'][a:b]):
                if int(col) in lookup:
                    out[row, lookup[int(col)]] = val
    else:
        raise ValueError(f'Unexpected encoding {typ}')
    return out

def preflight():
    import numpy as np
    import pandas as pd
    import h5py
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    versions = dict(numpy=np.__version__, pandas=pd.__version__, h5py=h5py.__version__, matplotlib=matplotlib.__version__)
    expected = dict(numpy='2.3.5', pandas='3.0.1', h5py='3.14.0')
    assert all(versions[k] == v for k,v in expected.items()), versions
    assert sys.version.startswith('3.12.14'), sys.version
    tests = []
    with tempfile.TemporaryDirectory(prefix='cd8_entry_synthetic_') as td:
        p = Path(td) / 'synthetic.h5'
        with h5py.File(p, 'w') as f:
            for name, ptr, idx, vals in [('csc_matrix',[0,2,3,4],[0,2,1,0],[1,4,3,2]), ('csr_matrix',[0,2,3,4],[0,2,1,0],[1,2,3,4])]:
                g=f.create_group(name); g.attrs['shape']=[3,3]; g.attrs['encoding-type']=name
                for key, arr in [('indptr',ptr),('indices',idx),('data',vals)]: g.create_dataset(key,data=arr)
        with h5py.File(p,'r') as f:
            for name in f:
                actual=extract(f[name],[2,0]); assert np.array_equal(actual, [[2,1],[0,0],[0,4]])
                tests.append(name+'_cell_gene_axis_extraction_PASS')
        x=pd.DataFrame({'unit':['p1','p1','p2'],'value':[1.,0.,np.nan]})
        ag=x.groupby('unit').value.sum(min_count=1)
        assert ag.p1==1 and pd.isna(ag.p2); tests.append('zero_vs_NA_grouping_PASS')
        fig,ax=plt.subplots(); ax.bar(['synthetic'],[1]); fig.savefig(Path(td)/'test.png'); plt.close(fig)
        tests.append('static_PNG_renderer_PASS')
    jwrite(RUN/'environment_receipt.json', dict(utc=now(), python=sys.version, executable=sys.executable,
        private_packages=str(OLD/'private_packages'), versions=versions, tests=tests, real_data_read=False,
        implementation_sha256=sha(__file__), resource=dict(location='local',workers=1,internal_threads=1,
        memory_budget_GB=2,reason='One small fixed lineage panel; CSC column reads and vectorized rules; multiprocessing adds I/O and copies.')))
    event('ENVIRONMENT_PREFLIGHT_PASS', tests=len(tests), real_expression_read=False)

def setup_plot():
    import subprocess
    packages=['matplotlib==3.10.7','contourpy==1.3.3','cycler==0.12.1',
              'fonttools==4.60.1','kiwisolver==1.4.9','pyparsing==3.2.5']
    cmd=[sys.executable,'-m','pip','install','--target',str(RUN/'private_plot_packages'),
         '--no-deps','--only-binary=:all:','--index-url','https://pypi.org/simple',
         '--retries','1','--timeout','30','--report',str(RUN/'plot_dependency_install_report.json'),*packages]
    event('PRIVATE_PLOT_DEPENDENCY_INSTALL_START',packages=packages,shared_environment_changed=False)
    result=subprocess.run(cmd,capture_output=True,text=True,encoding='utf-8',errors='replace')
    (RUN/'plot_dependency_install.stdout.log').write_text(result.stdout,encoding='utf-8')
    (RUN/'plot_dependency_install.stderr.log').write_text(result.stderr,encoding='utf-8')
    event('PRIVATE_PLOT_DEPENDENCY_INSTALL_END',exit_code=result.returncode)
    if result.returncode: raise RuntimeError('Private plot dependency install failed; inspect saved logs')

def decode(v):
    return v.decode() if isinstance(v,bytes) else str(v)

def hcol(g):
    import h5py
    if isinstance(g,h5py.Dataset): return [decode(x) for x in g[:]]
    cats=[decode(x) for x in g['categories'][:]]
    return [cats[int(i)] if i>=0 else None for i in g['codes'][:]]

def evaluate(counts, obs, panels):
    import pandas as pd
    det = counts.ge(1)
    n = lambda key: det[panels[key]].sum(axis=1)
    r=pd.DataFrame(index=obs.index)
    r['CD3_n']=n('CD3'); r['alpha_beta_support_n']=n('alpha_beta_support')
    r['T_support']=(r.CD3_n>=1)&(r.alpha_beta_support_n>=1)
    r['CD8A_detected']=det.CD8A; r['CD8B_detected']=det.CD8B
    r['gamma_delta_n']=n('gamma_delta_all')
    r['gamma_delta_flag']=(n('gamma_delta_constant')>=1)&(r.gamma_delta_n>=2)
    r['NK_flag']=det.TYROBP&det.FCER1G&(det[['KLRD1','GNLY','FCGR3A']].sum(axis=1)>=1)
    r['competing_CD4_flag']=det.CD4&(det[['IL6R','CD40LG','FOXP3']].sum(axis=1)>=1)
    for key in ['myeloid_boundary','B_boundary','mural_boundary','endothelial_boundary']:
        r[key+'_flag']=n(key)>=2
    flags=[c for c in r if c.endswith('_flag')]
    r['any_lineage_conflict']=r[flags].any(axis=1)
    r['core_proposal']=obs.author_T & r.T_support & det.CD8B & ~r.any_lineage_conflict
    r['extended_addition_proposal']=obs.author_CD8 & r.T_support & det.CD8A & ~det.CD8B & ~r.any_lineage_conflict
    r['extended_proposal']=r.core_proposal|r.extended_addition_proposal
    r['outside_rescue_review']=~obs.author_T & r.T_support & det.CD8B
    r['T_boundary_hold']=obs.author_T & ~r.extended_proposal
    r['boundary_proposal']=r.T_boundary_hold|r.outside_rescue_review
    r['routing']='keep_outside'
    r.loc[r.T_boundary_hold,'routing']='HOLD_insufficient_CD8_or_T_evidence'
    r.loc[obs.author_T&r.any_lineage_conflict,'routing']='boundary_multigene_lineage_conflict'
    r.loc[r.outside_rescue_review,'routing']='outside_rescue_review'
    r.loc[r.extended_addition_proposal,'routing']='extended_addition_proposal'
    r.loc[r.core_proposal,'routing']='core_proposal'
    r['boundary_reasons']=r[flags].apply(lambda row:';'.join(k for k,v in row.items() if v),axis=1)
    r.loc[r.T_boundary_hold & ~r.T_support,'boundary_reasons']+=';insufficient_multi_gene_T_support'
    r.loc[r.T_boundary_hold & ~det.CD8B,'boundary_reasons']+=';CD8B_not_detected'
    r.loc[r.outside_rescue_review,'boundary_reasons']+=';outside_author_T_domain_not_auto_admitted'
    r['boundary_reasons']=r.boundary_reasons.str.strip(';')
    r['NK_interpretation']='NOT_FLAGGED'
    r.loc[r.NK_flag & ~r.T_support,'NK_interpretation']='NK_supported_boundary_not_final_identity'
    r.loc[r.NK_flag & r.T_support,'NK_interpretation']='mixed_T_NK_RNA_unresolved'
    r['gamma_delta_interpretation']='NOT_FLAGGED'
    r.loc[r.gamma_delta_flag,'gamma_delta_interpretation']='multigene_gamma_delta_boundary'
    r.loc[r.gamma_delta_flag&r.T_support,'gamma_delta_interpretation']='mixed_alpha_beta_gamma_delta_RNA_unresolved'
    return r

def run():
    import numpy as np
    import pandas as pd
    import h5py
    assert (RUN/'environment_receipt.json').exists(), 'Run preflight first'
    assert not (RUN/'numeric_complete.json').exists(), 'Do not repeat completed Phase A'
    env=json.loads((RUN/'environment_receipt.json').read_text(encoding='utf-8'))
    assert env['implementation_sha256']==sha(__file__), 'implementation changed since environment receipt'
    freeze=json.loads(FREEZE.read_text(encoding='utf-8'))
    inputs=list({x['path']:x for x in freeze['inputs']+[freeze['book'],freeze['program']]}.values())
    inputs += [dict(path=str(FREEZE), bytes=FREEZE.stat().st_size, sha256=sha(FREEZE))]
    inputs += [dict(path=str(ROOT/f),bytes=(ROOT/f).stat().st_size,sha256=sha(ROOT/f),administrative=True) for f in ['PROJECT_CURRENT.md','STATUS.md']]
    errata=TABLES/'HUMAN-ARTERY-COHORT-DELTA-FEASIBILITY-01_documentation_errata_v1.csv'
    inputs += [dict(path=str(errata),bytes=errata.stat().st_size,sha256=sha(errata))]
    rows=[]
    for x in inputs:
        p=Path(x['path']); actual=sha(p)
        rows.append(dict(**x,actual_pre_sha256=actual,actual_pre_bytes=p.stat().st_size,
                         pre_match=actual==x['sha256'] and p.stat().st_size==x['bytes']))
    table('input_protection_pre',pd.DataFrame(rows))
    assert all(x['pre_match'] for x in rows), 'Frozen input mismatch'
    jwrite(RUN/'input_baseline.json',rows)
    jwrite(RUN/'authorization_scope.json',dict(utc=now(),authority='USER_EXPLICIT_M0_PLUS_PHASE_A_ONLY',
        original_design_status_preserved=True,scientific_rule_changes=False,
        documentation_erratum='20/50 are pragmatic descriptive coverage thresholds; 5% applies only to count proportions at n=20, not continuous-score precision or power.',
        phase_B=False,phase_C=False,Tpex_screening=False,metadata_version='author released 14641 cells / 17 patients / 33 tissues'))
    obs=pd.read_csv(OLD/'author_obs.csv')
    genes=pd.read_csv(OLD/'gene_key_audit.csv')
    obs['author_cell_id']=obs['_index']
    obs['cell_key']=obs.original_sample+'|'+obs.author_cell_id
    obs['source_row_index']=np.arange(len(obs))
    obs['author_T']=obs.final_high_level_celltype.eq('T-cell')
    obs['author_CD8']=obs.final_low_level_celltype.isin(['CD8_TEM','CD8_TEFF'])
    assert len(obs)==14641 and len(genes)==28816 and obs.cell_key.is_unique
    assert obs.patient.nunique()==17 and obs.original_sample.nunique()==33
    assert obs.author_T.sum()==4401 and obs.author_CD8.sum()==1894
    assert (obs.patient+'_'+obs.condition).equals(obs.original_sample)
    assert genes.ensembl_id.is_unique
    spec=json.loads(Path(freeze['program']['path']).read_text(encoding='utf-8'))
    # Only lineage section is accessed; state programs are never evaluated.
    panels=spec['lineage']
    fixed=list(dict.fromkeys(g for key,gs in panels.items() if key!='gamma_delta_feature_prefixes' for g in gs))
    prefix_genes=genes.loc[genes.symbol.fillna('').str.startswith(tuple(panels['gamma_delta_feature_prefixes'])),'symbol'].tolist()
    panel_genes=list(dict.fromkeys(fixed+prefix_genes))
    audit=[]
    for g in panel_genes:
        matches=genes.index[genes.symbol.eq(g)].tolist()
        audit.append(dict(requested_symbol=g,matched_symbol=g if len(matches)==1 else None,
            n_feature_matches=len(matches),feature_index=matches[0] if len(matches)==1 else None,
            ensembl_id=genes.loc[matches[0],'ensembl_id'] if len(matches)==1 else None,
            mapping_rule='EXACT_HGNC_SYMBOL_NO_FUZZY_ALIAS',status='PASS' if len(matches)==1 else 'MISSING' if not matches else 'DUPLICATE_AMBIGUOUS',
            groups=';'.join(k for k,gs in panels.items() if g in gs) or 'actual_TRDV_TRGV_feature'))
    table('gene_mapping',pd.DataFrame(audit))
    jwrite(RUN/'gene_inventory.json',dict(total_features=len(genes),unique_ensembl=genes.ensembl_id.nunique(),
        duplicated_symbols=int(genes.symbol.duplicated(keep=False).sum()),
        actual_TRDV_TRGV_features=prefix_genes,missing_marker_is_zero=False))
    # Missing noncritical genes must not silently turn a conflict into FALSE.
    # Return before calling any entry rule if its required field is unavailable.
    assert all(x['status']=='PASS' for x in audit), 'M0 HOLD: unavailable or ambiguous lineage rule fields; see gene mapping'
    panels['gamma_delta_all']=list(dict.fromkeys(panels['gamma_delta_constant']+prefix_genes))
    indices=[int(x['feature_index']) for x in audit]
    hpath=Path(freeze['inputs'][0]['path'])
    counts={}
    with h5py.File(hpath,'r') as f:
        for c in ['_index','original_sample','patient','condition','final_high_level_celltype','final_low_level_celltype']:
            assert hcol(f['obs'][c])==obs[c].astype(str).tolist(), f'obs order mismatch {c}'
        assert hcol(f['var/gene_id'])==genes.ensembl_id.tolist()
        assert hcol(f['var/HGNC_NAME'])==genes.symbol.fillna('nan').astype(str).tolist()
        for layer in ['raw','cellbender']:
            g=f['layers/'+layer]
            assert tuple(g.attrs['shape'])==(14641,28816) and g.attrs['encoding-type']=='csc_matrix'
        event('M0_PASS',author_cells=14641,author_T=4401,author_CD8=1894,
            lineage_features=len(panel_genes), count_layer_full_audit='REUSED_HASH_VERIFIED',no_normalization=True)
        jwrite(RUN/'M0_receipt.json',dict(status='PASS',utc=now(),frozen_inputs=len(rows),
            scientific_definition_unchanged=True,marker_count=len(panel_genes),n_cells=14641,n_genes=28816,
            full_count_layer_audit_reused=True,cell_axis_and_metadata_order_verified=True))
        for layer in ['cellbender','raw']:
            a=extract(f['layers/'+layer],indices)
            assert np.isfinite(a).all() and (a>=0).all() and (a==np.rint(a)).all()
            counts[layer]=pd.DataFrame(a,index=obs.index,columns=panel_genes).astype('int64')
            event('FIXED_LINEAGE_PANEL_READ',layer=layer,genes=len(panel_genes),cells=len(obs),state_genes_scored=0)
    keep=['source_row_index','cell_key','author_cell_id','patient','condition','original_sample','batch','preparation_kit',
          'final_high_level_celltype','final_low_level_celltype','author_T','author_CD8','scDblFinder.class','scDblFinder.score']
    r=evaluate(counts['cellbender'],obs,panels)
    raw=evaluate(counts['raw'],obs,panels)
    e=pd.concat([obs[keep],r],axis=1)
    e['doublet_score_gt_0_5']=obs['scDblFinder.score'].gt(.5).astype('boolean')
    e.loc[obs['scDblFinder.score'].isna(),'doublet_score_gt_0_5']=pd.NA
    for name in ['T_support','CD8A_detected','CD8B_detected','gamma_delta_flag','NK_flag','competing_CD4_flag',
                 'any_lineage_conflict','core_proposal','extended_proposal','routing']:
        e['raw_'+name]=raw[name]
    e['raw_cellbender_routing_disagreement']=r.routing.ne(raw.routing)
    e['raw_only_CD8B']=raw.CD8B_detected & ~r.CD8B_detected
    e['raw_only_T_support']=raw.T_support & ~r.T_support
    e['raw_only_core_support']=raw.core_proposal & ~r.core_proposal
    e['cellbender_only_core_routing']=r.core_proposal & ~raw.core_proposal
    e=pd.concat([e,counts['cellbender'].add_prefix('cellbender_'),counts['raw'].add_prefix('raw_count_')],axis=1)
    table('all_author_T_cell_evidence',e[e.author_T])
    table('outside_lineage_scan',e[~e.author_T])
    table('outside_rescue_review',e[e.outside_rescue_review])
    for name in ['core','extended','boundary']:
        table(name+'_proposal',e.loc[e[name+'_proposal'],keep+list(r.columns)+['doublet_score_gt_0_5','raw_cellbender_routing_disagreement']])
    table('raw_cellbender_disagreement',e[e.raw_cellbender_routing_disagreement])
    route=e.groupby(['author_T','author_CD8','final_low_level_celltype','routing'],dropna=False).size().rename('n').reset_index()
    table('routing_summary',route)
    source=pd.read_csv(TABLES/'HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01_author_tissue_source_decision_v1.csv')
    assert source.original_sample.is_unique
    coverage=[]
    for (pat,cond,sample),d in e.groupby(['patient','condition','original_sample'],sort=False):
        x=dict(patient=pat,condition=cond,original_sample=sample,n_all=len(d),n_author_T=int(d.author_T.sum()),n_author_CD8=int(d.author_CD8.sum()))
        for c in ['core_proposal','extended_addition_proposal','extended_proposal','T_boundary_hold','outside_rescue_review','boundary_proposal']:
            x['n_'+c]=int(d[c].sum())
        x['n_core_score_flag']=int((d.core_proposal&d.doublet_score_gt_0_5.fillna(False)).sum())
        x['n_core_score_missing']=int((d.core_proposal&d.doublet_score_gt_0_5.isna()).sum())
        x['n_core_without_score_gt05_shadow']=x['n_core_proposal']-x['n_core_score_flag']
        x['n_T_routing_raw_cellbender_disagreement']=int((d.author_T&d.raw_cellbender_routing_disagreement).sum())
        for c in [c for c in r if c.endswith('_flag')]: x['n_T_'+c]=int((d.author_T&d[c]).sum())
        coverage.append(x)
    cov=pd.DataFrame(coverage).merge(source[['original_sample','gse','tissue','batch','gsm_supported_candidate','mapping_status',
        'exact_cell_level_GSM_link_certified','author_metadata_patient_tissue_status']],on='original_sample',validate='one_to_one')
    table('patient_tissue_coverage',cov)
    parent_pairs=pd.read_csv(TABLES/'HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01_paired_design_coverage_v1.csv')
    pairs=[]
    for pat,d in cov.groupby('patient',sort=False):
        x=dict(patient=pat,gse=d.gse.iloc[0],paired_tissues={'Control','Plaque'}.issubset(set(d.condition)))
        for cond,side in [('Control','early'),('Plaque','plaque')]:
            part=d[d.condition.eq(cond)]
            for col in ['n_author_T','n_author_CD8','n_core_proposal','n_extended_proposal','n_boundary_proposal','n_core_without_score_gt05_shadow']:
                x[side+'_'+col]=int(part.iloc[0][col]) if len(part)==1 else None
        parent=parent_pairs[parent_pairs.patient.eq(pat)].iloc[0]
        x['barcode_supported_both_sides']=bool(parent.barcode_supported_both_sides)
        x['same_recorded_batch']=bool(parent.same_recorded_batch)
        for setname,col in [('core','n_core_proposal'),('extended','n_extended_proposal'),('core_scoreflag_shadow','n_core_without_score_gt05_shadow')]:
            for threshold in [20,50]:
                x[f'{setname}_both_ge{threshold}']=bool(x['paired_tissues'] and min(x['early_'+col],x['plaque_'+col])>=threshold)
        x['source_supported_core_ge20']=x['core_both_ge20'] and x['barcode_supported_both_sides']
        x['same_batch_core_ge20']=x['core_both_ge20'] and x['same_recorded_batch']
        x['source_and_same_batch_core_ge20']=x['source_supported_core_ge20'] and x['same_recorded_batch']
        x['coverage_interpretation']='DESCRIPTIVE_COVERAGE_ONLY_NOT_POWER_OR_SCORE_PRECISION'
        x['Phase_B_C']='NOT_EXECUTED_NOT_AUTHORIZED'
        pairs.append(x)
    pair=pd.DataFrame(pairs); table('patient_paired_coverage',pair)
    flags=[]
    for label,mask in [('all_author_T',e.author_T),('author_CD8',e.author_CD8),('core_proposal',e.core_proposal),
                       ('extended_addition',e.extended_addition_proposal),('boundary',e.boundary_proposal)]:
        d=e[mask]
        for flag in ['gamma_delta_flag','NK_flag','competing_CD4_flag','myeloid_boundary_flag','B_boundary_flag','mural_boundary_flag',
                     'endothelial_boundary_flag','doublet_score_gt_0_5','raw_cellbender_routing_disagreement']:
            flags.append(dict(domain=label,n_cells=len(d),flag=flag,n_flag=int(d[flag].fillna(False).sum()),n_NA=int(d[flag].isna().sum()),
                              meaning='review_evidence_not_confirmed_nonT_or_doublet'))
    table('boundary_flag_summary',pd.DataFrame(flags))
    summary=dict(utc=now(),status='PHASE_A_COMPLETE_AWAITING_CONTROLLER_REVIEW',n_all=len(e),n_author_T=int(e.author_T.sum()),
        n_author_CD8=int(e.author_CD8.sum()),core=int(e.core_proposal.sum()),extended_addition=int(e.extended_addition_proposal.sum()),
        extended=int(e.extended_proposal.sum()),boundary=int(e.boundary_proposal.sum()),T_boundary=int(e.T_boundary_hold.sum()),
        outside_rescue_review=int(e.outside_rescue_review.sum()),source_supported_core_ge20=int(pair.source_supported_core_ge20.sum()),
        source_and_same_batch_core_ge20=int(pair.source_and_same_batch_core_ge20.sum()),
        core_both_ge20=int(pair.core_both_ge20.sum()),core_both_ge50=int(pair.core_both_ge50.sum()),
        extended_both_ge20=int(pair.extended_both_ge20.sum()),extended_both_ge50=int(pair.extended_both_ge50.sum()),
        source_metadata_version_bound=True,raw_GSM_cell_provenance_certified=False,
        core_is_formally_frozen=False,phase_B_executed=False,phase_C_executed=False,Tpex_screening=False,
        implementation_sha256=sha(__file__))
    plot(e,cov,counts['cellbender'],panel_genes)
    jwrite(RUN/'numeric_complete.json',summary)
    post=[]
    for x in rows:
        y=dict(x,post_sha256=sha(x['path']),post_bytes=Path(x['path']).stat().st_size)
        y['pre_post_same']=y['post_sha256']==x['actual_pre_sha256'] and y['post_bytes']==x['actual_pre_bytes']; post.append(y)
    table('input_protection_post',pd.DataFrame(post)); assert all(x['pre_post_same'] for x in post)
    event('PHASE_A_NUMERIC_COMPLETE',**{k:v for k,v in summary.items() if k!='utc'})

def plot(e,cov,counts,genes):
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,axs=plt.subplots(1,2,figsize=(14,7),gridspec_kw={'width_ratios':[1,1.5]})
    labels=['Core proposal','Extended-only','T boundary / HOLD','Outside rescue review']
    vals=[e.core_proposal.sum(),e.extended_addition_proposal.sum(),e.T_boundary_hold.sum(),e.outside_rescue_review.sum()]
    colors=['#356B8C','#C69546','#8B8B8B','#745D81']
    axs[0].barh(labels,vals,color=colors); axs[0].invert_yaxis(); axs[0].set_xlim(0,max(vals)*1.25)
    for i,v in enumerate(vals): axs[0].text(v+15,i,str(v),va='center')
    axs[0].set_xlabel('Cells; mutually exclusive proposal routes')
    axs[0].set_title('A. Fixed lineage entry routing')
    pats=sorted(cov.patient.unique(),key=lambda s:int(s[3:])); ypos=np.arange(len(pats))
    for offset,condition,color,label in [(-.18,'Control','#356B8C','Adjacent early lesion'),(.18,'Plaque','#C69546','Advanced plaque')]:
        vals=[]
        for p in pats:
            d=cov[(cov.patient==p)&(cov.condition==condition)]
            vals.append(float(d.iloc[0].n_core_proposal) if len(d) else np.nan)
        axs[1].barh(ypos+offset,vals,height=.34,color=color,label=label)
        for i,v in enumerate(vals):
            if np.isnan(v): axs[1].text(3,i+offset,'NA',va='center',fontsize=8)
    axs[1].set_yticks(ypos,pats); axs[1].invert_yaxis(); axs[1].legend(frameon=False,loc='lower right')
    axs[1].set_xlabel('Core proposal cells per patient and tissue'); axs[1].set_title('B. Patient denominators (all 17 patients)')
    fig.suptitle('GSE247238 / GSE294291 | Phase A entry proposals',y=.995,fontsize=14)
    fig.text(.02,.012,'Author release: 14,641 cells / 33 tissues. CellBender integer detection >=1; fixed multi-marker rules.\nSame-study resources, not independent cohorts. Outside rescue not admitted; proposals not frozen. No state / Tpex analysis.',fontsize=9)
    fig.tight_layout(rect=[0,.07,1,.965]); fig.savefig(FIGS/(PREFIX+'_entry_and_patient_coverage.png'),dpi=220); plt.close(fig)
    groups=[('Core proposal',e.core_proposal),('Extended-only',e.extended_addition_proposal),('T boundary / HOLD',e.T_boundary_hold),('Outside rescue',e.outside_rescue_review)]
    shown=['CD3D','CD3E','TRAC','TRBC1','CD8A','CD8B','TRDC','TRGC1','TRGC2','TYROBP','FCER1G','GNLY','NKG7',
           'CD4','IL6R','LST1','LYZ','MS4A1','ACTA2','TAGLN','PECAM1','VWF']
    mat=np.array([counts.loc[mask,shown].ge(1).mean().values*100 if mask.sum() else np.full(len(shown),np.nan) for _,mask in groups])
    fig,ax=plt.subplots(figsize=(15,4.3))
    im=ax.imshow(mat,vmin=0,vmax=100,cmap='Blues',aspect='auto')
    ax.set_xticks(np.arange(len(shown)),shown,rotation=55,ha='right'); ax.set_yticks(np.arange(4),[f'{label} (n={int(mask.sum())})' for label,mask in groups])
    fig.colorbar(im,ax=ax,label='Cells with count >=1 (%)',shrink=.8)
    ax.set_title('Fixed lineage-marker detection by proposal route | no new clustering')
    fig.text(.02,.018,'Source: author release, CellBender counts; pooled cells for entry-QA only, not patient-level inference.\nShared cytotoxic markers are not NK exclusions. Boundary flags are not confirmed non-T identities. Phase A v1.',fontsize=9)
    fig.tight_layout(rect=[0,.10,1,1]); fig.savefig(FIGS/(PREFIX+'_lineage_evidence.png'),dpi=220); plt.close(fig)

def verify():
    """Independent boolean implementation from exported counts, not rerunning models."""
    import pandas as pd
    import numpy as np
    a=pd.read_csv(TABLES/(PREFIX+'_all_author_T_cell_evidence.csv'),keep_default_na=False)
    b=pd.read_csv(TABLES/(PREFIX+'_outside_lineage_scan.csv'),keep_default_na=False)
    e=pd.concat([a,b],ignore_index=True)
    checks=[]
    def check(name,passed,detail=''):
        checks.append(dict(check=name,status='PASS' if passed else 'FAIL',detail=str(detail)))
    n=lambda names:e[['cellbender_'+g for g in names]].astype(float).ge(1).sum(axis=1)
    t=(n(['CD3D','CD3E','CD3G'])>0)&(n(['TRAC','TRBC1','TRBC2'])>0)
    gdgenes=[c.removeprefix('cellbender_') for c in e if c.startswith(('cellbender_TRDV','cellbender_TRGV'))]+['TRDC','TRGC1','TRGC2']
    gd=(n(['TRDC','TRGC1','TRGC2'])>0)&(n(gdgenes)>=2)
    nk=(n(['TYROBP','FCER1G'])==2)&(n(['KLRD1','GNLY','FCGR3A'])>0)
    cd4=(n(['CD4'])==1)&(n(['IL6R','CD40LG','FOXP3'])>0)
    cross=pd.Series(False,index=e.index)
    for names in [['LST1','LYZ','CTSS'],['MS4A1','CD79A','CD79B'],['ACTA2','TAGLN','MYH11'],['PECAM1','VWF','KDR']]:cross |= n(names)>=2
    core=e.author_T&t&(n(['CD8B'])==1)&~(gd|nk|cd4|cross)
    add=e.author_CD8&t&(n(['CD8A'])==1)&(n(['CD8B'])==0)&~(gd|nk|cd4|cross)
    outside=~e.author_T&t&(n(['CD8B'])==1)
    for name,calc,field in [('T support',t,'T_support'),('gamma delta',gd,'gamma_delta_flag'),('NK',nk,'NK_flag'),
                          ('core',core,'core_proposal'),('extended addition',add,'extended_addition_proposal'),('outside',outside,'outside_rescue_review')]:
        check('independent_'+name,np.array_equal(calc,e[field]),f'n={int(calc.sum())}')
    check('all_cells_unique_closure',len(e)==14641 and e.cell_key.is_unique and sorted(e.source_row_index)==list(range(14641)))
    check('author_T_closure',len(a)==4401)
    check('author_CD8_closure',int(e.author_CD8.sum())==1894)
    check('core_subset_extended',bool((~e.core_proposal|e.extended_proposal).all()))
    check('boundary_disjoint_extended',not (e.boundary_proposal&e.extended_proposal).any())
    check('T_routes_partition',int(e.extended_proposal.sum()+e.T_boundary_hold.sum())==4401)
    check('outside_not_admitted',not (e.outside_rescue_review&e.extended_proposal).any())
    cov=pd.read_csv(TABLES/(PREFIX+'_patient_tissue_coverage.csv'))
    for name,field in [('core_proposal','core_proposal'),('extended_proposal','extended_proposal'),('boundary_proposal','boundary_proposal')]:
        observed=e.groupby('original_sample')[field].sum()
        check('patient_'+name,all(int(r['n_'+name])==int(observed[r.original_sample]) for _,r in cov.iterrows()))
    pair=pd.read_csv(TABLES/(PREFIX+'_patient_paired_coverage.csv'))
    check('patient_tissue_grain',len(cov)==33 and cov.original_sample.is_unique and len(pair)==17 and pair.patient.is_unique)
    check('missing_tissue_NA',pd.isna(pair.loc[pair.patient.eq('CAR1'),'early_n_core_proposal']).all())
    check('paired_threshold_recompute',all(bool(r.core_both_ge20)==(pd.notna(r.early_n_core_proposal) and r.early_n_core_proposal>=20 and r.plaque_n_core_proposal>=20) for _,r in pair.iterrows()))
    baseline=json.loads((RUN/'input_baseline.json').read_text(encoding='utf-8'))
    check('all_inputs_current_unchanged',all(sha(x['path'])==x['actual_pre_sha256'] for x in baseline),len(baseline))
    s=json.loads((RUN/'numeric_complete.json').read_text())
    check('not_B_C_Tpex',not any(s[x] for x in ['phase_B_executed','phase_C_executed','Tpex_screening']))
    table('independent_QA',pd.DataFrame(checks))
    assert all(x['status']=='PASS' for x in checks)
    jwrite(RUN/'independent_QA_receipt.json',dict(utc=now(),checks=len(checks),fail=0,
        method='Second boolean implementation from exported fixed marker counts; closure and grouping recomputed, no re-scoring or model.',
        environment=sha(RUN/'environment_receipt.json')))
    event('INDEPENDENT_QA_PASS',checks=len(checks))

def seal():
    import pandas as pd
    assert REPORT.exists() and (RUN/'independent_QA_receipt.json').exists() and (RUN/'visual_QA.json').exists()
    assert not (RUN/'completion_receipt.json').exists(), 'already sealed'
    baseline=json.loads((RUN/'input_baseline.json').read_text(encoding='utf-8'))
    assert all(sha(x['path'])==x['actual_pre_sha256'] for x in baseline)
    event('AUTHORIZED_SCOPE_COMPLETE_STOPPED',Phase_B=False,Phase_C=False,formal_entry_freeze=False)
    (RUN/'execution.jsonl.sealed').write_bytes((RUN/'execution.jsonl').read_bytes())
    paths=[p for p in RUN.rglob('*') if 'private_plot_packages' not in p.parts]+list(TABLES.glob(PREFIX+'*.csv'))+list(FIGS.glob(PREFIX+'*.png'))+[REPORT,Path(__file__)]
    rows=[]
    for p in sorted(set(p for p in paths if p.is_file())):
        row=dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p),rows=None)
        if p.suffix=='.csv': row['rows']=len(pd.read_csv(p))
        rows.append(row)
    manifest=table('output_manifest',pd.DataFrame(rows))
    jwrite(RUN/'completion_receipt.json',dict(utc=now(),status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW_STOPPED',
        manifest=str(manifest),manifest_sha256=sha(manifest),artifacts=len(rows),
        all_inputs_unchanged=True,scientific_states_modified=False,Phase_B=False,Phase_C=False,Tpex=False))
    print(json.dumps(dict(manifest=str(manifest),artifacts=len(rows)),ensure_ascii=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('stage',choices=['setup_plot','preflight','run','verify','seal']); args=p.parse_args()
    try: globals()[args.stage]()
    except Exception as ex:
        event('RETURN_OR_TECHNICAL_ERROR',stage=args.stage,error=repr(ex))
        raise
