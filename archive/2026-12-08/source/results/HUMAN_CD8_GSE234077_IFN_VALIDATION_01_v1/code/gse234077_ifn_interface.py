"""Safe author-table bridge. Default self-test uses synthetic inputs only."""
from pathlib import Path
import csv, json, sys, os, importlib.util, hashlib
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
B=Path(__file__).resolve().parents[1]
R=B/'results/HUMAN_CD8_GSE234077_IFN_VALIDATION_01_v1'
sys.path.insert(0,str(B/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'))
import numpy as np
import pandas as pd
import scipy

def bridge(public, author, provenance):
    """No trimming, prefix guesses, label inference or silent unmatched discard."""
    if not provenance.get('author_final_version_confirmed') or not provenance.get('qc_conflicts_resolved') or not provenance.get('sample_donor_pool_mapping_confirmed'):
        raise ValueError('AUTHOR_FINAL_QC_PROVENANCE_NOT_CONFIRMED')
    scope=provenance.get('annotation_table_scope')
    if scope not in ['all_public_barcodes','exhaustive_final_kept_only']:raise ValueError('AUTHOR_TABLE_SCOPE_UNRESOLVED')
    for d in author:
        if not all(k in d for k in ['library','original_barcode','author_final_keep','celltype','lymphoid_subtype']):raise ValueError('REQUIRED_FIELD_MISSING')
        if d['author_final_keep'] not in ['TRUE','FALSE']:raise ValueError('KEEP_MUST_BE_EXPLICIT_BOOLEAN')
        if d['author_final_keep']=='TRUE' and (not d['celltype'] or not d['lymphoid_subtype']):raise ValueError('FINAL_KEPT_ANNOTATION_MISSING')
    def index(rows):
        out={}
        for x in rows:
            key=(x['library'],x['original_barcode'])
            if not all(key) or key in out:raise ValueError('EMPTY_OR_DUPLICATE_COMPOSITE_KEY')
            out[key]=x
        return out
    p=index(public);a=index(author);extra=set(a)-set(p);missing=set(p)-set(a)
    if extra:raise ValueError('AUTHOR_UNMATCHED_PUBLIC_KEYS:'+str(len(extra)))
    if scope=='all_public_barcodes' and missing:raise ValueError('INCOMPLETE_ALL_PUBLIC_ANNOTATION')
    if scope=='exhaustive_final_kept_only' and any(x['author_final_keep']!='TRUE' for x in author):raise ValueError('FINAL_ONLY_SCOPE_CONTRADICTION')
    joined=[]
    for key,x in p.items():
        y=dict(x)
        if key in a:
            for k in ['author_final_keep','celltype','lymphoid_subtype','author_cell_id','donor_id']:y[k]=a[key].get(k,'')
        else:y.update(author_final_keep='FALSE',celltype='',lymphoid_subtype='',author_cell_id='',donor_id='')
        y['author_join_status']='EXACT_COMPOSITE_KEY' if key in a else 'EXCLUDED_BY_EXPLICIT_EXHAUSTIVE_FINAL_LIST'
        joined.append(y)
    return joined,{'n_public':len(p),'n_author':len(a),'n_exact':len(a),'author_unmatched':0,'n_public_absent_author':len(missing),'duplicate_keys':0,'implicit_suffix_or_prefix_repair':False}

def explicit_rename(author, mapping):
    """Use only an author-documented exact ID->library/original_barcode map."""
    mi={x['author_cell_id']:x for x in mapping}
    if len(mi)!=len(mapping):raise ValueError('DUPLICATE_AUTHOR_ID_MAP')
    keys=[(x['library'],x['original_barcode']) for x in mapping]
    if len(set(keys))!=len(keys):raise ValueError('NONBIJECTIVE_RENAME_MAP')
    out=[]
    for x in author:
        if x['author_cell_id'] not in mi:raise ValueError('UNMAPPED_AUTHOR_ID')
        y=dict(x);y.update({k:mi[x['author_cell_id']][k] for k in ['library','original_barcode']});out.append(y)
    return out

def self_test():
    target=R/'preflight/PYTHON_INTERFACE_PASS.json'
    assert not target.exists(),'Reuse completed preflight'
    checks=[]
    def ck(n,v):checks.append({'check':n,'pass':bool(v)});assert v,n
    def rejects(n,fn):
        try:fn()
        except ValueError:ck(n,True);return
        ck(n,False)
    public=[{'library':'L1','original_barcode':'AA-1'},{'library':'L2','original_barcode':'AA-1'},{'library':'L1','original_barcode':'BB-1'}]
    author=[dict(x,author_final_keep='TRUE',celltype='synthetic CD8',lymphoid_subtype='synthetic memory') for x in public[:2]]
    prov={'author_final_version_confirmed':True,'qc_conflicts_resolved':True,'sample_donor_pool_mapping_confirmed':True,'annotation_table_scope':'exhaustive_final_kept_only'}
    out,rec=bridge(public,author,prov);ck('library_plus_barcode_not_barcode_alone',rec['n_exact']==2 and rec['n_public_absent_author']==1)
    ck('only_explicit_exhaustive_list_sets_missing_FALSE',out[2]['author_final_keep']=='FALSE')
    rejects('unknown_provenance_stops',lambda:bridge(public,author,{}))
    rejects('all_public_scope_cannot_drop_unmatched',lambda:bridge(public,author,dict(prov,annotation_table_scope='all_public_barcodes')))
    rejects('duplicate_author_key_stops',lambda:bridge(public,author+[author[0]],prov))
    rejects('unknown_library_stops',lambda:bridge(public,[dict(author[0],library='UNKNOWN')],prov))
    rejects('barcode_suffix_not_guessed',lambda:bridge(public,[dict(author[0],original_barcode='AA')],prov))
    rejects('blank_keep_not_false',lambda:bridge(public,[dict(author[0],author_final_keep='')],prov))
    rejects('missing_subtype_stops',lambda:bridge(public,[dict(author[0],lymphoid_subtype='')],prov))
    ar=[dict(author[0],author_cell_id='renamed_cell')];mapping=[{'author_cell_id':'renamed_cell','library':'L1','original_barcode':'AA-1'}]
    ck('explicit_rename_bijection',explicit_rename(ar,mapping)[0]['original_barcode']=='AA-1')
    rejects('nonbijective_map_stops',lambda:explicit_rename(ar,mapping+[dict(mapping[0],author_cell_id='other')]))
    modspec=importlib.util.spec_from_file_location('frozen_rule_core',R/'code/frozen_rule_core.py');mod=importlib.util.module_from_spec(modspec);modspec.loader.exec_module(mod)
    rng=np.random.default_rng(20261011);raw=pd.DataFrame(rng.poisson(1.5,(80,16)),columns=mod.GENES)
    raw.loc[:15,mod.SPEC['memory8']]=8;raw.loc[:15,mod.SPEC['terminal2']]=0
    raw.loc[16:31,mod.SPEC['memory8']]=0;raw.loc[16:31,mod.SPEC['effector4']+mod.SPEC['cytotoxic4']]=8
    expr=np.log1p(raw*10000/(raw.sum(axis=1).to_numpy()[:,None]+1000));pts=np.repeat(['toy1','toy2'],40)
    layers,mu,sd,q=mod.assign_layers(expr,raw,pts)
    ck('frozen_vector_scalar_agreement',np.array_equal(layers.layer,mod.independent_labels(expr,raw,pts)))
    ck('all_four_rule_branches_exercised',set(layers.layer)==set('ABCU'))
    ck('quantiles_full_entry_before_background',set(q.n_entry)=={40})
    rejects('zero_variance_stops',lambda:mod.assign_layers(expr.assign(TCF7=0),raw,pts))
    rejects('missing_expression_stops',lambda:mod.assign_layers(expr.assign(TCF7=np.nan),raw,pts))
    ck('original_5_10_coverage',mod.eligible(5,10) and not mod.eligible(4,10) and not mod.eligible(5,9))
    ck('six_primary_required',sum([mod.eligible(5,10)]*6)==6 and sum([mod.eligible(5,10)]*5)<6)
    cfg=json.loads((R/'inputs/EXECUTION_CONFIG.json').read_text(encoding='utf-8'))
    ck('real_analysis_gate_closed',not cfg['scientific_execution_enabled'] and not cfg['freeze_complete'])
    ck('pools_and_carotids_not_primary',set(cfg['primary_libraries']).isdisjoint(cfg['pooled_libraries']+cfg['carotid_libraries']))
    import ast
    old=ast.parse((R/'code/ORIGINAL_TRANSFER_SOURCE.py').read_text(encoding='utf-8'));new=ast.parse((R/'code/frozen_rule_core.py').read_text(encoding='utf-8'))
    for name in ['z_scores','assign_layers','independent_labels','eligible']:
        a=next(x for x in old.body if isinstance(x,ast.FunctionDef) and x.name==name);b=next(x for x in new.body if isinstance(x,ast.FunctionDef) and x.name==name)
        ck('unchanged_function_AST_'+name,ast.dump(a)==ast.dump(b))
    target.write_text(json.dumps({'status':'PASS','checks':checks,'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'paths':{'numpy':np.__file__,'pandas':pd.__file__,'scipy':scipy.__file__},'real_research_matrix_reads':0,'real_author_rows_joined':0,'scientific_models':0,'real_cell_scores':0},indent=2),encoding='utf-8')
    print('PYTHON_INTERFACE_PASS',len(checks))
if __name__=='__main__':
    if len(sys.argv)==2 and sys.argv[1]=='--self-test':self_test()
    else:raise SystemExit('Use --self-test; real ingestion requires author originals/provenance and reviewed exact field mapping. No automatic scientific execution.')
