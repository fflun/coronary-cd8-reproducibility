"""Independent deterministic checks of key joins, frozen flags and CLR, no new inference."""
import csv,gzip,json,math,pathlib,sys
import numpy as np
from HUMAN_GSE253902_RNA_ADT_resume_v1a import ROOT,RUN,TASK,sha
OLD=ROOT/'results/HUMAN_GSE253902_TPEX_ORTHOGONAL_INPUT_FEASIBILITY_01_v1'
spec=json.loads((ROOT/f'reports/tasks/{TASK}_program_specification_v1a.json').read_text())
samples=json.loads((OLD/'sample_mapping.json').read_text())
def read(p):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def b(v):return v.upper()=='TRUE'
def n(v):return float(v) if v not in ('NA','','NaN') else math.nan
checks=[]
def ck(name,ok,detail=''):
    checks.append(dict(check=name,pass_check=bool(ok),detail=detail))
    if not ok:raise AssertionError((name,detail))
for s in samples:
    patient=s['patient'];p=RUN/'patients'/patient
    rows=read(p/'cell_lineage_overlay.csv.gz');d=np.load(OLD/s['gsm']/'selected_input_counts.npz')
    ck(patient+'_exact_key_order',[r['barcode'] for r in rows]==list(d['barcodes']))
    ck(patient+'_P_AB_membership',np.array_equal([b(r['P_AB']) for r in rows],d['CD8AB_proxy']))
    ck(patient+'_P_B_membership',np.array_equal([b(r['P_B']) for r in rows],d['CD8B_proxy']))
    names=list(d['feature_names'])
    for gene in ['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2','CD8A','CD8B','TRDC','TRGC1','TRGC2','TYROBP','FCER1G','FCGR3A']:
        ck(patient+'_raw_'+gene,np.array_equal([int(n(r['RNA_raw_'+gene])) for r in rows],d['counts'][names.index(gene)]))
    for r in rows:
        hit=lambda g:sum(n(r['RNA_raw_'+x])>0 for x in g)
        ab=hit(['CD3D','CD3E','CD3G'])>=1 and hit(['TRAC','TRBC1','TRBC2'])>=1
        gd=hit(['TRDC','TRGC1','TRGC2'])>=2 or (hit(['TRDC','TRGC1','TRGC2'])>=1 and bool(r['gd_variable_detected_features']))
        inn=hit(['TYROBP','FCER1G','FCGR3A'])>=2
        cross=any(hit(spec['lineage'][k])>=2 for k in ['B','myeloid','mural','endothelial'])
        it=hit(spec['lineage']['innate_T_unresolved'])>=2
        expected=b(r['P_AB']) and ab and not any([gd,inn,cross,it])
        if expected!=b(r['L_clear_working']):raise AssertionError(r['cell_key'])
    ck(patient+'_all_lineage_flags',True,'All published cells; TR variable detection traced via exported feature list')
    if sys.argv[1]=='full':
        e=read(p/'cell_RNA_ADT_evidence.csv.gz');lookup={x:j for j,x in enumerate(d['barcodes'])};ix=np.array([lookup[r['barcode']] for r in e])
        panel=read(p/'ADT_panel.csv');noniso=[r['symbol'] for r in panel if not b(r['isotype'])]
        adt=np.array([d['counts'][names.index(g)] for g in noniso]);denom=np.exp(np.log1p(adt).mean(axis=0))
        for m,f in spec['ADT_biological_panel'].items():
            raw=d['counts'][names.index(f),ix];calc=np.log1p(raw/denom[ix])
            ck(patient+'_CLR_'+m,np.allclose(calc,[n(r['ADT_CLR_'+m]) for r in e],atol=1e-12,rtol=1e-12))
        ck(patient+'_keys_match_P_B',[r['cell_key'] for r in e]==[r['cell_key'] for r in rows if b(r['P_B'])])
        # Independently recompute all rank axes from exported log values against fixed P_AB.
        ref=np.array([b(r['P_AB']) for r in e]);coverage={r['program']:r for r in read(p/'program_coverage.csv')}
        arrays={g:np.array([n(r['RNA_log_'+g]) for r in e]) for g in set(sum(spec['RNA_programs'].values(),[]))}
        for program,genes in spec['RNA_programs'].items():
            if coverage[program]['status']!='EVALUABLE':
                ck(patient+'_axis_NA_'+program,all(math.isnan(n(r[program])) for r in e));continue
            scores=[]
            for g in genes:
                v=arrays[g];vr=v[ref];sr=np.sort(vr)
                scores.append(np.full(len(v),.5) if len(set(vr))==1 else (np.searchsorted(sr,v,'left')+np.searchsorted(sr,v,'right'))/(2*len(sr)))
            calc=np.mean(scores,axis=0);ck(patient+'_axis_'+program,np.allclose(calc,[n(r[program]) for r in e],atol=1e-12,rtol=1e-12))
        qs={r['program']:(n(r['Q50']),n(r['Q75'])) for r in read(p/'fixed_P_AB_quantiles.csv')}
        for r in e:
            N=n(r['N_naive_homing']);M=n(r['M_memory_maintenance']);G=n(r['G_GZMK_memory_effector']);A=n(r['A_recent_activation']);X=n(r['X_checkpoint_context']);E=n(r['E_terminal_cytotoxic'])
            q=lambda p,t:qs[p][t]
            nflag=N>q('N_naive_homing',1) and n(r['N_naive_homing_detected'])>=2 and A<=q('A_recent_activation',0) and X<=q('X_checkpoint_context',0) and E<=q('E_terminal_cytotoxic',0)
            oflag=G>q('G_GZMK_memory_effector',1) and n(r['G_GZMK_memory_effector_detected'])>=2 and M>q('M_memory_maintenance',0) and n(r['M_memory_maintenance_detected'])>=2 and N<=q('N_naive_homing',1) and A<=q('A_recent_activation',0) and X<=q('X_checkpoint_context',0) and E<=q('E_terminal_cytotoxic',0)
            aflag=A>q('A_recent_activation',1) and n(r['A_recent_activation_detected'])>=2 and M>q('M_memory_maintenance',0) and n(r['M_memory_maintenance_detected'])>=2 and E<=q('E_terminal_cytotoxic',0)
            assert sum([nflag,oflag,aflag])<=1
            if not any(math.isnan(x) for x in [N,M,G,A,X,E]):assert r['anchor']==('N_anchor' if nflag else 'OM_anchor' if oflag else 'AM_anchor' if aflag else 'UNASSIGNED_MIXED')
        ck(patient+'_anchors',True)
out=ROOT/f'results/tables/{TASK}_independent_{sys.argv[1]}_checks_v1a.csv'
with out.open('x',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(checks[0]));w.writeheader();w.writerows(checks)
print(json.dumps(dict(checks=len(checks),passed=sum(r['pass_check'] for r in checks),scope=sys.argv[1])))
