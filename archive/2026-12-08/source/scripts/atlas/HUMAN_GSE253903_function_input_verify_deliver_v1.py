"""Independent Python/CSV cross-check; never reads expression RDS or fits a model."""
import csv, gzip, hashlib, json, math, shutil, statistics, sys
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE253903_FUNCTION_INPUT_REFERENCE_01_v1/run01'
OUT=RUN/'remote/analysis'
PREFIX='HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01'
checks=[]
def read(p):
    op=gzip.open if str(p).endswith('.gz') else open
    with op(p,'rt',encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def ck(name,value):
    checks.append(dict(check=name,pass_value=bool(value)))
    if not value:raise AssertionError(name)
def write(p,obj):
    assert not p.exists(),p
    if p.suffix=='.json':p.write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
    else:
        with p.open('x',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(obj[0]));w.writeheader();w.writerows(obj)
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-9)

def verify():
    dest=RUN/'verification';dest.mkdir(exist_ok=False)
    inp=json.loads((RUN/'inputs.json').read_text(encoding='utf-8'))
    for x in inp['scientific_inputs']:ck('local_input_unchanged:'+x['path'],(ROOT/x['path']).stat().st_size==x['bytes'] and sha(ROOT/x['path'])==x['sha256'])
    original=read(ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz')
    ann=read(ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_cell_annotations_reviewed_v1.csv')
    pat=read(ROOT/'results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv')
    pm={r['gsm']:r for r in pat};am={r['cell_key']:r for r in ann}
    ck('frozen_A90_B222_C1114_U1252_HOLD20',Counter(r['exploratory_layer'].split('_')[0] for r in original)==Counter({'A':90,'B':222,'C':1114,'U':1252,'HOLD':20}))
    cand=lambda r:r['exploratory_layer'].startswith(('A_','B_'))
    ref=lambda r:not cand(r) and r['cluster']!='6'
    by={(g,k):[r for r in original if r['gsm']==g and r['cluster']==k] for g in pm for k in map(str,range(7))}
    av=read(OUT/'patient_cluster_reference_availability.csv');cv=read(OUT/'candidate_reference_coverage.csv');dp=read(OUT/'depth_overlap_descriptive.csv')
    ck('84_unique_strata',len(av)==84 and len({(r['gsm'],r['cluster']) for r in av})==84)
    for r in av:
        v=by[r['gsm'],r['cluster']];a=[x for x in v if cand(x)];b=[x for x in v if ref(x)]
        expected=dict(n_core=len(v),n_A=sum(x['exploratory_layer'].startswith('A_') for x in v),n_B=sum(x['exploratory_layer'].startswith('B_') for x in v),n_AB=len(a),n_C=sum(x['exploratory_layer'].startswith('C_') for x in v),n_U=sum(x['exploratory_layer'].startswith('U_') for x in v),n_C6=sum(x['cluster']=='6' for x in v),n_potential_reference=len(b))
        ck('stratum_counts:'+r['gsm']+':'+r['cluster'],all(int(r[n])==n1 for n,n1 in expected.items()))
        ck('patient_binding:'+r['gsm']+':'+r['cluster'],r['patient_unit_id']==pm[r['gsm']]['patient_unit_id'])
    ck('all_312_candidate_keys',len(cv)==312 and len({r['cell_key'] for r in cv})==312 and {r['cell_key'] for r in cv}=={r['cell_key'] for r in original if cand(r)})
    for r in cv:
        v=by[r['gsm'],r['cluster']];b=[x for x in v if ref(x)];n=len(b)
        ck('cell_reference_count:'+r['cell_key'],int(r['n_exact_reference'])==n)
        ck('cell_state_frozen:'+r['cell_key'],r['cluster']==am[r['cell_key']]['cluster'])
        expected=[]
        for field,col in [('nCount','within_ref_logdepth_range'),('nFeature','within_ref_nFeature_range')]:
            hit=min(float(x[field]) for x in b)<=float(r[field])<=max(float(x[field]) for x in b) if b else None
            ck('range:'+field+':'+r['cell_key'],r[col]==('NA' if hit is None else str(hit).upper()));expected.append(hit)
        combined=None if n==0 else all(expected)
        ck('joint_range:'+r['cell_key'],r['within_both_marginal_ranges']==('NA' if combined is None else str(combined).upper()))
    for r in dp:
        v=by[r['gsm'],r['cluster']]
        for group,cond in [('candidate',cand),('reference',ref)]:
            val=[math.log1p(float(x['nCount'])) if r['variable']=='log_depth' else float(x['nFeature']) for x in v if cond(x)]
            if val:
                quart=statistics.quantiles(val,n=4,method='inclusive') if len(val)>1 else val*3
                qs=[min(val),quart[0],statistics.median(val),quart[2],max(val)]
                ck('depth_quantiles:'+r['gsm']+':'+r['cluster']+':'+r['variable']+':'+group,all(close(r[group+'_'+key],num) for key,num in zip(['min','q25','median','q75','max'],qs)))
            else:ck('depth_NA_empty:'+r['gsm']+':'+r['cluster']+':'+r['variable']+':'+group,all(r[group+'_'+key]=='NA' for key in ['min','q25','median','q75','max']))
    for r in read(OUT/'patient_function_readiness.csv'):
        v=[x for x in original if x['gsm']==r['gsm']];c=[x for x in cv if x['gsm']==r['gsm']]
        ck('patient_total:'+r['gsm'],int(r['n_core'])==len(v) and int(r['n_AB'])==sum(cand(x) for x in v) and int(r['n_potential_reference'])==sum(ref(x) for x in v))
        a=Counter(x['cluster'] for x in v if cand(x));b=Counter(x['cluster'] for x in v if ref(x))
        tv=sum(abs(a[k]/sum(a.values())-b[k]/sum(b.values())) for k in map(str,range(7)))/2
        ck('composition_TV:'+r['gsm'],close(r['whole_patient_cluster_composition_TV'],tv))
        ck('patient_overlap:'+r['gsm'],int(r['n_candidates_within_both_ref_marginal_ranges'])==sum(x['within_both_marginal_ranges']=='TRUE' for x in c))
    for r in read(OUT/'similar_state_reference_feasibility.csv'):
        family=r['cluster'] in ('0','3','4')
        n=sum(ref(x) and x['gsm']==r['gsm'] and x['cluster'] in ('0','3','4') and x['cluster']!=r['cluster'] for x in original)
        ck('similar_family_not_merged:'+r['gsm']+':'+r['cluster'],r['additional_same_patient_GZMK_family_reference']==(str(n) if family else 'NA') and r['action']=='FEASIBILITY_ONLY_NOT_SELECTED_NOT_ADDED')
    inventory=read(OUT/'selection_evidence_feature_inventory.csv');ck('25_old_features_all_mapped',len(inventory)==25 and all(r['status']=='EXACT_UNIQUE_MEASURED' and r['independent_identity_evidence']=='FALSE' for r in inventory))
    ck('all_gene_inventory',len(read(OUT/'full_gene_feature_inventory.csv'))==36601)
    rm=json.loads((RUN/'remote_output_manifest.json').read_text())
    for x in rm['artifacts']:
        p=RUN/'remote'/x['path'];ck('remote_local_bytes_sha:'+x['path'],p.exists() and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'])
    ck('remote_stopped_unchanged_no_RDS',all(not x['task_process_running'] and x['exit']==0 for x in rm['processes']) and not rm['new_RDS_files'] and rm['source_post_sha256']==inp['source']['sha256'])
    write(dest/'independent_qc_checks.csv',checks)
    write(dest/'receipt.json',dict(status='INDEPENDENT_TABLE_AND_PROVENANCE_CHECK_PASS',checks=len(checks),new_RDS_reads=0,DE=False,pseudobulk=False,matching=False))
    for p in sorted(OUT.glob('*.csv')):
        q=ROOT/'results/tables'/f'{PREFIX}_{p.stem}_v1.csv';assert not q.exists();shutil.copyfile(p,q)
    q=ROOT/'results/tables'/f'{PREFIX}_independent_qc_checks_v1.csv';assert not q.exists();shutil.copyfile(dest/'independent_qc_checks.csv',q)
    print(json.dumps(dict(status='VERIFIED_AND_TABLES_DELIVERED',checks=len(checks),csvs=len(list(OUT.glob('*.csv')))+1)))

if __name__=='__main__':verify()
