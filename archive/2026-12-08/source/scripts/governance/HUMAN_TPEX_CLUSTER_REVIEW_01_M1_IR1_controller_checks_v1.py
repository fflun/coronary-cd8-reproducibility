"""Controller read-only checks of bounded IR1 sidecars; no SSH/RDS/scoring."""
import datetime, hashlib, json, sys
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1'
OLD=RUN.parent/'resume01'
REMOTE=RUN/'interface_revision02/staging/remote'
B=REMOTE/'I1/bundle'
CHECKS=[]
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for x in iter(lambda:f.read(1048576),b''):h.update(x)
    return h.hexdigest()
def js(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def csv(p):return pd.read_csv(p,float_precision='round_trip',low_memory=False)
def ck(name,ok,detail=None):
    CHECKS.append(dict(check=name,passed=bool(ok),detail=detail))
    if not ok: print('FAIL',name,detail)
def exact_file(p,r):return p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256']
def close(a,b):return bool(np.isclose(float(a),float(b),atol=1e-8,rtol=0,equal_nan=True))

def main():
    freeze=js(ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_input_freeze_v1.json')
    ck('frozen_input_count',len(freeze['inputs'])==189)
    for r in freeze['inputs']:ck('preserve:'+r['relative_path'],exact_file(Path(r['path']),r))
    i0=js(REMOTE/'I0/I0_PASS.json');ex0=js(REMOTE/'I0/exit_receipt.json')
    c0=csv(REMOTE/'I0/preflight_checks.csv')
    ck('full_I0_pass',ex0['exit_code']==0 and len(c0)==18 and c0.passed.all() and i0['project_RDS_reads']==0)
    err=(REMOTE/'I0/stderr.log').read_text()
    ck('I0_no_connection_errors','invalid connection' not in err and 'closing unused' not in err)
    lock=js(RUN/'I0_production_implementation_lock.json')
    for name,h in lock['runtime_files'].items():ck('implementation:'+name,sha(REMOTE/name)==h)
    ck('remote_implementation_lock',js(REMOTE/'I1_implementation_lock.json')['runtime_files']==lock['runtime_files'])
    pre=js(REMOTE/'I1/source_pre.json');post=js(REMOTE/'I1/source_post.json')
    source=freeze['remote_canonical']
    ck('source_pre_post',all(pre[k]==post[k]==source[k] for k in ['bytes','md5','sha256','path']))
    ex1=js(REMOTE/'I1/exit_receipt.json')
    ck('I1_exit_resources',ex1['exit_code']==0 and not ex1['resource_stop'] and ex1['tree_peak']<8*1024**3)
    log=(REMOTE/'I1/stdout.log').read_text()
    ck('one_additional_read',log.count('IR1_SINGLE_READ_RDS_BEGIN')==1 and log.count('IR1_SINGLE_READ_RDS_RETURNED')==1)
    ck('no_real_stderr',(REMOTE/'I1/stderr.log').stat().st_size==0)
    manifest=js(B/'canonical_manifest.json')
    for r in manifest['files']:ck('canonical:'+r['name'],exact_file(B/r['name'],r))
    ck('export_shape',manifest['cells']==16323 and manifest['requested_genes']==93 and manifest['export']['rows']==1518039)
    ck('exact_export_roundtrip',manifest['export']['roundtrip_exact'] and manifest['export']['writer_and_verifier_closed_before_rename'])
    meta=js(B/'assay_metadata.json')
    ck('assay_layer_shape',meta['counts_dim']==meta['data_dim']==[13777,16323] and meta['project_scale_data_values_read']==False)
    exp=csv(OLD/'canonical/expected_barcodes_clusters.csv');got=csv(B/'barcode_cluster_closure.csv')
    ck('barcode_cluster_exact',exp.equals(got) and exp.barcode.is_unique and len(exp)==16323)
    genes=freeze['fixed_genes'];inv=csv(B/'feature_inventory.csv').set_index('gene')
    hvg=csv(B/'HVG_full_list.csv');catalog=csv(B/'RNA_feature_catalog.csv')
    ck('HVG_catalog',len(hvg)==3000 and hvg.gene.is_unique and len(catalog)==13777 and catalog.gene.is_unique and set(hvg.gene)<=set(catalog.gene))
    ck('feature_routes',set(inv.index)==set(genes) and set(inv.index[~inv.feature_present])=={'CXCL13','TRAV1-2'} and inv.feature_present.sum()==91)
    raw=csv(B/'canonical_cell_values.csv.gz')
    ck('all_cell_gene_keys',len(raw)==16323*93 and np.array_equal(raw.barcode,np.tile(exp.barcode,93)) and np.array_equal(raw.gene,np.repeat(genes,16323)))
    counts=raw.counts.to_numpy().reshape(93,16323);data=raw.data.to_numpy().reshape(93,16323)
    for i,g in enumerate(genes):
        if not inv.loc[g,'feature_present']:
            ck('absent_NA:'+g,np.isnan(counts[i]).all() and np.isnan(data[i]).all())
        else:
            ck('original_values:'+g,np.isfinite(counts[i]).all() and np.isfinite(data[i]).all() and (counts[i]>=0).all() and (data[i]>=0).all() and (counts[i]==np.floor(counts[i])).all() and np.array_equal(counts[i]>0,data[i]>0))
    if not (RUN/'logs/I2_resume01_receipt.json').exists():raise RuntimeError('I2 not complete: no partial acceptance written')
    summary=csv(RUN/'summaries/canonical_cluster_summary.csv').set_index(['cluster','gene','layer'])
    ck('summary_full_keys',len(summary)==2046 and summary.index.is_unique)
    # Predeclared clusters; representative genes are determined only from frozen dictionary and old57.
    dictionary=csv(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
    old=csv(OLD/'tables/historical_57_gene_cluster_summary.csv')
    intersections={p:sorted(set(group.marker)&set(old.marker)) for p,group in dictionary.groupby('program')}
    selected={p:gs[0] for p,gs in intersections.items() if gs}
    empty_programs={p for p,gs in intersections.items() if not gs}
    ck('historical_comparator_absence',empty_programs=={'activation_HLAII','activation_dysfunction_context','immediate_early_stress'})
    for g in sorted(set(selected.values())):
        gi=genes.index(g)
        for cl in (0,6,8,10):
            mask=exp.cluster.to_numpy()==cl
            for layer,mat in [('counts',counts),('data',data)]:
                x=mat[gi,mask];r=summary.loc[(cl,g,layer)]
                nums={'n_total':len(x),'n_measured':len(x),'n_detected':int((x>0).sum()),'detection_fraction':float((x>0).mean()),'mean':float(np.mean(x)),'median':float(np.median(x)),'q25':float(np.quantile(x,.25)),'q75':float(np.quantile(x,.75))}
                ck(f'representative_raw_summary:{cl}:{g}:{layer}',all(close(r[k],v) for k,v in nums.items()))
            oldr=old[(old.cluster==cl)&(old.marker==g)].iloc[0];x=data[gi,mask]
            ck(f'historical_summary:{cl}:{g}',close(x.mean(),oldr.average_normalized_expression) and close(np.median(x),oldr.median_normalized_expression) and close(100*np.mean(x>0),oldr.pct_cells_expressing))
    reported=csv(RUN/'tables/representative_57_checks.csv')
    measured=reported[reported.gene.notna()]
    unavailable=reported[reported.gene.isna()]
    ck('predeclared_representative_set',set(zip(measured.program,measured.gene))==set(selected.items()) and len(measured)==len(selected)*4*3 and measured.passed.all())
    ck('no_replacement_for_missing_old_marker',len(unavailable)==12 and set(unavailable.program)==empty_programs and unavailable.passed.isna().all())
    pairs=csv(RUN/'pairs/same_cell_pair_descriptions.csv').set_index(['cluster','gene_a','gene_b'])
    ck('8_pairs_full_keys',len(pairs)==88 and pairs.index.is_unique)
    for cl in range(11):
        mask=exp.cluster.to_numpy()==cl
        for ga,gb in freeze['pairs']:
            a=counts[genes.index(ga),mask];b=counts[genes.index(gb),mask];r=pairs.loc[(cl,ga,gb)]
            nums={'n_total':len(a),'n_pair_measured':len(a),'n_both_detected':np.sum((a>0)&(b>0)),'n_a_only':np.sum((a>0)&(b==0)),'n_b_only':np.sum((a==0)&(b>0)),'n_neither_detected':np.sum((a==0)&(b==0)),'joint_detected_fraction':np.mean((a>0)&(b>0))}
            ck(f'pair_arithmetic:{cl}:{ga}:{gb}',all(close(r[k],v) for k,v in nums.items()))
    # Stratified unit samples, deterministic by key, to inspect grain/unknown handling without repeating main computation.
    anchor=csv(OLD/'tables/descriptive_anchor.csv').set_index('barcode').loc[exp.barcode].reset_index()
    units=csv(RUN/'summaries/canonical_unit_cluster_summary.csv')
    ck('unit_not_NA',units.working_unit_id.notna().all())
    ck('unknown_scope',anchor.working_unit_id.isna().sum()==2611)
    covered=units[['dataset','working_unit_id','cluster','n_total']].drop_duplicates()
    actual=anchor[anchor.working_unit_id.notna()].groupby(['dataset','working_unit_id','cluster']).size().to_dict()
    ck('unit_denominators',len(covered)==len(actual) and all(actual[(r.dataset,r.working_unit_id,r.cluster)]==r.n_total for r in covered.itertuples()))
    pairunit=csv(RUN/'pairs/same_cell_pair_unit_descriptions.csv')
    ck('unit_pair_shape',len(pairunit)==len(actual)*8)
    selected_units=sorted(actual)[::max(1,len(actual)//8)]
    for ds,u,cl in selected_units:
        ix=np.flatnonzero((anchor.dataset==ds)&(anchor.working_unit_id==u)&(anchor.cluster==cl))
        for ga,gb in freeze['pairs']:
            r=pairunit[(pairunit.dataset==ds)&(pairunit.working_unit_id==u)&(pairunit.cluster==cl)&(pairunit.gene_a==ga)&(pairunit.gene_b==gb)].iloc[0]
            a=counts[genes.index(ga),ix];b=counts[genes.index(gb),ix]
            ck(f'unit_pair_sample:{ds}:{u}:{cl}:{ga}:{gb}',r.n_pair_measured==len(ix) and r.n_both_detected==np.sum((a>0)&(b>0)))
    out=ROOT/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1_controller_checks_v1.json'
    result=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01-M1-IR1',checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='I0/I1 integrity and I2 bounded independent arithmetic; not final package acceptance; no SSH/RDS',check_count=len(CHECKS),passed=sum(c['passed'] for c in CHECKS),failed=sum(not c['passed'] for c in CHECKS),checks=CHECKS,script_sha256=sha(__file__))
    with out.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
    print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False))
    if result['failed']:sys.exit(1)
if __name__=='__main__':main()
