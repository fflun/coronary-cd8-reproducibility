"""M0: hash-bound local preflight; no expression access or scientific selection."""
import os,json,hashlib,datetime,sys
from pathlib import Path
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01'
F='results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json'
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def js(p,o):
    with Path(p).open('x',encoding='utf-8') as f:json.dump(o,f,ensure_ascii=False,indent=2)
def read(p):return pd.read_csv(ROOT/p,float_precision='round_trip',low_memory=False)
def main():
    assert not RUN.exists(),'Existing run: inspect, never overwrite'
    f=json.loads((ROOT/F).read_text(encoding='utf-8-sig'))
    assert sha(ROOT/F)=='19e43a1dbfbf9cc0269eebd7316576822c8e72d0c571aaf71ca96f46c2517c5a'
    pre=[]
    historical=RUN.parent/'manifest.json'
    oldmanifest=json.loads(historical.read_text(encoding='utf-8'))
    for a in oldmanifest['artifacts']:
        p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
        pre.append(a)
    pre.append(dict(path=historical.relative_to(ROOT).as_posix(),bytes=historical.stat().st_size,sha256=sha(historical)))
    for x in f['inputs']:
        p=ROOT/x['relative_path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],str(p)
        pre.append(dict(path=x['relative_path'],bytes=p.stat().st_size,sha256=sha(p)))
    for p in [ROOT/F,Path(__file__).resolve()]:pre.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
    planned=['logs/start_receipt.json','input_manifest.json','tables/key_and_version_QC.csv','tables/descriptive_anchor.csv','tables/unit_semantics_coverage.csv','canonical/expected_barcodes_clusters.csv','tables/old_annotation_to_reviewed_overlay.csv','isolation/legacy_membership_preservation_only.csv','input_config.json','phase_status.json']
    assert len(planned)==len(set(planned)) and all(not (RUN/p).exists() for p in planned)
    assert all((RUN/p).resolve().is_relative_to(RUN.resolve()) for p in planned)
    for d in ['logs','tables','canonical','existing_scores','figures','isolation']:(RUN/d).mkdir(parents=True,exist_ok=False)
    js(RUN/'logs/start_receipt.json',dict(pid=os.getpid(),utc=stamp(),script=__file__,script_sha256=sha(__file__),phase='M0',frozen_inputs=51))
    js(RUN/'input_manifest.json',dict(inputs=pre,freeze_sha256=sha(ROOT/F),remote_expected=f['remote_expression_expected']))
    q=[]
    def check(n,ok,detail=''):
        q.append(dict(check=n,passed=bool(ok),detail=str(detail)))
        if not ok:
            pd.DataFrame(q).to_csv(RUN/'tables/key_and_version_QC.csv',index=False)
            raise AssertionError(n+':'+str(detail))
    partition=read('results/tables/atlas_CD8_only_reviewed_partition_v1.csv')
    state=read('results/tables/atlas_CD8_state01_cell_program_scores.csv')
    old=read('results/tables/atlas_CD8_only_provisional_v1_metadata.csv')
    meta=read('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv')
    role=read('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv')
    identity=read('results/tables/atlas_CD8_identity01_candidate_cell_working_classes.csv')
    target=read('results/tables/atlas_CD8_target01_cell_proposed_status.csv')
    anchor=partition.set_index('barcode')
    for n,d,col in [('partition',partition,'cd8_partition_reviewed_v1'),('STATE',state,'cluster'),('old_metadata',old,'cd8_only_cluster'),('repaired_metadata',meta,None),('role',role,'cluster')]:
        check(n+'_unique',not d.barcode.isna().any() and not d.barcode.duplicated().any())
        check(n+'_closure',set(d.barcode)==set(anchor.index) and len(d)==16323)
        if col:check(n+'_cluster',d[col].astype(str).eq(d.barcode.map(anchor.cd8_partition_reviewed_v1).astype(str)).all())
    check('11_clusters',anchor.cd8_partition_reviewed_v1.nunique()==11)
    check('IDENTITY_historical_7580',len(identity)==7580 and not identity.barcode.duplicated().any())
    main=state.loc[state.candidate_flag_main.astype(str).str.lower().eq('true'),'barcode']
    check('1227_main_identity_coverage',len(main)==1227 and set(main)<=set(identity.barcode))
    known=meta.working_unit_id.notna()
    check('metadata_role_known_unit_agreement',meta.loc[known,'working_unit_id'].astype(str).eq(meta.loc[known,'barcode'].map(role.set_index('barcode').unit_id).astype(str)).all())
    check('unknown_unit_preserved',True,int((~known).sum()))
    meta[['barcode','dataset','working_unit_id','sample_batch','donor_status']].assign(unit_analysis_status=known.map({True:'EVALUABLE_KNOWN_UNIT',False:'NOT_EVALUABLE_UNKNOWN_WORKING_UNIT'})).to_csv(RUN/'tables/unit_semantics_coverage.csv',index=False,na_rep='NA')
    ft=read('results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv')
    check('target_source_sha',sha(ROOT/'results/tables/atlas_CD8_target01_cell_proposed_status.csv')==ft.source_file_sha256.iloc[0])
    c=set(target.loc[target.proposed_status.eq('target_compatible_provisional_candidate'),'barcode']);s=set(target.loc[target.proposed_status.eq('dataset_dominant_unresolved'),'barcode'])
    check('127_473_disjoint',len(c)==127 and len(s)==473 and not c&s)
    pd.DataFrame({'barcode':partition.barcode,'legacy_membership':['candidate127' if b in c else 'supporting473' if b in s else 'neither' for b in partition.barcode]}).to_csv(RUN/'isolation/legacy_membership_preservation_only.csv',index=False)
    # Descriptive anchor deliberately excludes candidate/supporting/identity fields.
    safe=partition.merge(meta.drop(columns=['dataset','sample_batch','in_candidate127','in_supporting473']),on='barcode',how='left',validate='one_to_one')
    safe=safe.rename(columns={'cd8_partition_reviewed_v1':'cluster'})
    safe.to_csv(RUN/'tables/descriptive_anchor.csv',index=False,na_rep='NA')
    safe[['barcode','cluster']].to_csv(RUN/'canonical/expected_barcodes_clusters.csv',index=False)
    oldnames=[c for c in old if 'annotation' in c or 'state' in c]
    overlay=partition.merge(old[['barcode']+oldnames],on='barcode',how='left',validate='one_to_one')
    overlay.to_csv(RUN/'tables/old_annotation_to_reviewed_overlay.csv',index=False,na_rep='NA')
    pd.DataFrame(q).to_csv(RUN/'tables/key_and_version_QC.csv',index=False)
    js(RUN/'input_config.json',dict(fixed_genes=f['fixed_genes'],canonical_format='gzip CSV long; all16323 x93 rows; barcode,gene,counts,data; absent gene NA; original zero retained',
      pairs=[['TCF7','PDCD1'],['TCF7','TOX'],['TCF7','TIGIT'],['LEF1','TOX'],['SLAMF6','PDCD1'],['IL7R','CCR7'],['IL7R','GZMK'],['TCF7','GZMB']],
      max_workers=2,internal_threads=1,max_tree_memory_bytes=8*1024**3,reader_workers=1,seed=20260911,
      membership_isolation='isolation/legacy_membership_preservation_only.csv not consumed until M2 proposal seal',
      rationale='One reader serially extracts bounded matrix; small local tables serial avoid repeated object loading',
      representative_check='Lexicographically first gene per original dictionary program among old57, clusters0/6/8/10; tolerance1e-8'))
    js(RUN/'logs/resume_interface_precheck.json',dict(planned_unique_outputs=planned,old_start_receipt_untouched=True,old_RETURN_manifest=sha(historical),known_working_unit=int(known.sum()),unknown_working_unit=int((~known).sum()),known_unit_mismatches=0,unknown_unit_policy='Retain NA; do not aggregate unknown as one unit; no role fallback',controller_authorization='Explicit missingness and independent recovery-interface correction received after chain review'))
    js(RUN/'phase_status.json',dict(M0='COMPLETE',M1='NOT_STARTED',M2='NOT_STARTED',M3='NOT_STARTED',M4='NOT_STARTED',utc=stamp()))
    print(json.dumps(dict(M0='COMPLETE',pid=os.getpid(),checks=len(q),input_hashes=51,run=str(RUN)),ensure_ascii=False))
if __name__=='__main__':main()
