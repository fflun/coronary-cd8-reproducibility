"""Controller delivery/integrity validation; no SSH, RDS loading or analysis."""
from pathlib import Path, PurePosixPath
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,datetime
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
OUT=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_final_package_review_v1.json'
assert not OUT.exists(),'Preserve previous review.'
checks=[]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def check(k,v,detail=None):checks.append({'check':k,'passed':bool(v),'detail':detail})
manifest_path=RUN/'output_manifest.json'
manifest=read(manifest_path)
entries=manifest['files']; keys=[r['path'] for r in entries]
safe=all(not PurePosixPath(k).is_absolute() and '..' not in PurePosixPath(k).parts and '\\' not in k for k in keys)
check('manifest_unique_POSIX_relative_paths',safe and len(keys)==len(set(keys)))
assert safe
def file_check(r):
    p=RUN/r['path']
    return {'path':r['path'],'pass':p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256']}
# Two independent local hash readers; no server connection and no RDS parsing.
with ThreadPoolExecutor(max_workers=2) as pool:verified=list(pool.map(file_check,entries))
check('output_manifest_all_bytes_and_SHA256',all(r['pass'] for r in verified),{'n':len(verified),'failures':[r for r in verified if not r['pass']]})
disk={p.relative_to(RUN).as_posix() for p in RUN.rglob('*') if p.is_file() and p!=manifest_path}
check('output_manifest_complete_inventory',set(keys)==disk,{'unlisted':sorted(disk-set(keys)),'missing':sorted(set(keys)-disk)})
required=read(RUN/'required_artifact_manifest.json')
rkeys=[r['required_artifact'] for r in required]
required_ok=len(rkeys)==len(set(rkeys)) and all(r['path'] in keys and sha(RUN/r['path'])==r['sha256'] for r in required)
essential=['mapping/sealed.json','mapping/author_predictions.csv','mapping/class_support.csv','mapping/nn_toref_indices.csv','mapping/nn_toref_distances.csv','mapping/nn_self_indices.csv','mapping/nn_self_distances.csv','mapping/query_pca.csv','mapping/query_umap.csv','tables/cell_reference_predictions.csv','tables/cluster_label_summary.csv','tables/cohort_unit_label_summary.csv','tables/legacy_membership_mapping.csv','tables/prediction_diagnostics.csv','tables/expression_support_descriptive.csv','tables/competing_interpretation_by_cluster.csv','executor_evidence_report_zh.md','figures/visual_QA.json','logs/actual_science_exit.json']
check('required_artifact_unique_coverage',required_ok and set(essential).issubset(set(rkeys)),{'n':len(required)})
freeze=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01-ENV-IR2_resume01_freeze_v1.json')
pre={r['path']:r for r in freeze['inputs']}
post=read(RUN/'input_post_current_authority.json')['inputs']
postmap={r['path']:r for r in post}
fail=[]
for k,r in pre.items():
    p=Path(k);s=postmap.get(k,{})
    if not(p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'] and s.get('unchanged') is True and s.get('expected_sha256')==r['sha256'] and s.get('sha256')==r['sha256'] and s.get('bytes')==r['bytes']):fail.append(k)
check('all_frozen_inputs_pre_post_and_current_before_STATUS_update',len(pre)==len(post)==len(postmap)==246 and set(pre)==set(postmap) and not fail,{'n':len(pre),'failures':fail})
scripts=read(RUN/'script_manifest.json')
check('script_manifest_current_hashes',len(scripts)==len({r['path'] for r in scripts}) and all(Path(r['path']).is_file() and sha(Path(r['path']))==r['sha256'] for r in scripts),{'n':len(scripts)})
phase=read(RUN/'final_phase_status.json')
check('final_phase_science_and_boundary',phase['status']=='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW' and phase['science_completed'] is True and phase['identity_upgraded'] is False and phase['STATUS_modified'] is False and phase['source_unchanged'] is True and phase['next_stage_authorized'] is False)
seal=read(RUN/'mapping/sealed.json');exit_record=read(RUN/'logs/actual_science_exit.json')
check('actual_recovery_exit_not_parent_error',seal['status']=='M1_COMPLETE' and seal['query_n']==16323 and seal['pid']==exit_record['pid'] and exit_record['exit']==0 and exit_record['parent_exit']==1 and exit_record['actual_exit_observed'] is True and exit_record['resource_violation'] is False)
check('source_reads_and_recovery_transparent',seal['original_query_reads']==1 and seal['original_reference_reads']==1 and seal['recovery_checkpoint_reads']==1 and seal['recovery_classifier_calls']==1)
expected={'query_sha256':'52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634','reference_sha256':'03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99'}
sp=read(RUN/'input/source_pre.json');sq=read(RUN/'input/source_post.json')
check('source_hash_receipts_no_RDS_reloaded_by_Controller',all(sp[k]==sq[k]==h for k,h in expected.items()) and sq['unchanged'] is True)
adapt=read(RUN/'input/adaptation_integrity.json');lock=read(RUN/'implementation_and_input_lock.json')
check('copy_name_adaptation_values_preserved',adapt['before']==adapt['after'] and adapt['row_totals_unchanged'] is True and adapt['feature_n']==13777 and adapt['cells']==16323 and adapt['shared_reference_features']==779 and adapt['reference_feature_denominator']==800)
expected_params={'seed':20260911,'query_cells':16323,'query_joint':True,'ndim':50,'filter.cells':False,'query.assay':'RNA','direct.projection':False,'STACAS.anchor.coverage':0.7,'STACAS.correction.scale':100,'STACAS.k.anchor':5,'STACAS.k.weight':'max','skip.normalize':True,'fast.umap.predict':False,'ncores':1,'k':5,'min.confidence':0.2,'nn.decay':0.1,'labels.col':'functional.cluster'}
check('frozen_author_pin_and_mapping_parameters',lock['params']==expected_params and lock['ProjecTILs_pin']=='1159e1778820180fd0233bbfc0d7f296e35bd25f' and lock['status']=='M0_LOCKED_BEFORE_PREDICTION')
vqa=read(RUN/'figures/visual_QA.json')
active=['01_reference_projection','02_cluster_label_heatmap_v2','03_cohort_distribution_page1','04_unit_distribution_page1','04_unit_distribution_page2','05_frozen_roles_page1','06_prediction_distributions','07_marker_by_reference_label_v2','08_marker_by_frozen_cluster']
vf={r['name']:r for r in vqa['figures']}
check('all_nine_visually_checked_active_pages_hash_bound',vqa['status']=='PASS' and len(vf)==9 and set(vf)==set(active) and all(vf[n]['PNG_visual_inspection']=='PASS' and sha(RUN/'figures'/f'{n}.png')==vf[n]['png_sha256'] and sha(RUN/'figures'/f'{n}.pdf')==vf[n]['pdf_sha256'] for n in active))
check('two_superseded_images_preserved',all((RUN/'figures'/f'{name}.{ext}').is_file() for name in ['02_cluster_label_heatmap','07_marker_by_reference_label'] for ext in ['png','pdf']))
pred_review=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_prediction_review_v1.json')
m2_review=read(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v2.json')
check('independent_recorded_NN_and_summary_reviews_pass',pred_review['result']==m2_review['result']=='PASS')
row_counts={p.name:len(pd.read_csv(p,keep_default_na=False)) for p in sorted((RUN/'tables').glob('*.csv'))}
check('delivered_table_shape',row_counts['cell_reference_predictions.csv']==16323 and row_counts['cluster_label_summary.csv']==88 and row_counts['legacy_membership_mapping.csv']==24 and row_counts['expression_support_descriptive.csv']==360 and row_counts['competing_interpretation_by_cluster.csv']==11,row_counts)
result={'task':'HUMAN-CD8-REFERENCE-MAP-01','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'result':'PASS' if all(c['passed'] for c in checks) else 'RETURN','checks':checks,'output_manifest_n':len(entries),'output_manifest_sha256':sha(manifest_path),'input_n':len(pre),'STATUS_execution_hash':pre[str(ROOT/'STATUS.md')]['sha256'],'row_counts':row_counts,'PNG_visual_QA':'Controller actually inspected nine active pages, two original pages superseded for display only','PDF_visual_QA':'Same-canvas vector exports; no independent PDF raster review claimed','evidence_units':'Integrity/semantic groups overlap; not independent biological evidence','Controller_SSH_calls':0,'Controller_RDS_reads':0,'new_analysis':False}
with OUT.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False))
assert result['result']=='PASS'
