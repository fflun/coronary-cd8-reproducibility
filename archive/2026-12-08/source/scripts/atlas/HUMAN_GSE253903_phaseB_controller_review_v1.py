"""Bounded, local Controller recheck of existing Phase B tables; no RDS or new analysis."""
from pathlib import Path
import hashlib, json, shutil
from datetime import datetime, timezone
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
P = 'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_'
T = ROOT / 'results/tables'
RUN = ROOT / 'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_run01'
OUT = ROOT / 'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_controller_review_v1'
OUT.mkdir(exist_ok=True)
checks = []
def ck(name, ok, detail=''):
    checks.append(dict(check=name, passed=bool(ok), detail=str(detail)))
def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
def read(n): return pd.read_csv(T / (P+n), keep_default_na=False)
def emit(df, name): df.to_csv(OUT / name, index=False, encoding='utf-8')

# Preserve administrative pre-review bytes before the Controller changes navigation.
for n in ['PROJECT_CURRENT.md', 'STATUS.md']:
    dst = OUT / (n+'.before_review')
    if not dst.exists(): shutil.copyfile(ROOT/n, dst)
manifest = json.loads((T/(P+'output_manifest.json')).read_text(encoding='utf-8'))
hr = []
for a in manifest['artifacts']:
    f = ROOT/a['path']
    if a['role']=='ADMINISTRATIVE_POINT_IN_TIME': f = OUT/(Path(a['path']).name+'.before_review')
    actual = digest(f) if f.exists() else 'MISSING'
    hr.append(dict(path=a['path'], role=a['role'], expected=a['sha256'], actual=actual,
                   byte_match=f.exists() and f.stat().st_size==a['bytes'], hash_match=actual==a['sha256']))
emit(pd.DataFrame(hr), 'executor_manifest_recheck.csv')
ck('214_sealed_artifacts_match_pre_review_snapshot',len(hr)==214 and all(x['byte_match'] and x['hash_match'] for x in hr),len(hr))
inp = json.loads((RUN/'inputs.json').read_text(encoding='utf-8'))
ir = []
for a in inp['scientific_inputs']:
    f=ROOT/a['path']; ir.append(dict(path=a['path'],sha256=digest(f),unchanged=digest(f)==a['sha256'] and f.stat().st_size==a['bytes']))
emit(pd.DataFrame(ir),'frozen_input_recheck.csv')
ck('12_frozen_scientific_inputs_unchanged',len(ir)==12 and all(x['unchanged'] for x in ir),len(ir))

m=read('core_cell_metadata_three_resolutions.csv.gz'); e=read('extended_canonical_cell_evidence.csv.gz')
core=pd.read_csv(T/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv',keep_default_na=False)
extended=pd.read_csv(T/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_extended_reviewed_v1.csv',keep_default_na=False)
boundary=pd.read_csv(T/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_boundary_reviewed_v1.csv',keep_default_na=False)
ck('core_2698_exact_keys_order',len(m)==2698 and m.cell_key.is_unique and m.cell_key.tolist()==core.cell_key.tolist())
ck('entry_2698_4088_617_closed',len(extended)==4088 and len(boundary)==617 and set(core.cell_key)<=set(extended.cell_key) and not set(extended.cell_key)&set(boundary.cell_key))
ck('existing_panel_rows_exact_extended_keys',len(e)==4088 and e.cell_key.is_unique and set(e.cell_key)==set(extended.cell_key))
ck('patient_semantics_not_promoted',set(m.clinical_patient_id)=={'NA_NOT_LINKED'},m.clinical_patient_id.unique())
keycol='phaseB_cluster_res0.4'; m['cluster']=m[keycol].astype(int)
counts=m.groupby(['cluster','gsm']).size().rename('n').reset_index()
orig=read('core_cluster_by_source_counts.csv')
merged=orig.merge(counts,on=['cluster','gsm'],how='left',suffixes=('_old','_audit')).fillna({'n_audit':0})
ck('84_cluster_source_counts_reproduced',len(merged)==84 and (merged.n_old==merged.n_audit).all())
source_totals=m.groupby('gsm').size()
ck('within_source_denominators_reproduced',np.allclose(orig.fraction_within_source_CD8_core,[r.n/source_totals[r.gsm] for r in orig.itertuples()],atol=1e-13))

c=e.set_index('cell_key').loc[m.cell_key].copy(); c['cluster']=m.cluster.to_numpy()
genes=[x[6:] for x in e if x.startswith('count_')]
canon=read('canonical_by_core_cluster.csv'); rows=[]
for cl,g in c.groupby('cluster'):
    for gene in genes:
        vals=g['count_'+gene]; logs=g['existing_logdata_'+gene]
        rows.append(dict(group=int(cl),gene=gene,n_cells=len(g),n_detected=int((vals>0).sum()),pct_detected=100*(vals>0).mean(),mean_existing_logdata=logs.mean()))
recanon=pd.DataFrame(rows); compare=canon.merge(recanon,on=['group','gene'],suffixes=('_old','_audit'))
ck('665_canonical_detection_rows_reproduced',len(compare)==665 and (compare.n_detected_old==compare.n_detected_audit).all() and (compare.n_cells_old==compare.n_cells_audit).all())
ck('canonical_means_from_existing_export_close',np.max(np.abs(compare.mean_existing_logdata_old-compare.mean_existing_logdata_audit))<1e-12)
emit(recanon,'canonical_reaggregation.csv')

sr=[]; cr=[]
for cl,g in m.groupby('cluster'):
    ns=g.gsm.value_counts(); maxgsm=ns.index[0]; nmax=int(ns.iloc[0]); other=g[g.gsm!=maxgsm]
    sr.append(dict(cluster=int(cl),n=len(g),n_sources=len(ns),n_sources_ge5=int((ns>=5).sum()),max_source=maxgsm,
      n_max_source=nmax,max_fraction=nmax/len(g),max_source_total_core=int(source_totals[maxgsm]),
      fraction_of_max_source_core=nmax/source_totals[maxgsm],other_sources_n=len(other),other_sources=len(ns)-1,
      other_sources_ge5=int((ns.iloc[1:]>=5).sum()),max_source_median_nCount=g.loc[g.gsm==maxgsm,'nCount'].median(),
      other_sources_median_nCount=other.nCount.median(),GSM_not_donor=True))
    for label,keys in [('dominant_source',g.loc[g.gsm==maxgsm,'cell_key']),('other_sources_pooled',other.cell_key)]:
        sub=c.loc[list(keys)]
        for gene in genes:
            cr.append(dict(cluster=int(cl),split=label,dominant_source=maxgsm,gene=gene,n=len(sub),n_sources=sub.gsm.nunique(),
                           n_detected=int((sub['count_'+gene]>0).sum()),pct_detected=100*(sub['count_'+gene]>0).mean(),
                           mean_existing_logdata=sub['existing_logdata_'+gene].mean(),inference='DESCRIPTIVE_NOT_INDEPENDENT_REPLICATION'))
emit(pd.DataFrame(sr),'source_concentration_audit.csv'); emit(pd.DataFrame(cr),'source_marker_split_audit.csv')
old=read('core_cluster_source_depth_flags.csv').merge(pd.DataFrame(sr),on='cluster',suffixes=('_old','_audit'))
ck('source_concentration_reproduced',np.allclose(old.max_source_fraction,old.max_fraction,atol=1e-14) and (old.n_old==old.n_audit).all())
for r in [0.2,0.6]:
    tab=pd.crosstab(m[keycol],m['phaseB_cluster_res'+str(r)])
    tab.to_csv(OUT/f'resolution_04_vs_{r}_recheck.csv')
    ck('resolution_'+str(r)+'_keys_closed',int(tab.to_numpy().sum())==2698)

c6=c.loc[m.loc[m.cluster==6,'cell_key']].copy()
c6['T_genes_detected']=sum((c6['count_'+g]>0).astype(int) for g in ['CD3D','CD3E','CD3G','TRAC','TRBC1','TRBC2'])
c6['CD8_both_detected']=(c6.count_CD8A>0)&(c6.count_CD8B>0)
c6['mural_single_cell_counts']='NOT_EXPORTED_IN_EXISTING_95_GENE_PANEL'
cellfields=['cell_key','gsm','cluster','T_genes_detected','CD8_both_detected','count_CD3D','count_CD3E','count_CD3G','count_TRAC','count_TRBC1','count_TRBC2','count_CD8A','count_CD8B','count_TRDC','count_TRGC1','count_TRGC2','count_TYROBP','count_LST1','count_LYZ','count_COL1A1','count_DCN','mural_single_cell_counts']
emit(c6.reset_index()[cellfields], 'C6_existing_cell_evidence.csv')
top=read('top20_positive_descriptive_markers.csv'); top6=top[top.cluster==6].copy()
top6['detected_cells_reconstructed_from_fraction']=(top6.pct_detected*top6.n_cluster/100).round().astype(int)
top6['CD8A_co_detection_lower_bound']=np.maximum(0,top6.detected_cells_reconstructed_from_fraction+int((c6.count_CD8A>0).sum())-20)
top6['lower_bound_not_measured_cell_identity']=True
emit(top6,'C6_existing_top_marker_evidence.csv')
emit(m[m.cluster==6][['cell_key','gsm','nCount','nFeature','percent_mt','scrublet_score','scrublet_predicted_doublet','source_ident_preserved','feasibility_cluster',keycol,'phaseB_cluster_res0.2','phaseB_cluster_res0.6']], 'C6_depth_source_existing_QC.csv')
ck('C6_20_in_6_sources_retained',len(c6)==20 and c6.gsm.nunique()==6)
ck('C6_has_multiple_T_genes_not_CD8A_alone',bool((c6.T_genes_detected>=2).all()))
ck('descriptive_marker_not_DEG',len(top)==140 and (top.pct_detected>=10-1e-10).all() and (top.delta_mean_log1p_CPTT>0).all() and not any('p_val' in x for x in top))
ck('extended_only_not_label_transferred',len(e[~e.core.astype(bool)])==1390)
for qname in ['qc_checks.csv','delivery_QC.csv']:
    q=read(qname); col=next(x for x in ['pass','pass_','passed'] if x in q)
    ck(qname+'_all_true',q[col].astype(str).str.lower().eq('true').all(),len(q))
emit(pd.DataFrame(checks),'controller_qc_checks.csv')
summary=dict(review_time_utc=datetime.now(timezone.utc).isoformat(),scope='EXISTING_TABLE_RECHECK_ONLY_NO_RDS_NO_SSH',
             checks_passed=sum(x['passed'] for x in checks),checks_total=len(checks),source_summary=sr,
             c6=dict(n=20,sources=c6.gsm.value_counts().to_dict(),min_T_genes_detected=int(c6.T_genes_detected.min()),
                     n_both_CD8=int(c6.CD8_both_detected.sum()),mural_cellwise_NOT_READ=True),
             executor_manifest_sha256=digest(T/(P+'output_manifest.json')))
(OUT/'review_receipt.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
if not all(x['passed'] for x in checks): raise SystemExit('CONTROLLER_CHECK_FAILED')
