"""Limited controller verification of accepted inputs and new reference sidecars.
No readRDS, numerical reanalysis, projection, or changes to frozen objects.
"""
from pathlib import Path
import csv, json, hashlib, collections, datetime
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01'
BODY=RUN/'logs/transport03/snapshot/body'
BASE=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01'
BUNDLE=BASE/'m1_ir1/interface_revision02/staging/remote/I1/bundle'
def readcsv(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p,algorithm='sha256'):
 h=hashlib.new(algorithm)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
checks=[]
def ck(name,ok,observed=None):checks.append({'check':name,'pass':bool(ok),'observed':observed})
freeze=json.loads((ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_input_freeze_v1.json').read_text(encoding='utf-8'))
for x in freeze['inputs']:
 p=Path(x['path']);ck('input_preserved:'+str(p),p.stat().st_size==x['bytes'] and sha(p)==x['sha256'])
ref=ROOT/'data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds'
ck('reference_size',ref.stat().st_size==257797783,ref.stat().st_size)
ck('reference_published_MD5',sha(ref,'md5')=='524d9a554241f18ad3bb976c88c6a179',sha(ref,'md5'))
ck('reference_SHA256',sha(ref)=='03516ffdb30b6a217cae28e7988be433169731b2e1169f610bbe12b8384aee99',sha(ref))
br=json.loads((BODY/'body_receipt.json').read_text())
ck('body_read_receipt',br['reference_reads']==1 and br['project_reads']==0 and br['validity'] is True and br['query_projection'] is False,br)
ex=json.loads((BODY/'process_exit.json').read_text());ck('reader_actual_exit',ex['exit']==0,ex)
pre=json.loads((BODY.parent/'reference_pre.json').read_text());post=json.loads((BODY.parent/'reference_post.json').read_text());ck('remote_reference_prepost',pre==post)
a=readcsv(BODY/'reference_public_metadata.csv')
ck('actual_reference_cell_count',len(a)==10045,len(a));ck('reference_unique_cells',len({r['reference_cell'] for r in a})==len(a))
labels=dict(collections.Counter(r['functional.cluster'] for r in a))
expected={'CD8.NaiveLike':1646,'CD8.CM':2000,'CD8.EM':2000,'CD8.TEMRA':972,'CD8.TPEX':898,'CD8.TEX':2000,'CD8.MAIT':529}
ck('labels_and_counts',labels==expected,labels)
sources={k:len({r[k] for r in a}) for k in ['SampleLabel','SampleID','Sample','Tissue']}
ck('source_label_counts_not_donor',sources=={'SampleLabel':20,'SampleID':20,'Sample':15,'Tissue':7},sources)
geo_na=sum(r['GEO_RNA'] in ('','NA') for r in a)
geo_non_na={r['GEO_RNA'] for r in a if r['GEO_RNA'] not in ('','NA')}
ck('GEO_missingness',geo_na==541 and len(geo_non_na)==18,{'missing_cells':geo_na,'actual_nonmissing_accessions':len(geo_non_na)})
layer=readcsv(BODY/'assay_layers.csv')
rna=next(r for r in layer if r['assay']=='RNA' and r['layer']=='counts')
ck('RNA_full_counts_present',int(rna['n_features'])==27407 and int(rna['n_cells'])==10045 and rna['counts_integer']=='TRUE',rna)
integ=next(r for r in layer if r['assay']=='integrated' and r['layer']=='data')
ck('integrated_feature_count',int(integ['n_features'])==800,integ)
features=readcsv(BODY/'reference_features.csv')
refgenes={r['feature'] for r in features if r['assay']=='RNA'}
integrated={r['feature'] for r in features if r['assay']=='integrated'}
cfg=json.loads((BASE/'resume01/input_config.json').read_text(encoding='utf-8'))
catalog=readcsv(BUNDLE/'RNA_feature_catalog.csv');hvg=readcsv(BUNDLE/'HVG_full_list.csv')
# Discover existing single feature column; never infer symbols from expression/aliases.
def feature_set(rows):
 keys=list(rows[0]); field=next((k for k in ('gene','feature','feature_name') if k in keys),None)
 if field is None and len(keys)==1:field=keys[0]
 if field is None:raise ValueError({'ambiguous_feature_schema':keys})
 return {r[field] for r in rows}
projectgenes=feature_set(catalog);projecthvg=feature_set(hvg)
coverage={}
for name,q in [('project_RNA',projectgenes),('project_HVG',projecthvg),('fixed_canonical93',set(cfg['fixed_genes']))]:
 coverage[name]={'n_query':len(q),'in_reference_RNA':len(q&refgenes),'absent_reference_RNA':sorted(q-refgenes),'in_reference_integrated':len(q&integrated)}
coverage['reference_integrated_in_project']={'n_reference':len(integrated),'n_in_project_RNA':len(integrated&projectgenes),'missing':sorted(integrated-projectgenes)}
ck('feature_universes',len(projectgenes)==13777 and len(projecthvg)==3000 and len(refgenes)==27407 and len(integrated)==800)
out={'task':'HUMAN-CD8-STATE-REFERENCE-01','created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'scope':'Independent bounded verification of real reference sidecars and hash; not a new scientific analysis','checks':checks,'failures':[x for x in checks if not x['pass']],'feature_compatibility':coverage,'limitations':['Sample field values not verified independent donors','GEO_RNA mixed GSM/SRR must resolve to study before source-overlap conclusions','Cohort/Type/Sorted exist in object inventory but values not exported; no reread authorized','Empty integrated counts 0x0 is absent layer content, not observed biological zero','Reference TPEX label is pre-existing label, not project target identity'],'project_RDS_reads':0,'reference_object_deserializations_by_controller':0,'query_mapping':False}
dest=ROOT/'results/tables/HUMAN-CD8-STATE-REFERENCE-01_controller_prechecks_v1.json'
with dest.open('x',encoding='utf-8',newline='\n') as f:json.dump(out,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps({'checks':len(checks),'failures':len(out['failures']),'coverage':coverage,'file':str(dest)},ensure_ascii=False))
