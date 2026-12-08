"""Authorized input/code reuse inspection only; no scores, labels or clinical tests.
Run using the previously verified Codex Python runtime; reuse cached h5py.
"""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import sys,json,csv,hashlib,shutil,re
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/planning/PAULI_CODE_REUSE_20261017_v1'
OLD=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
sys.path.insert(0,str(OLD/'private_packages'))
import numpy as np,pandas as pd,h5py
H5=OLD/'sources/unpacked/scRNA_final_dataset/GRCh38-p14-Gencode_v44_with_intron_final_data.h5ad'
sources={}
def hashfile(p,algo='sha256'):
    h=hashlib.new(algo)
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def protect(p):
    p=Path(p);sources[str(p)]={'path':str(p),'bytes':p.stat().st_size,'sha256':hashfile(p)}
    return p
def jread(p):return json.loads(protect(p).read_text(encoding='utf-8-sig'))
def dump(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),encoding='utf-8')
def csvout(name,rows):
    pd.DataFrame(rows).to_csv(OUT/'tables'/name,index=False,encoding='utf-8-sig')
def col(g,k):
    d=g[k]
    if isinstance(d,h5py.Group):
        assert d.attrs.get('encoding-type')=='categorical',(k,dict(d.attrs))
        cats=col(d,'categories');codes=d['codes'][()]
        return np.array([cats[i] if i>=0 else None for i in codes],dtype=object)
    if h5py.check_string_dtype(d.dtype) is not None:return d.asstr()[()]
    return d[()]
def frame(g):
    index=g.attrs['_index'];cols=list(g.attrs['column-order'])
    return pd.DataFrame({k:col(g,k) for k in cols},index=col(g,index))
def sparse_col(g,j,n):
    assert g.attrs['encoding-type']=='csc_matrix'
    a,b=map(int,g['indptr'][j:j+2]);rows=g['indices'][a:b];values=g['data'][a:b]
    v=np.zeros(n,dtype=np.float64);np.add.at(v,rows,values);return v

assert not (OUT/'receipts/inspection_complete.json').exists(),'Completed inspection must not be rerun'
# Actual environment and synthetic chain, before opening real object for this inspection.
toy=OUT/'receipts/synthetic.h5'
with h5py.File(toy,'w') as f:
    g=f.create_group('var');g.attrs['_index']='gene_id';g.attrs['column-order']=['HGNC_NAME']
    g.create_dataset('gene_id',data=['ENSG1','ENSG2'],dtype=h5py.string_dtype())
    c=g.create_group('HGNC_NAME');c.attrs['encoding-type']='categorical'
    c.create_dataset('categories',data=['G1','G2'],dtype=h5py.string_dtype());c.create_dataset('codes',data=[1,0])
    z=f.create_group('counts');z.attrs['encoding-type']='csc_matrix'
    z.create_dataset('indptr',data=[0,2,3]);z.create_dataset('indices',data=[0,2,1]);z.create_dataset('data',data=[2,5,3])
with h5py.File(toy,'r') as f:
    assert list(frame(f['var']).index)==['ENSG1','ENSG2']
    assert frame(f['var'])['HGNC_NAME'].tolist()==['G2','G1']
    assert np.array_equal(sparse_col(f['counts'],0,3),[2,0,5])
dump('receipts/preflight.json',{'status':'PASS','python':sys.version,'executable':sys.executable,
    'h5py':h5py.__version__,'numpy':np.__version__,'pandas':pd.__version__,
    'checks':['categorical decoding','named dataframe index','CSC selected column and row positions'],
    'workers':1,'threads':1,'installations':0,'real_expression_read_for_preflight':False})
for p in ['PROJECT_CURRENT.md','STATUS.md']:protect(ROOT/p)
protect(H5)
assert sources[str(H5)]['sha256']=='05518e5c01e6e5b3a04cc08005f811bc2159bc7c250c80596574b1eaddcd7d1b'
archive=protect(OLD/'sources/scRNA_final_dataset.zip')
assert hashfile(archive,'md5')=='454590c61aa840aabe3c524a0d1f700b'
spec=jread(ROOT/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json')
cfg=jread(ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/config.json')
ab=list(dict.fromkeys(spec['memory8']+spec['effector4']+spec['cytotoxic4']))
clinical_cfg=jread(ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/config.json')
programs={k.removeprefix('D_'):cfg['discovery_programs'][k.removeprefix('D_')] for k in clinical_cfg['program_features']}
assert len(programs)==6
genes=sorted(set(ab).union(*map(set,programs.values())))
ledger=protect(ROOT/'results/tables/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv')
ld=pd.read_csv(ledger,keep_default_na=False)
accepted=set(ld.loc[ld.broad_entry_accepted.astype(str).str.lower()=='true','cell_key'])
assert len(accepted)==1742
stable={'CAR1','CAR3','CAR5','CAR6','CAR11','CAR13','CAR17'}
stability={f'CAR{i}':('stable' if f'CAR{i}' in stable else 'unstable') for i in range(1,18)}
with h5py.File(H5,'r') as f:
    obs=frame(f['obs']);var=frame(f['var']);assert obs.index.is_unique and var.index.is_unique
    assert len(obs)==14641 and len(var)==28816
    assert 'Stability' not in obs and 'stability' not in obs
    assert all(obs.original_sample==obs.patient+'_'+obs.condition)
    obs['stable_page_20261017']=obs.patient.map(stability);assert obs['stable_page_20261017'].notna().all()
    author=(obs.final_high_level_celltype=='T-cell') & obs.final_low_level_celltype.isin(['CD8_TEM','CD8_TEFF'])
    # Source obs index is barcode; namespace it with the author's tissue key.
    keys=obs.original_sample.astype(str)+'|'+pd.Series(obs.index,index=obs.index).astype(str)
    accept=keys.isin(accepted)
    assert int(author.sum())==1894 and int(accept.sum())==1742 and (author|~accept).all()
    obs['author_cd8']=author;obs['existing_broad_entry']=accept
    cols=['patient','condition','original_sample','stable_page_20261017','batch','preparation_kit','seq_facility','Age','Sex','Symptomatic','Rupture','Stenosis_perc']
    samples=[]
    for sample,d in obs.groupby('original_sample',sort=True):
        assert all(d[k].nunique(dropna=False)==1 for k in cols)
        samples.append({**{k:d[k].iloc[0] for k in cols},'all_cells':len(d),
            'author_CD8':int(d.author_cd8.sum()),'existing_broad_entry':int(d.existing_broad_entry.sum())})
    sf=pd.DataFrame(samples);assert len(sf)==33 and sf.patient.nunique()==17
    assert sf[sf.condition=='Plaque'].patient.is_unique and len(sf[sf.condition=='Plaque'])==17
    csvout('sample_patient_tissue_coverage.csv',samples)
    csvout('plaque_patient_CD8_coverage.csv',sf[sf.condition=='Plaque'].to_dict('records'))
    clinical=[]
    for patient,d in obs.groupby('patient',sort=True):
        row={'patient':patient,'stability_zenodo_page':stability[patient]}
        for k in ['Age','Sex','Symptomatic','Rupture','Stenosis_perc','AHA classification','Hypertension','Diabetes','Smoking','Dyslipidemia','CHD','BMI','Statin']:
            vals=d[k].drop_duplicates().tolist();row[k]=';'.join(str(v) for v in vals)
        clinical.append(row)
    csvout('patient_clinical_metadata.csv',clinical)
    csvout('obs_schema.csv',[{'column':k,'dtype':str(obs[k].dtype),'n_unique':obs[k].nunique(dropna=False),'nonmissing':int(obs[k].notna().sum())} for k in obs.columns])
    structures=[]
    for path in ['X','layers/raw','layers/cellbender','layers/acosh']:
        g=f[path];structures.append({'path':path,'type':g.attrs.get('encoding-type'),
          'shape':str(g.attrs.get('shape',getattr(g,'shape',None))),
          'data_dtype':str(g['data'].dtype if isinstance(g,h5py.Group) else g.dtype),
          'stored_values':len(g['data']) if isinstance(g,h5py.Group) else int(np.prod(g.shape))})
    csvout('h5ad_layers.csv',structures)
    mappings=[];detect=[]
    for gene in genes:
        ix=np.flatnonzero(var.HGNC_NAME.to_numpy()==gene)
        mappings.append({'gene':gene,'AB_required':gene in ab,'programs':';'.join(k for k,v in programs.items() if gene in v),
                         'n_exact_HGNC_matches':len(ix),'gene_ids':';'.join(var.index[ix]),
                         'status':'UNIQUE_EXACT' if len(ix)==1 else ('MISSING_EXACT' if len(ix)==0 else 'AMBIGUOUS')})
        if len(ix)!=1:continue
        for layer in ['cellbender','raw']:
            v=sparse_col(f['layers/'+layer],int(ix[0]),len(obs))
            for scope,mask in [('author_CD8',author),('existing_broad_entry',accept),('plaque_broad_entry',accept&(obs.condition=='Plaque'))]:
                x=v[np.asarray(mask)];detect.append({'gene':gene,'layer':layer,'scope':scope,'n_cells':len(x),
                  'n_detected':int(np.sum(x>0)),'count_min':float(x.min()),'count_max':float(x.max()),
                  'variable':bool(x.min()!=x.max()),'AB_required':gene in ab})
    csvout('frozen_gene_coverage.csv',mappings);csvout('gene_detection_coverage.csv',detect)
    summaries=[]
    for name,gs in {'AB_rule_16':ab,**programs}.items():
        mapped=[r['gene'] for r in mappings if r['gene'] in gs and r['status']=='UNIQUE_EXACT']
        variable=[r['gene'] for r in detect if r['gene'] in gs and r['layer']=='cellbender' and r['scope']=='plaque_broad_entry' and r['variable']]
        summaries.append({'set':name,'n_frozen':len(gs),'n_unique_exact':len(mapped),'coverage_fraction':len(mapped)/len(gs),
          'n_variable_plaque_entry_counts':len(variable),'unresolved_exact_symbols':';'.join(sorted(set(gs)-set(mapped))),
          'warning':'Coverage and count variability only; no scoring, alias rescue or new A/B assignment'})
    csvout('program_coverage_summary.csv',summaries)
    dump('receipts/object_inspection.json',{'shape':[len(obs),len(var)],'patients':17,'original_samples':33,
        'plaque_samples':17,'control_samples':16,'author_CD8':int(author.sum()),'existing_broad_entry':int(accept.sum()),
        'plaque_author_CD8':int((author&(obs.condition=='Plaque')).sum()),
        'plaque_existing_broad_entry':int((accept&(obs.condition=='Plaque')).sum()),
        'old_H_filter_removed_cells':int(obs.original_sample.str.contains('_H').sum()),
        'stability_source':'https://zenodo.org/records/17520898 current page read 2026-10-17; sidecar only',
        'cell_key_method':'original_sample + | + original obs index',
        'new_AB_labels':0,'new_program_scores':0,'clinical_tests':0})
# Verify and index cached author code. JSON parsed as data, never executed.
tree=jread(OLD/'sources/author_github_tree.json');byname={r['path']:r for r in tree['tree'] if r['type']=='blob'}
code_rows=[]
for base in [OLD/'sources/author_code',ROOT/'results/HUMAN_GSE247238_GSE294291_SOURCE_VERSION_CLOSURE_01_v1/sources/author_code']:
    for p in base.iterdir():
        if p.suffix not in ['.ipynb','.md','.Rmd','.sh']:continue
        matches=[(k,v) for k,v in byname.items() if k.endswith('/'+p.name) or k==p.name]
        matches=[(k,v) for k,v in matches if '/.ipynb_checkpoints/' not in k]
        if len(matches)!=1:continue
        repo,meta=matches[0];b=protect(p).read_bytes();blob=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
        assert blob==meta['sha'],p
        code_rows.append({'repo_path':repo,'cached_local_path':str(p),'git_blob_sha1':blob,'tree_sha':tree['sha'],'blob_verified':True})
        if p.suffix=='.ipynb':
            nb=json.loads(b);source='\n\n'.join(f'## CELL {i} [{c["cell_type"]}]\n'+''.join(c['source']) for i,c in enumerate(nb['cells']))
            (OUT/'sources'/(p.name+'.review_source.txt')).write_text(source,encoding='utf-8')
csvout('cached_author_code_index.csv',code_rows)
csvout('cached_repository_inventory.csv',[{'repo_path':k,'git_blob_sha1':v['sha'],'bytes':v.get('size')} for k,v in byname.items() if '/.ipynb_checkpoints/' not in k and not k.startswith('.ipynb_checkpoints/')])
for p in sources:
    assert hashfile(Path(p))==sources[p]['sha256'],p
csvout('protected_sources_sha256.csv',list(sources.values()))
dump('receipts/inspection_complete.json',{'status':'PASS_INPUT_INSPECTION_ONLY','utc':datetime.now(timezone.utc).isoformat(),
   'all_protected_sources_unchanged':True,'source_files':len(sources),'pickle_loads':0,'author_code_execution':False,
   'program_coverage':summaries})
print(json.dumps({'status':'PASS','shape':[14641,28816],'patients':17,'samples':33,'program_coverage':summaries},ensure_ascii=False))
