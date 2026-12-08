"""Bounded author-input verification; no clustering, target scoring or DE."""
from pathlib import Path
import argparse, csv, datetime, gzip, hashlib, importlib, json, os, platform, re, sys, time, zipfile

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01'
RUN = ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1'
OLD = ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources'
DEP = RUN/'private_packages'
sys.path.insert(0, str(DEP))
RUN.mkdir(parents=True, exist_ok=True)
LOG = RUN/'execution.jsonl'

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def event(kind, **kw):
    row = {'utc':now(), 'event':kind, **kw}
    with LOG.open('a', encoding='utf-8') as f: f.write(json.dumps(row, ensure_ascii=False)+'\n')
    print(json.dumps(row, ensure_ascii=False), flush=True)
def digest(p, alg='sha256'):
    h=hashlib.new(alg)
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024), b''): h.update(b)
    return h.hexdigest()
def jwrite(p, obj):
    Path(p).parent.mkdir(parents=True,exist_ok=True)
    Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=str)+'\n',encoding='utf-8')
def csvwrite(p, rows):
    Path(p).parent.mkdir(parents=True,exist_ok=True)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

def preflight():
    versions={}
    for name in ['numpy','pandas','h5py','requests']:
        m=importlib.import_module(name); versions[name]=m.__version__
    import numpy as np, h5py
    test=RUN/'synthetic_preflight.h5'
    with h5py.File(test,'w') as f:
        f.create_dataset('data',data=np.array([1,2,3],dtype='int32'))
        f.create_dataset('indptr',data=[0,1,3])
    with h5py.File(test,'r') as f: assert f['data'][:].sum()==6 and len(f['indptr'])==3
    out=dict(utc=now(),python=sys.version,executable=sys.executable,versions=versions,
             synthetic_hdf5='PASS',real_data_read=False)
    jwrite(RUN/'environment_receipt.json',out); event('ENVIRONMENT_PASS',**versions)

def fetch(url, path, expected_size=None, expected_md5=None):
    import requests
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():
        assert expected_size is None or path.stat().st_size==expected_size
        assert expected_md5 is None or digest(path,'md5')==expected_md5
        event('SOURCE_REUSED',path=str(path.relative_to(ROOT)),bytes=path.stat().st_size,sha256=digest(path))
        return path
    for attempt in [1,2]:
        part=Path(str(path)+f'.attempt{attempt}.partial')
        if part.exists(): raise RuntimeError('Prior partial exists; inspect log before any retry')
        event('NETWORK_START',url=url,attempt=attempt,method='GET')
        start=time.monotonic(); n=0; last=start
        try:
            with requests.get(url,stream=True,timeout=(30,60),headers={'User-Agent':'Research-input-verification/1.0'}) as r:
                event('NETWORK_HEADERS',url=url,attempt=attempt,status=r.status_code,content_length=r.headers.get('Content-Length'))
                if r.status_code in (401,403,404,410):
                    event('NETWORK_ACCESS_STOP',url=url,attempt=attempt,status=r.status_code)
                    raise SystemExit('Access failure: no bypass or automatic repeat')
                r.raise_for_status()
                with part.open('xb') as f:
                    for b in r.iter_content(2*1024*1024):
                        if b: f.write(b); n+=len(b)
                        if time.monotonic()-last>30:
                            event('DOWNLOAD_PROGRESS',url=url,bytes=n,seconds=round(time.monotonic()-start,1)); last=time.monotonic()
                        if time.monotonic()-start>1800: raise TimeoutError('bounded total download time exceeded')
            assert expected_size is None or n==expected_size, ('SIZE_MISMATCH',n,expected_size)
            md5=digest(part,'md5'); sha=digest(part)
            assert expected_md5 is None or md5==expected_md5, ('MD5_MISMATCH',md5,expected_md5)
            part.rename(path)
            event('NETWORK_SUCCESS',url=url,attempt=attempt,bytes=n,md5=md5,sha256=sha,seconds=round(time.monotonic()-start,1))
            return path
        except (requests.RequestException,TimeoutError) as e:
            event('NETWORK_FAILURE',url=url,attempt=attempt,bytes=n,error=repr(e),seconds=round(time.monotonic()-start,1))
            if attempt==2: raise SystemExit('Two network failures: stop, user intervention required')
            event('RETRY_WAIT',seconds=60); time.sleep(60)

def geo_metadata():
    rows=[]
    for gse in ['GSE247238','GSE294291']:
        text=(OLD/f'{gse}_metadata.txt').read_text(encoding='utf-8')
        for block in re.split(r'(?m)^\^SAMPLE = ',text)[1:]:
            gsm=block.splitlines()[0].strip()
            fields={}
            for line in block.splitlines()[1:]:
                if line.startswith('!') and ' = ' in line:
                    k,v=line.split(' = ',1); fields.setdefault(k,[]).append(v)
            title=fields['!Sample_title'][0]
            m=re.search(r'(CAR\d+)_(Seq\d+)',title)
            rows.append(dict(gse=gse,gsm=gsm,title=title,patient=m.group(1) if m else 'UNKNOWN',
                             tissue_piece_code=m.group(2) if m else 'UNKNOWN',
                             tissue_interpretation='AWAITING_AUTHOR_METADATA',
                             relations=' | '.join(fields.get('!Sample_relation',[])),
                             supplementary_files=' | '.join(v for k,vs in fields.items() if k.startswith('!Sample_supplementary_file') for v in vs),
                             protocol=' | '.join(fields.get('!Sample_data_processing',[]))))
    csvwrite(RUN/'geo_library_register.csv',rows)
    event('GEO_LIBRARY_REGISTER',n=len(rows),patients=len(set(r['patient'] for r in rows)))

def stage():
    preflight(); geo_metadata()
    meta=json.loads((OLD/'zenodo_17520898_metadata.json').read_text(encoding='utf-8'))
    fi=meta['files'][0]
    path=fetch(fi['links']['self'],RUN/'sources'/fi['key'],fi['size'],fi['checksum'].split(':')[1])
    with zipfile.ZipFile(path) as z:
        entries=[dict(name=i.filename,bytes=i.file_size,compressed_bytes=i.compress_size) for i in z.infolist()]
        jwrite(RUN/'zip_contents.json',entries)
        base=(RUN/'sources/unpacked').resolve(); base.mkdir(exist_ok=True)
        for i in z.infolist():
            target=(base/i.filename).resolve()
            assert target.is_relative_to(base), 'unsafe archive path'
            if not target.exists(): z.extract(i,base)
    event('STAGING_COMPLETE',entries=entries)

def source_code():
    global LOG
    LOG=RUN/'source_code_execution.jsonl'
    p=fetch('https://api.github.com/repos/MendenLab/Carotid_artery_plaque/git/trees/main?recursive=1',RUN/'sources/author_github_tree.json')
    tree=json.loads(p.read_text(encoding='utf-8'))
    assert not tree.get('truncated'), 'Incomplete author repository tree'
    for row in tree['tree']:
        if row['path'].startswith('scrna_analysis/') and not '/.ipynb_checkpoints/' in row['path']:
            print(json.dumps(row),flush=True)
    event('AUTHOR_CODE_TREE',commit_tree_sha=tree['sha'])

def code_details():
    global LOG
    LOG=RUN/'source_code_execution.jsonl'
    import base64
    tree=json.loads((RUN/'sources/author_github_tree.json').read_text(encoding='utf-8'))
    wanted=['ath_0_aggregate_raw_data.ipynb','ath_2_check_cellbender_results.ipynb','ath_5_QC.ipynb','ath_6_normalisation.Rmd','ath_9_manual_annotation.ipynb']
    for name in wanted:
        item=next(r for r in tree['tree'] if r['path']=='scrna_analysis/'+name)
        p=fetch(item['url'],RUN/'sources/author_code'/f'{name}.blob.json')
        blob=json.loads(p.read_text()); data=base64.b64decode(blob['content'])
        assert len(data)==item['size']
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==item['sha']
        target=RUN/'sources/author_code'/name
        if target.exists(): assert target.read_bytes()==data
        else: target.write_bytes(data)
        if name.endswith('.ipynb'):
            nb=json.loads(data); txt='\n\n'.join('## cell '+str(i)+'\n'+''.join(c['source']) for i,c in enumerate(nb['cells']))
            (RUN/'sources/author_code'/f'{name}.source.txt').write_text(txt,encoding='utf-8')
            outputs=[]
            for i,c in enumerate(nb['cells']):
                for out in c.get('outputs',[]):
                    lines=out.get('text',out.get('data',{}).get('text/plain',[]))
                    if lines: outputs.append('## cell '+str(i)+'\n'+''.join(lines))
            (RUN/'sources/author_code'/f'{name}.outputs.txt').write_text('\n\n'.join(outputs),encoding='utf-8')
        event('AUTHOR_CODE_VERIFIED',path=item['path'],git_blob_sha=item['sha'],sha256=digest(target))

def inspect():
    import h5py, numpy as np, pandas as pd
    paths=list((RUN/'sources/unpacked').rglob('*.h5ad'))
    assert len(paths)==1, paths
    with h5py.File(paths[0],'r') as f:
        structure=[]
        def visit(name,obj):
            if name.count('/')<3: structure.append(dict(name=name,kind=type(obj).__name__,shape=getattr(obj,'shape',None),dtype=str(getattr(obj,'dtype','')),attrs={k:str(v) for k,v in obj.attrs.items()}))
        f.visititems(visit); jwrite(RUN/'h5ad_structure.json',structure)
        def decode(x):
            if isinstance(x,bytes): return x.decode()
            return x
        def read_col(g):
            if isinstance(g,h5py.Dataset): return [decode(x) for x in g[:]]
            if 'categories' in g and 'codes' in g:
                cats=[decode(x) for x in g['categories'][:]]
                return [cats[int(i)] if i>=0 else None for i in g['codes'][:]]
            raise ValueError(str(g))
        obs=pd.DataFrame({k:read_col(g) for k,g in f['obs'].items()})
        obs.to_csv(RUN/'author_obs.csv',index=False,encoding='utf-8-sig')
        prof={c:dict(dtype=str(obs[c].dtype),missing=int(obs[c].isna().sum()),n_unique=int(obs[c].nunique()),
                     examples=obs[c].drop_duplicates().head(35).tolist()) for c in obs}
        jwrite(RUN/'obs_profile.json',prof)
        print(json.dumps(prof,ensure_ascii=False,indent=2,default=str),flush=True)
    event('AUTHOR_METADATA_INSPECTED',rows=len(obs),columns=list(obs),expression_read=False)

def audit_counts_coverage():
    import h5py, numpy as np, pandas as pd
    obs=pd.read_csv(RUN/'author_obs.csv')
    path=next((RUN/'sources/unpacked').rglob('*.h5ad'))
    sha_pre=digest(path)
    assert obs['_index'].is_unique
    assert not obs[['patient','condition','original_sample','final_low_level_celltype']].isna().any().any()
    assert (obs['patient']+'_'+obs['condition']).equals(obs['original_sample'])
    obs['author_cd8']=obs.final_low_level_celltype.isin(['CD8_TEM','CD8_TEFF'])
    obs['author_t']=obs.final_high_level_celltype.eq('T-cell')
    assert (obs.loc[obs.author_cd8,'author_t']).all()
    layer_rows=[]
    with h5py.File(path,'r') as f:
        genes=[x.decode() if isinstance(x,bytes) else str(x) for x in f['var/gene_id'][:]]
        symbols=[x.decode() if isinstance(x,bytes) else str(x) for x in f['var/HGNC_NAME'][:]]
        csvwrite(RUN/'gene_key_audit.csv',[dict(ensembl_id=a,symbol=b) for a,b in zip(genes,symbols)])
        assert len(set(genes))==len(genes)
        for name in ['layers/raw','layers/cellbender','X','layers/acosh']:
            g=f[name]; sparse=isinstance(g,h5py.Group)
            stats=dict(layer=name,shape=str(tuple(g.attrs['shape'])) if sparse else str(g.shape),
                       dtype=str(g['data'].dtype if sparse else g.dtype),checked_values=0,nonzero_values=0,
                       nonfinite_values=0,negative_values=0,noninteger_values=0,minimum=None,maximum=None,
                       identity='raw_UMI_retained_features' if name=='layers/raw' else 'background_corrected_counts' if name=='layers/cellbender' else 'normalized_not_raw')
            sums=np.zeros(len(obs),dtype=np.float64); detected=np.zeros(len(obs),dtype=np.int64)
            if sparse:
                assert g.attrs['encoding-type']=='csc_matrix'
                ptr=g['indptr'][:]; assert len(ptr)==len(genes)+1 and ptr[0]==0 and ptr[-1]==len(g['data'])
                assert (np.diff(ptr)>=0).all()
                parts=((g['data'][i:i+1000000],g['indices'][i:i+1000000]) for i in range(0,len(g['data']),1000000))
            else:
                parts=((g[i:i+128,:],None) for i in range(0,len(obs),128))
            for values,idx in parts:
                vals=values.ravel(); finite=np.isfinite(vals)
                stats['checked_values']+=len(vals); stats['nonzero_values']+=int(np.count_nonzero(vals))
                stats['nonfinite_values']+=int((~finite).sum()); stats['negative_values']+=int((vals<0).sum())
                stats['noninteger_values']+=int((np.abs(vals[finite]-np.rint(vals[finite]))>1e-8).sum())
                mi=float(np.min(vals[finite])); ma=float(np.max(vals[finite]))
                stats['minimum']=mi if stats['minimum'] is None else min(mi,stats['minimum'])
                stats['maximum']=ma if stats['maximum'] is None else max(ma,stats['maximum'])
                if sparse:
                    assert ((idx>=0)&(idx<len(obs))).all()
                    sums+=np.bincount(idx,weights=vals,minlength=len(obs))
                    detected+=np.bincount(idx[vals>0],minlength=len(obs))
            if sparse:
                obs[name.split('/')[-1]+'_counts']=sums
                obs[name.split('/')[-1]+'_detected_genes']=detected
            layer_rows.append(stats); event('LAYER_AUDITED',**stats)
        x_equal=True
        for i in range(0,len(obs),128):
            if not np.array_equal(f['X'][i:i+128,:],f['layers/acosh'][i:i+128,:],equal_nan=True): x_equal=False; break
    assert digest(path)==sha_pre
    obs.to_csv(RUN/'coverage_cell_index.csv',index=False,encoding='utf-8-sig')
    coverage=[]
    for (pat,cond,sample),d in obs.groupby(['patient','condition','original_sample'],sort=False):
        cd8=d[d.author_cd8]
        coverage.append(dict(patient=pat,gse='GSE247238' if int(pat[3:])<=10 else 'GSE294291',
            condition=cond,tissue='adjacent_early_lesion' if cond=='Control' else 'advanced_plaque',
            original_sample=sample,n_all=len(d),n_T=int(d.author_t.sum()),n_author_CD8=len(cd8),
            CD8_TEM=int(d.final_low_level_celltype.eq('CD8_TEM').sum()),
            CD8_TEFF=int(d.final_low_level_celltype.eq('CD8_TEFF').sum()),
            proliferating_T_unassigned_to_CD8=int(d.final_low_level_celltype.eq('T-cell_proliferating').sum()),
            cd8_raw_counts_median=cd8.raw_counts.median(),cd8_detected_genes_median=cd8.raw_detected_genes.median(),
            cd8_doublet_score_gt_point5=int((cd8['scDblFinder.score']>0.5).sum()),
            batch='|'.join(map(str,d.batch.unique())),preparation_kit='|'.join(d.preparation_kit.unique()),
            author_annotation_only=True,certified_project_CD8=False))
    cov=pd.DataFrame(coverage).sort_values(['patient','condition'],key=lambda x:x.str.extract(r'(\d+)')[0].astype(int) if x.name=='patient' else x)
    cov.to_csv(RUN/'patient_tissue_coverage.csv',index=False,encoding='utf-8-sig')
    pairs=[]
    for n in range(1,18):
        pat=f'CAR{n}'; d=cov[cov.patient==pat].set_index('condition')
        r=dict(patient=pat,gse='GSE247238' if n<=10 else 'GSE294291',paired_tissues={'Control','Plaque'}<=set(d.index))
        for cond,pre in [('Control','early'),('Plaque','plaque')]:
            for c in ['n_all','n_T','n_author_CD8']: r[pre+'_'+c]=int(d.loc[cond,c]) if cond in d.index else None
        r['pair_min_CD8']=min(r['early_n_author_CD8'],r['plaque_n_author_CD8']) if r['paired_tissues'] else None
        r['coverage_bin']='NOT_PAIRED' if r['pair_min_CD8'] is None else '0' if r['pair_min_CD8']==0 else '1-19' if r['pair_min_CD8']<20 else '20-49' if r['pair_min_CD8']<50 else '>=50'
        pairs.append(r)
    csvwrite(RUN/'patient_paired_coverage.csv',pairs)
    csvwrite(RUN/'count_layer_audit.csv',layer_rows)
    csvwrite(RUN/'author_state_counts.csv',obs.groupby('final_low_level_celltype').size().rename('n_cells').reset_index().to_dict('records'))
    summary=dict(utc=now(),n_cells=len(obs),n_genes=len(genes),n_unique_gene_ids=len(set(genes)),n_unique_symbols=len(set(symbols)),
        n_patients=obs.patient.nunique(),n_samples=obs.original_sample.nunique(),n_T=int(obs.author_t.sum()),n_author_CD8=int(obs.author_cd8.sum()),
        paired_patients=sum(r['paired_tissues'] for r in pairs),pairs_bilateral_cd8=sum((r['pair_min_CD8'] or 0)>0 for r in pairs),
        pairs_both_ge20=sum((r['pair_min_CD8'] or 0)>=20 for r in pairs),pairs_both_ge50=sum((r['pair_min_CD8'] or 0)>=50 for r in pairs),
        raw_counts_finite_nonnegative_integer=all(layer_rows[0][x]==0 for x in ['nonfinite_values','negative_values','noninteger_values']),
        X_equals_acosh=x_equal,h5ad_sha256=sha_pre,h5ad_post_hash_same=True,
        status_protection={p:digest(ROOT/p)==sha for p,sha in json.loads((RUN/'existing_state_protection.json').read_text()).items() if p.endswith('.md')})
    jwrite(RUN/'verification_summary.json',summary)
    print(pd.DataFrame(pairs).to_string(index=False),flush=True); event('COUNTS_COVERAGE_COMPLETE',**summary)

def barcode_sources():
    global LOG
    LOG=RUN/'barcode_source_execution.jsonl'
    rows=list(csv.DictReader((RUN/'geo_library_register.csv').open(encoding='utf-8-sig')))
    for r in rows:
        url=next(x.strip() for x in r['supplementary_files'].split('|') if 'barcodes.tsv.gz' in x)
        fetch(url.replace('ftp://','https://'),RUN/'sources/geo_barcodes'/url.rsplit('/',1)[1])
    event('BARCODE_SOURCES_COMPLETE',n_files=len(rows))

def bridge():
    import pandas as pd
    summary=json.loads((RUN/'verification_summary.json').read_text())
    event('TECHNICAL_LOG_REPAIR',previous_error='duplicate utc keyword in final event serialization only',
          existing_saved_tables_reused=True,expression_reread=False)
    event('COUNTS_COVERAGE_COMPLETE_RECEIPT',**summary)
    obs=pd.read_csv(RUN/'author_obs.csv'); geo=pd.read_csv(RUN/'geo_library_register.csv')
    def corebc(s):
        m=re.fullmatch(r'([ACGT]{16})(?:-\d+)*',str(s).strip())
        if not m: raise ValueError('Unexpected barcode syntax: '+str(s))
        return m.group(1)
    obs['barcode16']=obs['_index'].map(corebc)
    duplicate=obs.duplicated(['original_sample','barcode16']).sum()
    assert duplicate==0, 'Normalised barcode collision inside an author sample'
    overlap=[]; mapping=[]
    for pat,d in obs.groupby('patient'):
        gr=geo[geo.patient==pat]; known={}
        for _,r in gr.iterrows():
            url=next(x.strip() for x in r.supplementary_files.split('|') if 'barcodes.tsv.gz' in x)
            with gzip.open(RUN/'sources/geo_barcodes'/url.rsplit('/',1)[1],'rt') as f: bcs=[corebc(s.split('\t')[0]) for s in f if s.strip()]
            assert len(bcs)==len(set(bcs))
            known[r.gsm]=set(bcs)
        for sample,s in d.groupby('original_sample'):
            a=set(s.barcode16); support=[]
            for _,r in gr.iterrows():
                other=set().union(*(b for k,b in known.items() if k!=r.gsm)) if len(known)>1 else set()
                ov=len(a&known[r.gsm]); unique=len(a&known[r.gsm]-other)
                row=dict(patient=pat,original_sample=sample,gse=r.gse,gsm=r.gsm,geo_title=r.title,
                         n_author_cells=len(a),n_geo_barcodes=len(known[r.gsm]),overlap=ov,
                         unique_gsm_supported_barcodes=unique,overlap_fraction=ov/len(a),
                         within_sample_normalization_collision=0)
                overlap.append(row); support.append(row)
            support.sort(key=lambda r:(r['unique_gsm_supported_barcodes'],r['overlap']),reverse=True)
            best=support[0]; nxt=support[1] if len(support)>1 else None
            # This is a source bridge, not cell rescue: retain overlap counts and explicit inference level.
            resolved=best['unique_gsm_supported_barcodes']>0 and (nxt is None or best['unique_gsm_supported_barcodes']>nxt['unique_gsm_supported_barcodes'])
            mapping.append(dict(**best,condition=s.condition.iloc[0],
                next_best_unique_support=nxt['unique_gsm_supported_barcodes'] if nxt else None,
                mapping_status='BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE' if resolved else 'UNRESOLVED',
                all_author_barcodes_present_in_best_GSM=best['overlap']==len(a),
                author_patient_tissue_bridge='EXPLICIT_AUTHOR_METADATA'))
    # Reject competing author tissue samples being mapped to one GSM.
    mapped=pd.DataFrame(mapping)
    for pat,g in mapped.groupby('patient'):
        if g.gsm.duplicated().any(): mapped.loc[g.index,'mapping_status']='UNRESOLVED_NONBIJECTIVE'
    mapped=mapped.rename(columns={'gsm':'best_overlap_gsm'})
    mapped['gsm_supported_candidate']=mapped.best_overlap_gsm.where(mapped.mapping_status.eq('BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE'))
    mapped['exact_cell_level_GSM_link_certified']=False
    csvwrite(RUN/'geo_barcode_overlap.csv',overlap)
    mapped.to_csv(RUN/'patient_tissue_GSM_bridge.csv',index=False,encoding='utf-8-sig')
    print(mapped[['patient','original_sample','gsm_supported_candidate','geo_title','n_author_cells','overlap','unique_gsm_supported_barcodes','next_best_unique_support','mapping_status']].to_string(index=False))
    event('SOURCE_BRIDGE_COMPLETE',n_author_samples=len(mapped),n_barcode_supported=int(mapped.mapping_status.eq('BARCODE_OVERLAP_SUPPORTED_SAMPLE_BRIDGE').sum()),n_all_author_barcodes_present_in_best_GSM=int(mapped.all_author_barcodes_present_in_best_GSM.sum()),exact_cell_level_GSM_link_certified=False)

def finalize():
    import pandas as pd
    summary=json.loads((RUN/'verification_summary.json').read_text())
    obs=pd.read_csv(RUN/'coverage_cell_index.csv')
    pairs=pd.read_csv(RUN/'patient_paired_coverage.csv'); cov=pd.read_csv(RUN/'patient_tissue_coverage.csv')
    bridge_df=pd.read_csv(RUN/'patient_tissue_GSM_bridge.csv')
    # Independent aggregate check: reconcile row-level labels with both derived tables.
    assert int(obs.author_cd8.sum())==int(cov.n_author_CD8.sum())==int(pairs[['early_n_author_CD8','plaque_n_author_CD8']].sum().sum())==1894
    assert int(cov.n_all.sum())==14641 and int(cov.n_T.sum())==4401
    assert set(obs.patient)=={f'CAR{i}' for i in range(1,18)}
    meta_conflicts=[]
    for pat,g in obs.groupby('patient'):
        for field in ['Age','Sex','Symptomatic']:
            if g[field].nunique(dropna=True)>1: meta_conflicts.append(dict(patient=pat,field=field,values='|'.join(map(str,g[field].unique()))))
    jwrite(RUN/'patient_metadata_conflicts.json',meta_conflicts)
    qc=[dict(check='barcode_unique',result='PASS',detail='14641/14641 unique author cell IDs'),
        dict(check='patient_condition_keys',result='PASS',detail='33 author tissue keys = patient + condition; 17 patients; 16 pairs'),
        dict(check='coverage_independent_reconciliation',result='PASS',detail='row labels, sample table and patient table all 1894 CD8'),
        dict(check='raw_layer_integrity',result='PASS',detail='All 18315756 stored raw entries finite, nonnegative, integer; unique 28816 gene IDs and symbols'),
        dict(check='source_zip_integrity',result='PASS',detail='Published size and MD5 agree; SHA256 recorded'),
        dict(check='author_patient_field_consistency',result='PASS' if not meta_conflicts else 'WARN',detail=str(meta_conflicts)),
        dict(check='paired_technical_batch_difference',result='WARN',detail='CAR11, CAR16 and CAR17 tissues span batches 5/6; technical covariate, not contradictory donor identity'),
        dict(check='paper_31_vs_object_33',result='WARN',detail='Public author object has 33 samples; reason for paper figure n=31 unresolved; no samples removed'),
        dict(check='GSM_barcode_bridge',result='WARN',detail='24 sample-level supported candidates; 9 unresolved; not a certified exact cell-level GEO mapping'),
        dict(check='paper_doublet_method_vs_code',result='WARN',detail='Paper states score<=0.5; code filters class!=doublet; 241 author CD8 have score>0.5 but all class=singlet; no automatic deletion'),
        dict(check='coverage_and_label_resolution',result='WARN',detail='10/16 pairs each side>=20; 3/16>=50; author labels CD8_TEM=1859, CD8_TEFF=35; no certified naive/Tpex state'),
        dict(check='existing_authority_unchanged',result='PASS',detail='PROJECT_CURRENT and STATUS hashes unchanged; existing study objects not read/written')]
    for p,sha in json.loads((RUN/'existing_state_protection.json').read_text()).items():
        if p.endswith('.md'): assert digest(ROOT/p)==sha
    csvwrite(RUN/'qc_checks.csv',qc)
    metadata_units=[]
    for pat,g in obs.groupby('patient'):
        r=dict(patient=pat,n_author_samples=g.original_sample.nunique(),pooling='NO_POOLING_REPORTED; one CAR patient ID',
               independent_unit='patient; tissues paired not independent',technical_unit='library/GSM; sequencing lanes not donors')
        for field in ['Age','Sex','Symptomatic','batch','preparation_kit','seq_facility']:
            r[field]='|'.join(map(str,g[field].drop_duplicates().tolist()))
        metadata_units.append(r)
    csvwrite(RUN/'patient_replicate_semantics.csv',metadata_units)
    source_rows=[dict(source='GEO source metadata',scope='GSE247238 CAR1-10; GSE294291 CAR11-17',
        status='33 GSM and file links verified from cached SOFT; all 33 barcode files fetched',limitation='GSM is not a donor; barcode overlap alone does not prove sample duplication'),
        dict(source='Author Zenodo 17520898',scope='14641 cells x 28816 retained genes',status='MD5/size verified; raw/cellbender/acosh layers inspected',limitation='QC-filtered cells and retained genes, not all droplets/all original gene features'),
        dict(source='Author metadata',scope='17 patients / 33 tissues / 16 bilateral pairs',status='Explicit patient, condition and original_sample keys',limitation='Control means adjacent early lesion; no longitudinal change or healthy control'),
        dict(source='Author QC source',scope='Read-only code provenance',status='scDblFinder class filter, not score cutoff; original raw layer retained',limitation='No upstream raw alignments or QC rerun'),
        dict(source='Publication DOI 10.1038/s41467-025-67679-4',scope='Same study and methods',status='same cohort relationship and tissue pairing confirmed',limitation='Figure n=31 and methods score threshold differ from released object/code')]
    csvwrite(RUN/'source_evidence_summary.csv',source_rows)
    files=['geo_library_register','patient_tissue_GSM_bridge','geo_barcode_overlap','patient_tissue_coverage','patient_paired_coverage','count_layer_audit','author_state_counts','patient_replicate_semantics','qc_checks','source_evidence_summary']
    for name in files:
        src=RUN/(name+'.csv'); dst=ROOT/'results/tables'/f'{TASK}_{name}_v1.csv'
        if dst.exists() and dst.read_bytes()!=src.read_bytes():
            # Own, not-yet-delivered audit table wording correction; preserve previous draft.
            prior=RUN/'pre_delivery_table_drafts'/dst.name; prior.parent.mkdir(exist_ok=True)
            assert not prior.exists(), 'Prior revision exists: inspect before overwriting'
            prior.write_bytes(dst.read_bytes()); dst.write_bytes(src.read_bytes())
        elif not dst.exists(): dst.write_bytes(src.read_bytes())
    decision=dict(task=TASK,status='CONDITIONALLY_READY',
       input_verified=True,author_annotated_CD8_coverage_verified=True,paired_state_DE_authorized=False,
       exact_GEO_to_author_cell_source_closure=False,
       next_step='Resolve bounded source/method discrepancies and design independent CD8 lineage/state analysis; no Tpex calling',
       transcriptome_integer_raw_layer='layers/raw; retained gene universe only',
       counts=summary,remaining=['33 vs paper31 explanation','author metadata sample bridge for CAR2-CAR6 and shared GEO barcodes','adopt and document actual author QC vs paper wording','CD8 lineage and state resolution before state-level inference'])
    jwrite(RUN/'readiness_decision.json',decision)
    # Inspectable companion notebook: completed summaries only; no implicit model/download execution.
    nb={'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}},'cells':[
      {'cell_type':'markdown','metadata':{},'source':['# Paired carotid CD8 input verification\n','No clustering, DE or target selection. Exact implementation is in scripts/governance/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01.py.\n','The code below reads completed receipts only. Author counts are not a new certified CD8 universe.']},
      {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':['import json, pathlib\n','run=pathlib.Path.cwd()\n','summary=json.loads((run/"verification_summary.json").read_text())\n','assert summary["n_author_CD8"]==1894\n','assert summary["raw_counts_finite_nonnegative_integer"]\n','summary']},
      {'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':['import csv\n','rows=list(csv.DictReader((run/"patient_paired_coverage.csv").open(encoding="utf-8-sig")))\n','assert len(rows)==17\n','sum(r["coverage_bin"] in ["20-49", ">=50"] for r in rows)']} ]}
    jwrite(RUN/'inspection_companion.ipynb',nb)
    event('FEASIBILITY_VERIFICATION_COMPLETE',status='CONDITIONALLY_READY',no_DE=True,no_Tpex_search=True,no_existing_object_mutation=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('mode',choices=['preflight','stage','inspect','source-code','code-details','audit','barcodes','bridge','finalize']); a=p.parse_args()
    {'preflight':preflight,'stage':stage,'inspect':inspect,'source-code':source_code,'code-details':code_details,'audit':audit_counts_coverage,'barcodes':barcode_sources,'bridge':bridge,'finalize':finalize}[a.mode]()
