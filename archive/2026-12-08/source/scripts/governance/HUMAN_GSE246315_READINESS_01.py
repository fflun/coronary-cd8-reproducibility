"""Bounded metadata/input readiness only. No classifiers, scores, DE or validation tests."""
from pathlib import Path
import csv, json, hashlib, datetime as dt, urllib.request, urllib.error, time, sys, gzip, re, collections, zlib
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01'
OLD = 'HUMAN-ARTERY-SINGLECELL-DATASET-INVENTORY-ROLE-AUDIT-01'
WORK = ROOT/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1'
CACHE = ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1'
SOURCE = WORK/'sources'
TABLE = ROOT/'results/tables'
LOG = ROOT/'logs'/f'{TASK}.log'
for p in [WORK,SOURCE]: p.mkdir(parents=True,exist_ok=True)

def now(): return dt.datetime.now(dt.timezone.utc).isoformat()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def out(name, data, fields=None):
    p=TABLE/f'{TASK}_{name}_v1.csv'
    if fields is None: fields=list(dict.fromkeys(k for r in data for k in r))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(data)
    return p
def log(s):
    with LOG.open('a',encoding='utf-8') as f:f.write(f'{now()} {s}\n')
    print(s,flush=True)
def fetch(url,name,cap=12_000_000):
    p=SOURCE/name
    if p.exists(): return p
    # One attempt per invocation. Failures logged, never silently retried through alternate URL.
    rec=dict(started=now(),url=url,file=name)
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'Research-readiness-audit/1.0'})
        with urllib.request.urlopen(req,timeout=40) as r:
            rec.update(status=r.status,content_type=r.headers.get('Content-Type'),declared_bytes=r.headers.get('Content-Length'))
            if int(r.headers.get('Content-Length',0))>cap: raise ValueError('BOUNDED_SIZE_LIMIT')
            b=r.read(cap+1)
            if len(b)>cap: raise ValueError('BOUNDED_SIZE_LIMIT')
        p.write_bytes(b);rec.update(bytes=len(b),sha256=sha(p),result='OK')
    except Exception as e:
        rec.update(result='FAILED',error=f'{type(e).__name__}: {e}');p=None
    rec['ended']=now()
    with (WORK/'source_requests.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(rec,ensure_ascii=False)+'\n')
    log(f"SOURCE {name} {rec['result']} {rec.get('bytes',rec.get('error'))}")
    return p

def init():
    checks=[]
    for r in rows(TABLE/f'{OLD}_output_manifest_v1.csv'):
        p=ROOT/r['path']; ok=p.exists() and p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']
        checks.append(dict(check='inventory_artifact',path=r['path'],result='PASS' if ok else 'FAIL',observed_bytes=p.stat().st_size if p.exists() else 'NA',sha256=sha(p) if p.exists() else 'NA'))
    for suff,n,key in [('master_inventory',50,'dataset_id'),('roles',50,'dataset_id')]:
        rr=rows(TABLE/f'{OLD}_{suff}_v1.csv')
        checks.append(dict(check=suff+'_row_count',result='PASS' if len(rr)==n else 'FAIL',observed_rows=len(rr),fields=';'.join(rr[0])))
    task=ROOT/'reports/tasks'/f'{TASK}_executor_task_v1.md'
    checks.append(dict(check='next_taskbook_hash',result='PASS' if sha(task)=='08093ce2da12f7de5796b39e26198f070f2cd6b45683f05a2cc9ddb068f9cbe0' else 'FAIL',path=str(task.relative_to(ROOT)),sha256=sha(task)))
    out('inventory_acceptance_checks',checks)
    if any(x['result']=='FAIL' for x in checks): raise RuntimeError('INVENTORY_INTEGRITY_CONFLICT')
    protected=[]
    old=rows(TABLE/f'{OLD}_protected_input_integrity_v1.csv')
    for r in old:
        k=next((k for k in ['path','relative_path','file'] if k in r),None)
        if k:
            p=ROOT/r[k]
            if p.is_file():protected.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
    for p in [ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',task,TABLE/f'{OLD}_output_manifest_v1.csv',ROOT/'reports/tasks/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_method_lock_v1.md',TABLE/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv']:
        protected.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)))
    dest=WORK/'protected_inputs_before.json'
    if dest.exists(): raise RuntimeError('INIT_ALREADY_COMPLETE')
    dest.write_text(json.dumps(protected,ensure_ascii=False,indent=2),encoding='utf-8')
    (WORK/'PROJECT_CURRENT.before.md').write_bytes((ROOT/'PROJECT_CURRENT.md').read_bytes())
    log(f'INVENTORY_ACCEPTANCE {len(checks)} PASS. READINESS_METADATA_STAGE_START. No RNA matrix read; no scores/validation.')

def metadata():
    fetch('https://zenodo.org/api/records/12734792','zenodo_12734792.json')
    fetch('https://api.github.com/orgs/giannarelli-lab/repos?per_page=100','github_repositories.json')
    fetch('https://static-content.springer-cdn.com/esm/art%3A10.1038%2Fs44161-024-00563-4/MediaObjects/44161_2024_563_MOESM3_ESM.xlsx','supplementary_tables_1_12.xlsx')
    fetch('https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1032559&result=read_run&fields=study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,experiment_accession,run_accession,sample_title,experiment_title,library_name,library_strategy,library_source,library_selection,instrument_model&format=tsv','ENA_PRJNA1032559_runs.tsv')

def authors():
    from concurrent.futures import ThreadPoolExecutor
    tree=json.loads((SOURCE/'github_checkpoint_tree.json').read_text())
    base='https://raw.githubusercontent.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors/'+tree['sha']+'/'
    names=['README.md','Human_carotid_plaque_scRNAseq/R_scripts/Annotations.csv','Human_carotid_plaque_scRNAseq/R_scripts/metadata_updated_02092023.csv','Human_carotid_plaque_scRNAseq/R_scripts/samples.csv','Human_carotid_plaque_scRNAseq/R_scripts/create_seurat.R','Human_carotid_plaque_scRNAseq/R_scripts/filter_process.Rmd','Human_carotid_plaque_scRNAseq/R_scripts/annotate_integrate.R','Human_carotid_plaque_scRNAseq/R_scripts/Subset_major_celltypes.R']
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda n:fetch(base+n,'author_'+n.split('/')[-1]),names))
    fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246315/suppl/filelist.txt','geo246315_filelist.txt')

def features_barcodes():
    """Small per-sample dictionaries. No matrix payload or expression values."""
    from concurrent.futures import ThreadPoolExecutor
    geo=json.loads((CACHE/'parsed_geo_metadata.json').read_text(encoding='utf-8'))['GSE246315']
    jobs=[]
    for s in geo['samples']:
        for k,vs in s.items():
            if k.startswith('supplementary_file'):
                for u in vs:
                    if u.endswith(('features.tsv.gz','barcodes.tsv.gz')):
                        jobs.append((u.replace('ftp://','https://'),u.rsplit('/',1)[-1]))
    assert len(jobs)==24
    with ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(lambda z:fetch(z[0],z[1],2_000_000),jobs))

def phase_a():
    geo=json.loads((CACHE/'parsed_geo_metadata.json').read_text(encoding='utf-8'))
    ann=rows(SOURCE/'author_Annotations.csv'); conditions={r['sample']:r['conditions'] for r in rows(SOURCE/'author_metadata_updated_02092023.csv')}
    assert len(ann)==69442 and len({(r['sample'],r['barcode']) for r in ann})==69442
    author_units=sorted({r['sample'] for r in ann}); new=[x for x in author_units if x.startswith('GSM8393')]
    assert len(author_units)==22 and len(new)==12
    runs=[]
    for p in sorted(SOURCE.glob('ENA_*_runs.tsv')):
        with p.open(encoding='utf-8') as f:runs.extend(csv.DictReader(f,delimiter='\t'))
    mapping=[]; independence=[]; coverage=[]; fine=[]; inputs=[]; refs=[]; barcode_qc=[]
    source_samples=[('GSE246315',s) for s in geo['GSE246315']['samples']]+[('GSE224273',s) for s in geo['GSE224273']['samples']]+[('GSE235436',s) for s in geo['GSE235436']['samples']]
    prior={g:set() for g in geo if g not in ['GSE246315','GSE246318']}
    for g in prior:
        for s in geo[g]['samples']:
            prior[g].update(s.get('gsm',[])); prior[g].update(re.findall(r'(?:SAMN|SRX)\d+',' '.join(s.get('relation',[]))))
    registry_overlap=[]
    for group,s in source_samples:
        gsm=s['gsm'][0]; matches=[u for u in author_units if u.startswith(gsm)]
        unit=matches[0] if matches else ('GSM7018581_Sample3' if gsm=='GSM7018582' else ('GSM7018585_Sample6' if gsm in ['GSM7018586','GSM7018587'] else 'UNKNOWN'))
        rel=' '.join(s.get('relation',[])); bio=next(iter(re.findall(r'SAMN\d+',rel)),'NA');srx=next(iter(re.findall(r'SRX\d+',rel)),'NA')
        selected_runs=[r for r in runs if r['experiment_accession']==srx]
        if not selected_runs:selected_runs=[{'run_accession':'NA','secondary_study_accession':'NA'}]
        role='NEW_INDEPENDENT_STUDY_UNIT' if group=='GSE246315' else ('REUSED_GEX_NOT_EXTERNAL' if gsm not in ['GSM7018586','GSM7018587'] else 'REUSED_OTHER_MODALITY_NOT_GEX')
        mode='ADT' if gsm=='GSM7018586' else 'HTO' if gsm=='GSM7018587' else 'scRNA_GEX'
        for r in selected_runs:
            mapping.append(dict(parent_series='GSE246318' if group=='GSE246315' else 'GSE235437' if group=='GSE235436' else 'NA',gse=group,gsm=gsm,source_title=s['title'][0],biosample=bio,srx=srx,srp=r['secondary_study_accession'],srr=r['run_accession'],patient_unit=unit,condition_author=conditions.get(unit,'NA'),modality=mode,scope_role=role,technical_unit=srx,pooling='No pooling described; separately processed' if group=='GSE246315' else 'NA',patient_evidence='paper22 patients + author22 units; no private-ID access',source='GEO SOFT; ENA; pinned author metadata/annotations'))
        independence.append(dict(gse=group,gsm=gsm,patient_unit=unit,role=role,repeated_unit=(gsm=='GSM7018582' or mode!='scRNA_GEX'),note='Sample3/3A same patient explicitly stated by author code; literal code key differs from GSM in sample list' if gsm=='GSM7018582' else 'new paper specimen; no known accession reuse' if group=='GSE246315' else 'historical reuse; never count as new validation',clinical_bridge='author diabetes category only; symptom and prediabetes individual status NA'))
        if group=='GSE246315':
            tokens={gsm,bio,srx}
            for g,keys in prior.items():
                hit=sorted(tokens&keys)
                if hit:registry_overlap.append(dict(new_gsm=gsm,other_gse=g,shared_keys=';'.join(hit)))
    for r in mapping:
        r.update(paper_PMID='39613875',paper_DOI='10.1038/s44161-024-00563-4',origin_linked_PMIDs=';'.join(geo[r['gse']]['series'].get('pubmed_id',[])),GEO_source_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+r['gsm'])
    out('paper_series_patient_sample_run_map',mapping);out('new_reused_independence',independence)
    out('registry_accession_overlap',registry_overlap,['new_gsm','other_gse','shared_keys'])
    for unit in new:
        gsm=unit.split('_')[0]; aa=[r for r in ann if r['sample']==unit]; c=collections.Counter(r['annotation_major'] for r in aa)
        bp=next(SOURCE.glob(gsm+'*barcodes.tsv.gz')); bc=gzip.open(bp,'rt').read().splitlines(); fp=next(SOURCE.glob(gsm+'*features.tsv.gz'))
        feat=[l.rstrip('\n').split('\t') for l in gzip.open(fp,'rt')]
        lost={r['barcode'] for r in aa}-set(bc)
        assert not lost and len(bc)==len(set(bc))
        barcode_qc.append(dict(patient_unit=unit,gsm=gsm,published_matrix_barcodes=len(bc),author_annotation_cells=len(aa),mapped_author_cells=len(aa)-len(lost),lost=len(lost),barcode_duplicate=0,key='GSM + exact 10x barcode; no fuzzy match',result='PASS'))
        cd8=[r for r in aa if r['annotation_major']=='CD8 T cell']; ff=collections.Counter(r['annotation_fine'] for r in cd8)
        nmait=ff['KLRB1+ MAIT CD8 T cell']
        coverage.append(dict(patient_unit=unit,gsm=gsm,n_matrix_barcodes=len(bc),n_author_postQC_cells=len(aa),n_author_T_including_GD=sum(c[k] for k in ['CD8 T cell','CD4 T cell','Other T cell','DP T cell','GD']),n_author_CD8=len(cd8),n_author_MAIT_CD8=nmait,n_author_CD8_nonMAIT_proxy=len(cd8)-nmait,n_project_core_CD8='NA',n_project_C1='NA',n_project_AB_candidate='NA',condition_author=conditions[unit],core_mapping_reason='No frozen transferable classifier; author CD8 not project core',raw_counts_pseudobulk='Public UMI matrix listed; numerical completeness pending full future read'))
        for lab in sorted({r['annotation_fine'] for r in ann if r['annotation_major']=='CD8 T cell'}):
            fine.append(dict(patient_unit=unit,gsm=gsm,author_state=lab,n=ff[lab],project_frozen_state='NA',state_semantics='author label only; not GSE253903 C0-C6'))
        s=next(s for s in geo['GSE246315']['samples'] if s['gsm'][0]==gsm)
        for k,vals in s.items():
            if k.startswith('supplementary_file'):
                for url in vals:
                    name=url.rsplit('/',1)[-1]; p=SOURCE/name
                    inputs.append(dict(gsm=gsm,kind='features' if 'features' in name else 'barcodes' if 'barcodes' in name else 'matrix',url=url.replace('ftp://','https://'),name=name,local_full_file=p.exists(),local_bytes=p.stat().st_size if p.exists() else 'NA',local_sha256=sha(p) if p.exists() else 'NA',annotation_url='author_Annotations.csv pinned GitHub',full_numeric_count_validation='NOT_EXECUTED',modality='10x 3prime v3 scRNA CD45-enriched',n_features_dictionary=len(feat),source_scope='GSE246315 only'))
        for lab in ['ALL_AUTHOR_CD8']+sorted(ff):
            refs.append(dict(patient_unit=unit,state=lab,n_author_cells=len(cd8) if lab=='ALL_AUTHOR_CD8' else ff[lab],candidate_n='NA',same_patient_same_state_noncandidate_n='NA',candidate_depth_range='NA',reference_depth_range='NA',candidate_nFeature_range='NA',reference_nFeature_range='NA',paired_candidate_pseudobulk_ready=False,reason='Frozen A/B is GSM-relative and C1 has no frozen external classifier; no new calls allowed',potential_author_state_aggregate='YES_INPUT_ONLY_NOT_CANDIDATE_PAIR',composition_confounder='CD45 selection; author RNA gate/dropout and mixed-state differences'))
    out('patient_CD8_state_coverage',coverage);out('author_CD8_substate_coverage',fine);out('barcode_closure',barcode_qc);out('input_availability',inputs);out('patient_candidate_reference_readiness',refs)
    # Preserve feature-level Ensembl identifiers; do not auto-collapse alias-only matches.
    feats=[l.rstrip('\n').split('\t') for l in gzip.open(next(SOURCE.glob('*features.tsv.gz')),'rt')]
    byid={r[0]:r for r in feats}; bysym=collections.defaultdict(list)
    for f in feats:bysym[f[1]].append(f[0])
    effects=rows(TABLE/'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv')
    bgenes=rows(TABLE/'HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_gene_standardization_baseline.csv')
    programs={'memory_progenitor_associated':'TCF7 LEF1 CCR7 SELL IL7R LTB MAL BCL2','effector_memory':'GZMK CCL5 NKG7 GZMH','cytotoxic':'PRF1 GZMB FGFBP2 GNLY','exhaustion_associated':'PDCD1 TIGIT TOX ENTPD1 LAG3 HAVCR2','cycling':'MKI67 TOP2A STMN1'}
    genes=[]
    for program,syms in programs.items():
        for sym in syms.split(): genes.append(dict(family='definition_25',program=program,source_feature_id='NA',source_symbol=sym,target_feature_ids=';'.join(bysym.get(sym,[])),target_symbol=sym if sym in bysym else 'NA',mapping_status='EXACT_UNIQUE_SYMBOL' if len(bysym.get(sym,[]))==1 else 'AMBIGUOUS_OR_ABSENT',feature_present=sym in bysym,nonzero_all_cells='NA',nonzero_author_CD8='NA',frozen_effect_direction='NOT_APPLICABLE'))
    for fam,pred in [('tested_853',lambda r:r['primary_family']=='TRUE'),('reported_19',lambda r:r['report_flag']=='TRUE')]:
        for r in filter(pred,effects):
            f=byid.get(r['feature_id']); symhits=bysym.get(r['submitted_symbol'],[])
            genes.append(dict(family=fam,program='NA',source_feature_id=r['feature_id'],source_symbol=r['submitted_symbol'],target_feature_ids=f[0] if f else ';'.join(symhits),target_symbol=f[1] if f else r['submitted_symbol'] if symhits else 'NA',mapping_status=('EXACT_ID_SYMBOL_CONCORDANT' if f[1]==r['submitted_symbol'] else 'EXACT_ID_SYMBOL_DIFFERENT') if f else 'SYMBOL_ONLY_ID_CONFLICT_NOT_AUTOMERGED' if symhits else 'ABSENT',feature_present=bool(f),nonzero_all_cells='NA',nonzero_author_CD8='NA',frozen_effect_direction=('UP' if float(r['logFC'])>0 else 'DOWN') if fam=='reported_19' else 'NOT_INSPECTED_FOR_SELECTION'))
    out('gene_coverage',genes)
    out('duplicate_gene_symbols',[dict(symbol=k,n_ids=len(v),ids=';'.join(v),handling='Ensembl IDs remain separate; no silent sum or first-row choice') for k,v in bysym.items() if len(v)>1])
    desc=dict(created=now(),stage='METADATA_INPUT_PRECOUNTS',author_commit=json.loads((SOURCE/'github_checkpoint_tree.json').read_text())['sha'],independent_new_units=12,old_units=10,old_GEX_libraries=11,new_GEX_libraries=12,new_run_count=sum(r['study_accession']=='PRJNA1032559' for r in runs),new_author_cells=sum(r['n_author_postQC_cells'] for r in coverage),new_author_CD8=sum(r['n_author_CD8'] for r in coverage),new_author_CD8_nonMAIT_proxy=sum(r['n_author_CD8_nonMAIT_proxy'] for r in coverage),gene_exact_id_853=sum(r['feature_present'] for r in genes if r['family']=='tested_853'),gene_exact_19=sum(r['feature_present'] for r in genes if r['family']=='reported_19'),rules_transfer='NO_FROZEN_AB_OR_C1_CLASSIFIER',formal_validation_executed=False)
    (WORK/'phase_A_readiness_summary.json').write_text(json.dumps(desc,indent=2),encoding='utf-8');log(json.dumps(desc))

def matrix_headers():
    """Only a 16-KiB compressed prefix per matrix, to verify format/dimensions.
    Not a full-file checksum, numeric validation or expression-detection analysis.
    """
    from concurrent.futures import ThreadPoolExecutor
    inv=rows(TABLE/f'{TASK}_input_availability_v1.csv')
    def probe(r):
        p=SOURCE/(r['name']+'.prefix16384');rec=dict(started=now(),url=r['url'],file=p.name,request='Range bytes=0-16383',scope='MATRIX_HEADER_ONLY')
        if not p.exists():
            try:
                with urllib.request.urlopen(urllib.request.Request(r['url'],headers={'User-Agent':'Research-readiness-audit/1.0','Range':'bytes=0-16383'}),timeout=40) as h:
                    rec.update(status=h.status,content_range=h.headers.get('Content-Range'),declared_bytes=h.headers.get('Content-Length'))
                    b=h.read(16384)
                p.write_bytes(b);rec.update(result='OK_PARTIAL_ONLY',bytes=len(b),sha256=sha(p))
            except Exception as e:rec.update(result='FAILED',error=f'{type(e).__name__}: {e}')
            rec['ended']=now()
            with (WORK/'source_requests.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(rec)+'\n')
        if not p.exists(): return dict(gsm=r['gsm'],status='UNAVAILABLE',error=rec.get('error'))
        data=zlib.decompressobj(16+zlib.MAX_WBITS).decompress(p.read_bytes()).decode('ascii',errors='strict')
        lines=data.splitlines();dims=next(l for l in lines[1:] if not l.startswith('%')).split();nf,nb,nnz=map(int,dims)
        bc=next(SOURCE.glob(r['gsm']+'*barcodes.tsv.gz'));ft=next(SOURCE.glob(r['gsm']+'*features.tsv.gz'))
        nbc=sum(1 for _ in gzip.open(bc,'rt'));nft=sum(1 for _ in gzip.open(ft,'rt'))
        return dict(gsm=r['gsm'],status='HEADER_FORMAT_DIMENSIONS_VERIFIED',matrix_market=lines[0],n_features=nf,n_barcodes=nb,n_nonzero_declared=nnz,feature_barcode_dimension_match=(nf==nft and nb==nbc),integer_declared=' integer ' in lines[0],full_payload_downloaded=False,full_numeric_integrity='NOT_EVALUATED',gene_nonzero_coverage='NOT_EVALUATED',prefix_bytes=p.stat().st_size,prefix_sha256=sha(p))
    with ThreadPoolExecutor(max_workers=2) as ex:rr=list(ex.map(probe,[r for r in inv if r['kind']=='matrix']))
    out('matrix_header_audit',rr);log(f'MATRIX_HEADER_AUDIT {len(rr)} prefixes; no full matrices downloaded.')

if __name__=='__main__':
    {'init':init,'metadata':metadata,'authors':authors,'features_barcodes':features_barcodes,'phase_a':phase_a,'matrix_headers':matrix_headers}[sys.argv[1]]()
