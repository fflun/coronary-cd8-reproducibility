"""Metadata/documents only. Never access expression matrices or run statistics."""
from pathlib import Path
import sys, json, hashlib, urllib.request, datetime, shutil, re, gzip, csv, io
from collections import Counter, defaultdict

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE260657_HLADRB1_CONTEXT_READINESS_01_v1'
SRC=OUT/'sources'
SRC.mkdir(parents=True,exist_ok=True)
def digest(p):
    return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()}
def log(x):
    with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(x,ensure_ascii=False)+'\n')
def stamp(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
if sys.argv[1]=='prepare':
    protected=['STATUS.md','reports/tasks/HUMAN-HLADRB1-CLINICAL-STATE-GAP-VALIDATION-01_design_v1.md','reports/HUMAN-HLADRB1-CLINICAL-STATE-GAP-VALIDATION-01_alternatives_v1.md','reports/HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01_manuscript_v4g.md','results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE260657_metadata.txt']
    p=OUT/'protected_before.json'; assert not p.exists()
    p.write_text(json.dumps([digest(ROOT/x) for x in protected],indent=2),encoding='utf-8')
    shutil.copy2(ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md')
    log({'event':'prepare','time':stamp(),'scope':'metadata and documents only'})
elif sys.argv[1]=='fetch':
    url,name=sys.argv[2:4]; dest=SRC/name
    assert not dest.exists(), 'Do not repeat successful retrieval'
    assert not any(s in url.lower() for s in ['raw.tar','.rds','.h5ad','matrix','counts.txt']), 'Expression prohibited'
    start=stamp()
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'Research metadata review'})
        with urllib.request.urlopen(req,timeout=40) as r:
            data=r.read(15_000_001); assert len(data)<=15_000_000,'Metadata cap exceeded'
            if b'recaptcha' in data.lower() or b'checking your browser' in data.lower(): raise ValueError('ACCESS_CHALLENGE_STOP')
            dest.write_bytes(data)
            log({'event':'fetch','start':start,'end':stamp(),'url':url,'status':r.status,'content_type':r.headers.get('Content-Type'),'artifact':digest(dest)})
        print(name,len(data))
    except Exception as e:
        log({'event':'fetch_error','start':start,'end':stamp(),'url':url,'error':str(e),'retry_not_automatic':True})
        raise
elif sys.argv[1]=='pdftext':
    from pypdf import PdfReader
    p=SRC/sys.argv[2]; dst=p.with_suffix('.txt'); assert not dst.exists()
    rr=PdfReader(p); text='\n'.join(f'\nPAGE {i+1}\n'+(pg.extract_text() or '') for i,pg in enumerate(rr.pages))
    dst.write_text(text,encoding='utf-8'); print(len(rr.pages),digest(dst)); log({'event':'pdf_extract','time':stamp(),'artifact':digest(dst)})
elif sys.argv[1]=='audit':
    # Parse literal metadata vectors without executing R code or accessing matrices.
    code=(SRC/'author_Carotid-seurat-object.R').read_text(encoding='utf-8')
    vectors={}
    for key in ('plate','gender','biopsy','symptom'):
        line=next(x for x in code.splitlines() if x.startswith(key+'_set <-'))
        vectors[key]=re.findall(r'rep\("([^\"]+)",\s*384\)',line)
        assert len(vectors[key])==32,(key,len(vectors[key]))
    plate_map={p:{key:vectors[key][i] for key in vectors} for i,p in enumerate(vectors['plate'])}
    assert len(plate_map)==32
    soft=(ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE260657_metadata.txt').read_text(encoding='utf-8-sig')
    gsm={}
    for block in soft.split('^SAMPLE = ')[1:]:
        k=block.splitlines()[0].strip()
        title=re.search(r'!Sample_title = (.*)',block).group(1)
        status=re.search(r'subject status: (.*)',block).group(1)
        gsm[k]={'gsm':k,'geo_title':title,'geo_status':status,'genome_text_conflict':'Assembly: GRCm38' in block}
    raw=gzip.decompress((SRC/'raw_filename_SRR.txt.gz').read_bytes()).decode('utf-8-sig')
    raw=raw[raw.index('Run\t'):]
    rr=list(csv.DictReader(io.StringIO(raw),delimiter='\t'))
    assert len(rr)==7690 and len({r['Run'] for r in rr})==7690
    by_gsm=defaultdict(list); unresolved=[]; well_keys=[]
    for r in rr:
        g=re.match(r'(GSM\d+)_',r['RunName']).group(1)
        m=re.fullmatch(r'Plate_(.+)_([A-P]\d{2})\.fastq\.gz',r['FileList'])
        assert m,r
        plate,well=m.groups()
        if plate not in plate_map:
            unresolved.append({'gsm':g,'plate':plate,'well':well})
            well_keys.append((plate,well)); continue
        by_gsm[g].append({'plate':plate,'well':well,**plate_map[plate]})
        well_keys.append((plate,well))
    # Source code calls plate 101snew; public filenames call it 101s.
    # Do not assert alias equivalence. Both public plate blocks share one GSM,
    # which has a separately exact-mapped 100s block anchoring patient identity.
    assert {r['plate'] for r in unresolved}=={'101s'}
    for r in unresolved:
        anchors=[x for x in by_gsm[r['gsm']] if x['plate'] in plate_map]
        assert {x['plate'] for x in anchors}=={'100s'}
        assert {x['biopsy'] for x in anchors}=={'CAR19-18'}
        a=anchors[0]
        by_gsm[r['gsm']].append({**r,**{k:a[k] for k in ('biopsy','symptom','gender')},'plate_route':'same_GSM_anchor_not_asserted_plate_alias'})
    assert len(set(well_keys))==len(rr), 'Technical repeats must not count as cells'
    patients=[]
    for g,d in gsm.items():
        rec=by_gsm[g]; b={r['biopsy'] for r in rec}; s={r['symptom'] for r in rec}; sex={r['gender'] for r in rec}
        assert len(b)==len(s)==len(sex)==1
        sy=next(iter(s)); assert (sy=='Sy')==(d['geo_status']=='Symptomatic patient')
        patients.append({**d,'patient_biopsy':next(iter(b)),'sex_author':next(iter(sex)),
            'symptom_code_author':sy,'plates':sorted({r['plate'] for r in rec}),
            'n_unique_sequenced_wells':len(rec),'n_author_T':None,'n_author_CD8':None,
            'n_memory_related_CD8':None,'n_strong_cytotoxic_CD8':None,
            'coverage_reason':'No accessible cell-level author label export; not zero',
            'sample_patient_bridge':'GEO RunName -> FileList plate -> author literal biopsy vector',
            'plate_version_note':'101s versus 101snew unresolved; patient anchored by same-GSM exact 100s' if any(r['plate']=='101s' for r in rec) else None})
    assert len(patients)==len({r['patient_biopsy'] for r in patients})==15
    assert Counter(r['symptom_code_author'] for r in patients)=={'Sy':8,'AS':7}
    assert Counter(r['sex_author'] for r in patients)=={'male':8,'female':7}
    labels=re.search(r'new.cluster.ids <- c\(([^\n]+)\)',code).group(1)
    labels=re.findall(r'"([^\"]+)"',labels)
    assert 'Tcell' in labels and not any('CD8' in x for x in labels)
    result={'patients':patients,'total_sequenced_wells':7690,'unique_run_count':7690,
        'n_code_plates':32,'n_public_plates':len({p for r in patients for p in r['plates']}),
        'author_cluster_labels':labels,'author_repo_commit':'1f47f21f7c7b54eb5d8deb6058e57fc7adc144c7',
        'new_expression_read':False,'statistics_run':False,'status':'NOT_READY_CELL_LABEL_AND_CD8_STATE_COVERAGE_MISSING'}
    dest=OUT/'patient_source_coverage.json'; assert not dest.exists()
    dest.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    log({'event':'metadata_audit','time':stamp(),'patients':15,'well_rows':7690,'exact_unique_wells':True,'expression_read':False})
    log({'event':'metadata_parser_note','time':stamp(),'prior_assertions':['101s absent from code literal plate vector','anchor list mutated during first repair iteration'],'resolution':'patient joined through fixed exact 100s anchor in same GSM; 101s/101snew version difference preserved, not silently aliased; no expression or scientific labels altered'})
    print(json.dumps(result,ensure_ascii=False,indent=2))
elif sys.argv[1]=='finalize':
    before=json.loads((OUT/'protected_before.json').read_text())
    after=[{**digest(ROOT/r['path']),'unchanged':digest(ROOT/r['path'])==r} for r in before]
    assert all(r['unchanged'] for r in after)
    (OUT/'protected_after.json').write_text(json.dumps(after,indent=2),encoding='utf-8')
    log({'event':'complete','time':stamp(),'protected_unchanged':len(after),'status':'METADATA_REVIEW_COMPLETE_NOT_READY_FOR_SYMPTOM_STATE_GAP'})
    paths=sorted(p for p in OUT.rglob('*') if p.is_file())+[Path(__file__).resolve(),ROOT/'reports/HUMAN-GSE260657-HLADRB1-CONTEXT-READINESS-01_completion_v1.md',ROOT/'PROJECT_CURRENT.md']
    manifest=OUT/'output_manifest.json'; assert not manifest.exists()
    manifest.write_text(json.dumps([digest(p) for p in paths],indent=2),encoding='utf-8')
    print('Protected',len(after),'Manifest',len(paths))
