"""Read-only annotation provenance audit. Never reads or downloads expression matrices.

Python standard library only; author code is treated as text and never executed.
Downloads are explicit small-source allowlists. A failed request is not retried here.
"""
import csv, datetime, gzip, hashlib, json, pathlib, re, sys, urllib.request
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_GSE224273_ANNOTATION_COVERAGE_REVIEW_01_v1'
SRC = OUT / 'sources'
SRC.mkdir(parents=True, exist_ok=True)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def fetch(url, name, cap=8_000_000):
    if re.search(r'matrix|\.rds(?:$|\?)|\.rda(?:$|\?)|\.ipynb|cohort_.*\.txt|gex_.*\.txt|adt_.*\.txt',url,re.I):
        raise ValueError('Expression-bearing or bundled notebook download forbidden')
    dest = SRC / name
    if dest.exists():
        return dest
    rec = dict(url=url, name=name, start=datetime.datetime.now(datetime.timezone.utc).isoformat(), command='urllib.request GET (no credentials)', timeout_seconds=40)
    try:
        req = urllib.request.Request(url, headers={'User-Agent': 'annotation-provenance-audit/1.0'})
        with urllib.request.urlopen(req, timeout=40) as resp:
            rec['http_status'] = resp.status
            data = resp.read(cap + 1)
            if len(data) > cap:
                raise ValueError('Explicit small-source size cap exceeded')
        dest.write_bytes(data)
        rec.update(exit_code=0, bytes=len(data), sha256=sha(dest))
    except Exception as e:
        rec.update(exit_code=1, phase='HTTP transport or size guard', error=repr(e))
        (OUT/(name+'.stderr.txt')).write_text(repr(e),encoding='utf-8')
        raise
    finally:
        rec['end'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with (OUT / 'access_log.jsonl').open('a', encoding='utf-8') as f:
            f.write(json.dumps(rec, ensure_ascii=False) + '\n')
    return dest

def writecsv(name, rows):
    rows=list(rows)
    p=OUT / name
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

OLD = ROOT/'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources'
INV = ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources'
PROTECTED = [ROOT/x for x in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md',
    'reports/HUMAN-HLADRB1-SYMPTOM-RESERVE-READINESS-20261015.md',
    'reports/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_integrated_report_v1.md',
    'reports/tasks/HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01_executor_task_v1.md',
    'reports/tasks/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_executor_task_v1.md',
    'reports/tasks/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_executor_task_v1.md',
    'scripts/governance/gse309462_panel_coverage01.py','scripts/governance/gse309462_qc_entry01.py']]
PROTECTED += [OLD/x for x in ['author_Annotations.csv','author_samples.csv','author_annotate_integrate.R','author_filter_process.Rmd','author_Subset_major_celltypes.R','author_create_seurat.R','github_checkpoint_tree.json']]
PROTECTED += [INV/f'{x}_metadata.txt' for x in ['GSE224273','GSE246315','GSE309462']]

def savejson(name,data):
    (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')

def geokeys(path):
    text=path.read_text(encoding='utf-8')
    return {k:set(re.findall(pattern,text,re.M)) for k,pattern in dict(GSM=r'^\^SAMPLE = (GSM\d+)',BioSample=r'biosample/(SAMN\d+)',SRX=r'term=(SRX\d+)').items()}

def audit():
    sys.path.insert(0,str(OUT/'environment'))
    import pyarrow as pa, pyarrow.parquet as pq
    # A metadata-only synthetic round trip; no research expression is involved.
    sink=pa.BufferOutputStream();pq.write_table(pa.table({'sample':['S'],'annotation':['label']}),sink)
    assert pq.read_table(pa.BufferReader(sink.getvalue())).to_pylist()==[{'sample':'S','annotation':'label'}]
    savejson('environment_receipt.json',dict(python=sys.version,pyarrow=pa.__version__,location=str(pa.__file__),install='task-private, local wheel, --no-index --no-deps',wheel_sha256=sha(SRC/'pyarrow-19.0.1-cp312-cp312-win_amd64.whl'),synthetic_metadata_roundtrip='PASS',note='No scientific computation. Parquet engine was installed before first real metadata inspection.'))
    annotation=list(csv.DictReader((OLD/'author_Annotations.csv').open(encoding='utf-8')))
    assert list(annotation[0])==['sample','barcode','annotation_fine','annotation_major']
    assert len({(r['sample'],r['barcode']) for r in annotation})==len(annotation)
    samplenames=[f'GSM{7018579+i}_Sample{n}' for i,n in [(0,1),(1,2),(2,3),(4,4),(5,5),(6,6)]]
    ss={s:[r for r in annotation if r['sample']==s] for s in samplenames}
    bars={p.name.split('_')[0]:set(gzip.decompress(p.read_bytes()).decode().splitlines()) for p in SRC.glob('*_barcodes.tsv.gz')}
    coverage=[]; statecounts=[]; bridge=[]
    labels=sorted({r['annotation_fine'] for r in annotation if r['annotation_major']=='CD8 T cell'})
    for s,rows in ss.items():
        n=int(s[-1]); cd8=[r for r in rows if r['annotation_major']=='CD8 T cell']
        c=Counter(r['annotation_fine'] for r in cd8); mait=sum(v for k,v in c.items() if 'MAIT' in k)
        raw=bars[s.split('_')[0]]
        match=sum(r['barcode'] in raw for r in rows)
        rawcd8=sum(r['barcode'] in raw for r in cd8)
        coverage.append(dict(patient=f'Sample{n}',symptom='SYM' if n in [1,6] else 'ASYM',symptom_definition='ipsilateral stroke/TIA/amaurosis fugax within 6 months; ASYM no ischemic event within 6 months before surgery',GEX_GSM='GSM7018581+GSM7018582' if n==3 else s.split('_')[0],technical_libraries=2 if n==3 else 1,annotation_version='Barcia Duran et al 2024, commit 589687ff',author_export_total=len(rows),author_CD8_including_MAIT=len(cd8),author_MAIT_within_CD8=mait,author_nonMAIT_proxy=len(cd8)-mait,author_GZMK_EM=c['GZMK+ EM CD8 T cell'],author_CX3CR1_EMRA=c['CX3CR1+ EMRA CD8 T cell'],equivalent_MEMORY_ONLY='NA',equivalent_CYTOTOXIC_ONLY='NA',both_ge5='NA',both_ge3='NA',target_mapping_reason='No cellwise frozen core/state equivalence; author cluster labels do not encode positive and negative multi-marker logic',raw_GEO_own_library_matches=match,author_CD8_own_library_matches=rawcd8,original_Fernandez_patient_CD8='NA',original_CD8_to_export_intersection='NA',original_mapping_reason='No standalone cohort cellwise annotation table with patient and original CD8 labels obtained'))
        for lab in labels:
            statecounts.append(dict(version='2024_589687ff',patient=f'Sample{n}',annotation_major='CD8 T cell',annotation_fine=lab,n=c[lab],denominator='author_export_CD8_including_MAIT',denominator_n=len(cd8),target_equivalence='NA'))
        bridge.append(dict(patient=f'Sample{n}',author_key=s,GEO_GSM=s.split('_')[0],GEO_barcode_count=len(raw),author_annotation_rows=len(rows),exact_own_library_matches=match,unmatched_author_rows=len(rows)-match,matched_CD8=rawcd8,note='Compare known Sample3+3A union separately' if n==3 else 'No inferred correction or library reassignment'))
    writecsv('patient_coverage_v1.csv',coverage);writecsv('author_CD8_fine_label_counts_v1.csv',statecounts);writecsv('barcode_bridge_v1.csv',bridge)
    s1=ss[samplenames[0]];s1dict={r['barcode']:r for r in s1}
    writecsv('Sample1_published_barcode_to_later_export_v1.csv',[dict(GSM='GSM7018579',barcode=b,later_annotation_present=b in s1dict,later_major=s1dict[b]['annotation_major'] if b in s1dict else 'NA',later_fine=s1dict[b]['annotation_fine'] if b in s1dict else 'NA',original_Fernandez_CD8='NA',removal_reason='UNKNOWN') for b in sorted(bars['GSM7018579'])])
    writecsv('Sample1_later_label_counts_v1.csv',[dict(annotation_major=maj,annotation_fine=fine,n=n) for (maj,fine),n in sorted(Counter((r['annotation_major'],r['annotation_fine']) for r in s1).items())])
    s3=ss['GSM7018581_Sample3']; s3bridge=[]
    for r in s3:
        x=r['barcode'] in bars['GSM7018581'];y=r['barcode'] in bars['GSM7018582']
        s3bridge.append(dict(**r,in_GEO_Sample3=x,in_GEO_Sample3A=y,source_membership='3_only' if x and not y else '3A_only' if y and not x else 'both' if x and y else 'neither'))
    writecsv('Sample3_3A_exact_barcode_bridge_v1.csv',s3bridge)
    writecsv('Sample3_3A_membership_counts_v1.csv',[dict(source_membership=m,annotation_major=maj,n=n) for (m,maj),n in sorted(Counter((r['source_membership'],r['annotation_major']) for r in s3bridge).items())])
    # Original standalone parquet contains CITE-seq metadata only, no cohort patient key.
    schema=pq.read_schema(SRC/'fernandez_meta_cell.parquet')
    assert set(schema.names)=={'merged-umap-x','merged-umap-y','Tissue','Cell Type','__index_level_0__'}
    meta=pq.read_table(SRC/'fernandez_meta_cell.parquet',columns=['Tissue','Cell Type','__index_level_0__']).to_pylist()
    assert all(re.fullmatch('[ACGT]{16}',r['__index_level_0__']) for r in meta)
    writecsv('original_CITE_metadata_counts_v1.csv',[dict(Tissue=t,original_CITE_Cell_Type=c,n=n,patient_key='NA',cohort_annotation_bridge='NOT_AVAILABLE') for (t,c),n in sorted(Counter((r['Tissue'],r['Cell Type']) for r in meta).items())])
    metakeys={r['__index_level_0__']+'-1' for r in meta}
    savejson('original_metadata_scope.json',dict(rows=len(meta),schema=str(schema),sample_column_present=False,counts=dict(Counter(r['Tissue'] for r in meta)),CITE_CD8_total=sum(r['Cell Type']=='CD8__T_Cells' for r in meta),CITE_Plaque_CD8=sum(r['Tissue']=='Plaque' and r['Cell Type']=='CD8__T_Cells' for r in meta),GEO_Sample6_raw_barcode_overlap=len(metakeys & bars['GSM7018585']),later_Sample6_barcode_overlap=len(metakeys & {r['barcode'] for r in ss['GSM7018585_Sample6']}),barcode_representation='Verified original metadata 16bp; + literal -1 for comparison only within identified CITE source; no cross-patient matching'))
    # Only compare public accession sets. A disjoint set is not patient-genotype proof.
    base=geokeys(INV/'GSE224273_metadata.txt'); overlaps=[]
    assert len(base['GSM'])==9 and len(base['BioSample'])==9 and len(base['SRX'])==9
    for gse in ['GSE309462','GSE246315','GSE253902','GSE253903','GSE247238','GSE294291','GSE159677','GSE260657','GSE328800','GSE131778','GSE141164','GSE196943','GSE235436']:
        p=INV/f'{gse}_metadata.txt'
        if not p.exists():
            continue
        rhs=geokeys(p)
        overlaps.append(dict(comparison=gse,**{k+'_overlap':len(v & rhs[k]) for k,v in base.items()},**{k+'_available':len(v) for k,v in rhs.items()},published_reuse='Same 6 included in related 22-patient paper; new GSE246315 12-patient project entry excludes them' if gse=='GSE246315' else 'No direct accession overlap is not proof of no re-deposition',private_or_genotype_dedup='NOT_PERFORMED'))
    writecsv('public_accession_overlap_v1.csv',overlaps)
    # Versioned blob identities validate downloaded/read code against cached author trees.
    tree1=json.loads((SRC/'fernandez_tree.json').read_text())
    tree2=json.loads((OLD/'github_checkpoint_tree.json').read_text())
    filemap=[(SRC/'fernandez_meta_cell.parquet','data/meta_cell.parquet',tree1),(SRC/'fernandez_README.md','README.md',tree1),(SRC/'later_CD8_subcluster.R','Human_carotid_plaque_scRNAseq/R_scripts/subclustering/CD8_subcluster.R',tree2),(SRC/'later_CD4_subcluster.R','Human_carotid_plaque_scRNAseq/R_scripts/subclustering/CD4_subcluster.R',tree2),(SRC/'later_DNT_diagnostics.Rmd','Human_carotid_plaque_scRNAseq/R_scripts/DNT_clustering_diagnostics.Rmd',tree2),(OLD/'author_Annotations.csv','Human_carotid_plaque_scRNAseq/R_scripts/Annotations.csv',tree2)]
    versions=[]
    for p,upstream,tr in filemap:
        raw=p.read_bytes();gitsha=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
        expected=next(x['sha'] for x in tr['tree'] if x['path']==upstream)
        versions.append(dict(file=str(p.relative_to(ROOT)),upstream=upstream,commit=tr['sha'],git_blob_sha1=gitsha,expected_git_blob_sha1=expected,match=gitsha==expected,sha256=sha(p)))
    writecsv('version_and_blob_identity_v1.csv',versions)
    assert all(r['match'] for r in versions)
    summary=dict(task='HUMAN-GSE224273-ANNOTATION-COVERAGE-REVIEW-01',date='2026-10-15 Asia/Hong_Kong',status='COMPLETE / STOPPED',decision='CURRENT_NOT_WORTH_CONTINUING_FOR_THIS_ENDPOINT',author_labels_patients_with_any_CD8=dict(SYM=1,ASYM=4),patients_with_proven_equivalent_two_states=0,patient_coverage_meaning='0 confirmed evaluable; underlying counts all NA, not biological absence',sample1_major=dict(Counter(r['annotation_major'] for r in s1)),sample1_published_barcodes=289,sample1_exported=105,sample1_absent_from_export=184,sample1_CD8_exclusion='explicit source code, reason UNKNOWN',sample3_membership=dict(Counter(r['source_membership'] for r in s3bridge)),all_author_rows=len(annotation),old6_exported_rows=sum(len(v) for v in ss.values()),old6_CD8=sum(r['annotation_major']=='CD8 T cell' for v in ss.values() for r in v),no_expression_matrices_downloaded_or_read=True,no_author_analysis_run=True,no_HLA_endpoint_files_read=True,no_symptom_statistics=True,scientific_rules_unchanged=True)
    savejson('decision_and_checks_v1.json',summary)
    # Formal tables are copies under a task-specific prefix, never replace old tables.
    for name in ['patient_coverage_v1.csv','author_CD8_fine_label_counts_v1.csv','barcode_bridge_v1.csv','Sample3_3A_membership_counts_v1.csv','public_accession_overlap_v1.csv']:
        dest=ROOT/'results/tables'/('HUMAN-GSE224273-ANNOTATION-COVERAGE-REVIEW-01_'+name)
        dest.write_bytes((OUT/name).read_bytes())
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__ == '__main__':
    if sys.argv[1] == 'tree':
        repo='giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques'
        p=fetch(f'https://api.github.com/repos/{repo}/git/trees/master?recursive=1','fernandez_tree.json')
        tree=json.loads(p.read_text())
        print('TREE',tree['sha'],'truncated',tree.get('truncated'))
        for e in tree['tree']:
            print(e['path'],e.get('size',''),e['sha'])
    elif sys.argv[1] == 'fetch':
        print(fetch(sys.argv[2],sys.argv[3]))
    elif sys.argv[1] == 'dependency':
        d=json.loads((SRC/'pyarrow_19.0.1_pypi.json').read_text())
        wheel=next(x for x in d['urls'] if x['filename']=='pyarrow-19.0.1-cp312-cp312-win_amd64.whl')
        p=fetch(wheel['url'],wheel['filename'],50_000_000)
        assert sha(p)==wheel['digests']['sha256']
        print(p,sha(p),p.stat().st_size)
    elif sys.argv[1] == 'metadata':
        sys.path.insert(0,str(OUT/'environment'))
        import pyarrow.parquet as pq, pyarrow
        p=SRC/'fernandez_meta_cell.parquet'
        schema=pq.read_schema(p)
        print('PYARROW',pyarrow.__version__,'SCHEMA',schema)
        tab=pq.read_table(p)
        print('ROWS',tab.num_rows)
        rows=tab.to_pylist()
        print('FIRST',json.dumps(rows[:2],ensure_ascii=False))
        from collections import Counter
        for name in tab.column_names:
            c=Counter(str(r[name]) for r in rows)
            print(name,'unique',len(c),'values',c.most_common(20) if len(c)<100 else 'identifiers')
    elif sys.argv[1] == 'barcodes':
        text=(ROOT/'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/GSE224273_metadata.txt').read_text(encoding='utf-8')
        for block in text.split('^SAMPLE = ')[1:]:
            gsm=block.splitlines()[0].strip()
            if gsm in ['GSM7018586','GSM7018587']:
                continue
            url=next(x.split(' = ',1)[1] for x in block.splitlines() if 'Sample_supplementary_file' in x and '_barcodes.tsv.gz' in x)
            url=url.replace('ftp://','https://')
            p=fetch(url,url.rsplit('/',1)[1],1_000_000)
            lines=gzip.decompress(p.read_bytes()).decode().splitlines()
            assert all(re.fullmatch('[ACGT]{16}-[0-9]+',x) for x in lines)
            print(gsm,len(lines),len(set(lines)))
    elif sys.argv[1] == 'snapshot':
        savejson('protected_inputs_pre.json',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in PROTECTED])
    elif sys.argv[1] == 'audit':
        audit()
    elif sys.argv[1] == 'package':
        savejson('web_access_receipt.json',dict(date='2026-10-15 Asia/Hong_Kong',timestamp_precision='Tool did not return wall clock timestamps; sequence retained, no fabricated attempt times',attempts=[
            dict(sequence=1,url='https://pmc.ncbi.nlm.nih.gov/articles/PMC7318784/',result='browser verification page, no article from this route',retries=0),
            dict(sequence=2,url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE224273',result='browser verification page; cached official metadata reused',retries=0),
            dict(sequence=3,url='https://github.com/giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques',result='README and directory available'),
            dict(sequence=4,url='https://www.nature.com/articles/s41591-019-0590-4',result='500 in tool: redirected to idp.nature.com/authorize, inaccessible; no auth attempted',retries=0),
            dict(sequence=5,url='https://figshare.com/s/c00d88b1b25ef0c5c788',result='landing page available, privately shared item, 157.86 MB download not requested'),
            dict(sequence=6,url='https://europepmc.org/articles/PMC7318784',result='403 Forbidden',retries=0)],note='Separate public Europe PMC fullTextXML API succeeded. No challenge bypass or expression download. urllib attempts have exact UTC start/end in access_log.jsonl.'))
        savejson('supplementary_semantic_check.json',dict(http_request='Succeeded once',file='sources/fernandez_supplementary.zip',zip_members=[dict(name='nihms-1537678-f0008.gif',uncompressed_bytes=0)],requested_xlsx_present=False,status='SOURCE_NOT_DELIVERED',next_action='No further attempts in this task'))
        savejson('technical_log.json',dict(issues=[
            dict(issue='Parquet engine absent in global and bundled Python',fix='Verified PyPI pyarrow 19.0.1 wheel SHA256 and installed --target in task-private environment; dependency closure no external dependencies; import and metadata roundtrip passed',shared_environment_modified=False),
            dict(issue='Initial terminal GBK encoding failed while printing article Unicode',fix='Set PYTHONIOENCODING=utf-8; reused downloaded XML, no re-download'),
            dict(issue='Initial public accession extraction lacked MULTILINE flag',fix='Added re.M and asserted 9 GSM, 9 BioSample, 9 SRX for GSE224273 before recomputing only metadata intersection tables',scientific_method_changed=False)],resources=dict(processes=1,threads=1,remote_connections=0,scientific_expression_reads=0)))
        savejson('sources_receipt.json',{'schemaVersion':1,'items':[{'id':'annotation-review','title':'Sample1 annotation provenance and target coverage','queries':[{'id':'label-and-barcode-audit','source':{'label':'Fixed author code, cached annotation and public barcode lists','links':[{'label':'CD8 exclusion code','url':'https://github.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors/blob/589687ff3dd12cfc41e1039416be2522e17bd1e7/Human_carotid_plaque_scRNAseq/R_scripts/subclustering/CD8_subcluster.R'},{'label':'Fernandez article','url':'https://pmc.ncbi.nlm.nih.gov/articles/PMC7318784/'}],'files':[{'label':'patient_coverage_v1.csv'},{'label':'version_and_blob_identity_v1.csv'},{'label':'source_manifest_v1.csv'}],'caveats':['Sample1 exclusion reason and original cellwise CD8 fate UNKNOWN','All six equivalent target-state counts NA','Sample6 has zero exact current GEO barcode overlap; identity/version unresolved','2 symptomatic versus 4 asymptomatic nominal patients; no genotype deduplication'],'evidenceFlow':[{'kind':'validation','title':'Direct metadata checks','detail':'Author labels only, exact known-library barcode matching, fixed source git blob verification; no expression or clinical tests'}]}}]}]})
        # Inspectable companion containing the actual label counting code and its output.
        code="from pathlib import Path\nimport csv, collections, json\nroot = Path("+repr(str(ROOT))+ ")\nsource = root / 'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_Annotations.csv'\nrows = list(csv.DictReader(source.open(encoding='utf-8')))\nassert len({(r['sample'], r['barcode']) for r in rows}) == len(rows)\ncounts = {s: dict(collections.Counter(r['annotation_major'] for r in rows if r['sample'] == s)) for s in sorted({r['sample'] for r in rows if r['sample'].startswith('GSM7018')})}\nprint(json.dumps(counts, ensure_ascii=False, indent=2))\n"
        import contextlib, io
        buf=io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(code,'annotation-notebook','exec'),{})
        nb=dict(cells=[dict(cell_type='markdown',metadata={},source=['# GSE224273 label-count audit\n','Read-only labels; no expression matrices, classification or HLA endpoints.\n','Full barcode/source checks: scripts/audit/gse224273_annotation_review01.py (audit action).']),dict(cell_type='code',metadata={},source=code.splitlines(keepends=True),execution_count=1,outputs=[dict(output_type='stream',name='stdout',text=buf.getvalue().splitlines(keepends=True))])],metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}},nbformat=4,nbformat_minor=5)
        savejson('annotation_count_audit.ipynb',nb)
    elif sys.argv[1] == 'seal':
        before=json.loads((OUT/'protected_inputs_pre.json').read_text())
        checks=[dict(**r,unchanged=(ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256']) for r in before]
        savejson('protected_inputs_post_check.json',checks)
        assert all(r['unchanged'] for r in checks)
        records=[]
        for p in sorted(SRC.iterdir()):
            records.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),kind='dependency' if p.suffix=='.whl' or 'pypi' in p.name else 'new source'))
        for p in PROTECTED:
            records.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p),kind='reused input'))
        writecsv('source_manifest_v1.csv',records)
        outputs=[p for p in OUT.iterdir() if p.is_file() and p.name!='output_manifest_v1.json']
        outputs += [ROOT/'reports/HUMAN-GSE224273-ANNOTATION-COVERAGE-REVIEW-01_report_v1.md',pathlib.Path(__file__)]
        outputs += list((ROOT/'results/tables').glob('HUMAN-GSE224273-ANNOTATION-COVERAGE-REVIEW-01_*.csv'))
        savejson('output_manifest_v1.json',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(outputs)])
        print('Protected unchanged:',len(checks),'sources:',len(records),'outputs:',len(outputs))
