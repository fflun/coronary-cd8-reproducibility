"""Metadata and small supplement audit only; never reads expression matrices."""
from pathlib import Path
import argparse, csv, datetime, hashlib, json, re, sys, urllib.request, xml.etree.ElementTree as ET, zipfile
sys.stdout.reconfigure(encoding='utf-8')

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1'
OUT.mkdir(parents=True, exist_ok=True)
SRC = OUT / 'sources'
SRC.mkdir(exist_ok=True)

def fetch(url, name):
    target = SRC / name
    if target.exists():
        print('REUSE', name, target.stat().st_size)
        return target
    record = {'start_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(), 'url': url, 'target': name}
    try:
        request = urllib.request.Request(url, headers={'User-Agent': 'MetadataResearch/1.0'})
        with urllib.request.urlopen(request, timeout=45) as response:
            body = response.read(12_000_001)
            if len(body) > 12_000_000:
                raise RuntimeError('Small-source size cap exceeded')
            record.update(status=response.status, content_type=response.headers.get('Content-Type'), bytes=len(body))
            target.write_bytes(body)
            record['sha256'] = hashlib.sha256(body).hexdigest()
        print(json.dumps(record, ensure_ascii=False))
    except Exception as e:
        record['error'] = str(e)
        print(json.dumps(record, ensure_ascii=False))
        raise
    finally:
        record['end_utc'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        with (OUT/'retrieval.jsonl').open('a',encoding='utf-8') as log:
            log.write(json.dumps(record,ensure_ascii=False)+'\n')
    return target

def inspect_supplements():
    import openpyxl
    wb = openpyxl.load_workbook(SRC/'ADVS-13-e02801-s002.xlsx', read_only=True, data_only=True)
    inventory = []
    for sheet in wb:
        # Structural/header inspection only, not gene effect evaluation.
        header = [list(r) for r in sheet.iter_rows(min_row=1,max_row=2,values_only=True)]
        item = dict(sheet=sheet.title,rows=sheet.max_row,columns=sheet.max_column,header=header)
        inventory.append(item)
    (OUT/'supplement_workbook_structure.json').write_text(json.dumps(inventory,ensure_ascii=False,indent=2,default=str),encoding='utf-8')
    print('XLSX structure:',json.dumps(inventory,ensure_ascii=False,default=str))
    wb.close()
    ns = {'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    with zipfile.ZipFile(SRC/'ADVS-13-e02801-s001.docx') as z:
        doc = ET.fromstring(z.read('word/document.xml'))
    lines = [''.join(p.itertext()) for p in []]
    lines = [''.join(t.text or '' for t in p.findall('.//w:t',ns)) for p in doc.findall('.//w:p',ns)]
    (OUT/'supplement_docx_text.txt').write_text('\n'.join(lines),encoding='utf-8')
    print('DOCX text:', '\n'.join(lines))
    tables = []
    for i,t in enumerate(doc.findall('.//w:tbl',ns),1):
        rows = [[''.join(n.text or '' for n in c.findall('.//w:t',ns)) for c in r.findall('./w:tc',ns)] for r in t.findall('./w:tr',ns)]
        tables.append({'table':i,'rows':rows})
    (OUT/'supplement_docx_tables.json').write_text(json.dumps(tables,ensure_ascii=False,indent=2),encoding='utf-8')
    print('DOCX tables:',json.dumps(tables,ensure_ascii=False))

def audit_metadata():
    source_dir = ROOT / 'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources'
    current_path = source_dir / 'GSE309462_metadata.txt'
    raw = current_path.read_text(encoding='utf-8-sig')
    def blocks(text):
        result=[]
        for section in re.split(r'(?m)^\^SAMPLE = ',text)[1:]:
            gsm=section.splitlines()[0].strip()
            d={'GSM':gsm}
            for line in section.splitlines()[1:]:
                if line.startswith('!') and ' = ' in line:
                    k,v=line.split(' = ',1)
                    d.setdefault(k,[]).append(v)
            result.append(d)
        return result
    samples = blocks(raw)
    rows=[]
    for sample in samples:
        title=sample.get('!Sample_title',['NA'])[0]
        species=sample.get('!Sample_organism_ch1',['NA'])[0]
        relations='; '.join(sample.get('!Sample_relation',[]))
        rows.append(dict(GSM=sample['GSM'],sample=title.split(',')[0],source_title=title,species=species,
            clinical_group=('asymptomatic' if 'asymptomatic' in title.lower() else 'symptomatic' if 'symptomatic' in title.lower() else 'NOT_APPLICABLE_MOUSE'),
            BioSample=';'.join(re.findall(r'SAMN\d+',relations)) or 'NA',SRA_experiment=';'.join(re.findall(r'SRX\d+',relations)) or 'NA',
            independent_patient_key='NA',patient_semantics='12 human patients reported; 12 human sample libraries; individual bridge unavailable' if species=='Homo sapiens' else 'EXCLUDED_MOUSE',
            symptom_event_definition='NA',symptom_time_window='NA',age='NA',sex='NA',stenosis='NA',medication='NA',
            author_total_cells='NA',author_T_cells='NA',author_CD8_cells='NA',author_memory_CD8_cells='NA',author_cytotoxic_CD8_cells='NA',
            count_reason='No per-cell author annotation or per-sample count table located; no expression read',
            pooling='NOT_REPORTED',technical_replicates='NOT_REPORTED',source=str(current_path.relative_to(ROOT))))
    def save_csv(name, data):
        with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    save_csv('patient_sample_cd8_coverage.csv', [r for r in rows if r['species']=='Homo sapiens'])
    save_csv('all_sample_species_routing.csv',rows)
    cohorts=['GSE314596','GSE131778','GSE198750','GSE317680','GSE184073','GSE218166','GSE253903','GSE253902','GSE246315','GSE247238','GSE294291','GSE159677','GSE260657','GSE328800']
    patterns={'GSM':r'(?m)^\^SAMPLE = (GSM\d+)','BioSample':r'SAM(?:N|EA|D)\d+','SRA_experiment':r'[SED]RX\d+'}
    current_ids={k:set(re.findall(pattern,raw)) for k,pattern in patterns.items()}
    overlap=[]
    for cohort in cohorts:
        path=source_dir/f'{cohort}_metadata.txt'
        if not path.exists():
            overlap.append(dict(cohort=cohort,source='NA',GSM_overlap='NA',BioSample_overlap='NA',SRA_experiment_overlap='NA',patient_overlap='UNKNOWN',note='No local metadata source'))
            continue
        other=path.read_text(encoding='utf-8-sig')
        other_ids={k:set(re.findall(pattern,other)) for k,pattern in patterns.items()}
        hits={k:sorted(current_ids[k] & other_ids[k]) for k in patterns}
        row=dict(cohort=cohort,source=str(path.relative_to(ROOT)))
        for k in patterns:
            row[k+'_old_available']=len(other_ids[k])
            row[k+'_overlap']=(';'.join(hits[k]) or '0') if other_ids[k] else 'NA'
        row.update(patient_overlap='NOT_DEMONSTRATED_NOT_INDIVIDUALLY_EXCLUDED',note='Accession checks only; no reuse declaration found; patient-level exclusion unavailable. Genotyping is not a prerequisite for routine exploratory reuse.')
        overlap.append(row)
    save_csv('prior_cohort_accession_overlap.csv',overlap)
    article=ET.parse(SRC/'article.xml').getroot()
    excerpts=[]
    for node in article.findall('.//body//p')+article.findall('.//back//p'):
        text=''.join(node.itertext())
        if re.search(r'symptom|12 patients|50,707|CellMarker|Panglao|GSE|GitHub|patient|CNSR',text,re.I):
            excerpts.append(text)
    (OUT/'article_relevant_paragraphs.txt').write_text('\n\n'.join(excerpts),encoding='utf-8')
    links=[e.get('{http://www.w3.org/1999/xlink}href') for e in article.findall('.//ext-link')]
    print('ARTICLE_RELEVANT', '\n\n'.join(excerpts))
    print('ARTICLE_LINKS', json.dumps(links,ensure_ascii=False))
    print('HUMAN_ROWS',len([r for r in rows if r['species']=='Homo sapiens']))
    print('OVERLAP',json.dumps(overlap,ensure_ascii=False))

def seal():
    with (OUT/'patient_sample_cd8_coverage.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    with (OUT/'prior_cohort_accession_overlap.csv').open(encoding='utf-8-sig') as f:
        overlap=list(csv.DictReader(f))
    assert len(rows)==12 and len({r['GSM'] for r in rows})==12
    assert sum(r['clinical_group']=='symptomatic' for r in rows)==6
    assert sum(r['clinical_group']=='asymptomatic' for r in rows)==6
    assert all(r['author_memory_CD8_cells']==r['author_cytotoxic_CD8_cells']=='NA' for r in rows)
    assert len(overlap)==14
    checks={'human_samples':12,'symptomatic':6,'asymptomatic':6,'prior_cohorts_checked':14,
        'new_expression_read':False,'cell_selection_performed':False,'statistical_tests_performed':False,
        'coverage_unknown_not_zero':True,'status_project_current_modified':False,
        'terminal':'METADATA REVIEW COMPLETE / CD8 COVERAGE NOT EVALUABLE / STOPPED'}
    (OUT/'completion_receipt.json').write_text(json.dumps(checks,ensure_ascii=False,indent=2),encoding='utf-8')
    records=[]
    extra=[ROOT/'reports/HUMAN-GSE309462-CLINICAL-CD8-METADATA-READINESS-01_completion_v1.md',
           ROOT/'reports/HUMAN-GSE309462-CLINICAL-CD8-METADATA-READINESS-01_sources.json',Path(__file__)]
    for path in sorted([p for p in OUT.rglob('*') if p.is_file() and p.name!='manifest.json']+extra):
        records.append({'path':str(path.relative_to(ROOT)), 'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    (OUT/'manifest.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(checks,ensure_ascii=False))
    print('MANIFEST_FILES',len(records))

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--url')
    p.add_argument('--name')
    p.add_argument('--inspect', action='store_true')
    p.add_argument('--audit', action='store_true')
    p.add_argument('--seal', action='store_true')
    args = p.parse_args()
    if args.url:
        file = fetch(args.url,args.name)
        if file.suffix in ('.xml','.json','.txt'):
            print(file.read_text(encoding='utf-8')[:18000])
    if args.inspect:
        inspect_supplements()
    if args.audit:
        audit_metadata()
    if args.seal:
        seal()
