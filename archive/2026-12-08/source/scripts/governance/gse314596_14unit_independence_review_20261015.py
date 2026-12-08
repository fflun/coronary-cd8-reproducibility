"""Metadata-only scoped review; never loads expression or performs clinical statistics."""
import csv,hashlib,json,re,sys,urllib.request,xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
O=R/'results/GSE314596_14unit_independence_review_20261015'
O.mkdir(exist_ok=True)
def read(p,skip=0):
    with p.open(encoding='utf-8-sig',newline='') as f:
        for _ in range(skip):next(f)
        return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,x): (O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def tab(name,rs):
    with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def collect():
    cov=R/'results/tables/HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01_v1_coverage.csv'
    cross=R/'results/tables/GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv'
    clin=R/'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv'
    geo=R/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/sources/S02.payload'
    paper=R/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/sources/S03_readable.txt'
    code=R/'results/GSE314596_sample20_source_recheck_20261010/initial_mergeFiles.Rmd'
    annotation=R/'results/GSE314596_sample20_source_recheck_20261010/initial_global_annotate.Rmd'
    inp=[cov,cross,clin,geo,paper,code,annotation,R/'PROJECT_CURRENT.md',R/'STATUS.md']
    save('input_hashes_before.json',[{'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in inp])
    assert sha(clin)=='e92e83f7256ab10e4f179107edbdf3cff3f1d1403c47ff387ce99e9348b55251'
    assert sha(geo)=='894affa5ef5c8ab326395556f32a563299554b41be79092ea82ac7a82b0bea36'
    keys=[r['unit'] for r in read(cov) if r['primary_included']=='True'];assert len(keys)==len(set(keys))==14
    md={r['sampleID']:r for r in read(cross)};clinical={r['Label'].strip():r for r in read(clin,1)}
    text=geo.read_text(encoding='utf-8-sig');blocks=re.split(r'(?m)^\^SAMPLE = ',text)[1:]
    records=[]
    for block in blocks:
        gsm=block.splitlines()[0].strip(); mt=re.search(r'(?m)^!Sample_title = CITE-seq, (\w+), (GEX|ADT)',block)
        if mt and mt[1] in keys:
            records.append({'unit':mt[1],'modality':mt[2],'GSM':gsm,
                'BioSample':'|'.join(sorted(set(re.findall(r'SAMN\d+',block)))),
                'experiment':'|'.join(sorted(set(re.findall(r'SRX\d+',block)))),
                'patient_field_present':bool(re.search(r'(?im)^!Sample_characteristics_ch1 = (patient|donor|subject)(?:_| |:)',block)),
                'title':mt[0].split(' = ',1)[1]})
    tab('geo_technical_units.csv',records)
    rr=[]
    for u in keys:
        m=md[u];label=m['provisional_clinical_Label'];c=clinical[label]; gr=[r for r in records if r['unit']==u]
        rr.append({'unit':u,'clinical_group':m['author_HF'],'clinical_Label':label,
            'Age':m['author_Age'],'Sex':m['author_Sex'],'Race':m['author_Race'],'Stent':m['author_Stent'],
            'clinical_date_of_transplant':c['Date of Tx'],'clinical_HF_etiology':c['HF etiology'],
            'Txp_LVAD':c['Txp/LVAD'],'link_class':m['link_class'],'five_field_n':m['five_field_n'],
            'GEX_GSM':'|'.join(r['GSM'] for r in gr if r['modality']=='GEX') or 'NOT_IN_GEO_CACHE',
            'ADT_GSM':'|'.join(r['GSM'] for r in gr if r['modality']=='ADT') or 'NOT_IN_GEO_CACHE',
            'direct_sample_patient_dictionary':'NOT_FOUND_IN_REVIEWED_SOURCES',
            'pooling':'NOT_REPORTED_FOR_HUMAN_CITESEQ; NOT_EQUIVALENT_TO_CONFIRMED_ABSENCE',
            'patient_count_status':'ONE_DISTINCT_PROVISIONALLY_LINKED_CLINICAL_RECORD',
            'in_scope_duplicate_patient_evidence':'NONE_IDENTIFIED'})
    assert len({r['clinical_Label'] for r in rr})==14
    assert all(r['five_field_n']=='1' and r['clinical_group']==r['clinical_HF_etiology'] for r in rr)
    tab('14unit_patient_evidence.csv',rr)
    keep=[273,325,326,327,328,329,330,331,332,333,334,407,408]
    pl=paper.read_text(encoding='utf-8-sig').splitlines()
    (O/'paper_scoped_excerpts.txt').write_text('\n\n'.join(f'L{n}: {pl[n-1]}' for n in keep),encoding='utf-8')
    save('metadata_receipt.json',{'review_date':'2026-10-15','working_units':14,'unique_provisional_clinical_records':14,
        'unique_clinical_transplant_dates':len({r['clinical_date_of_transplant'] for r in rr}),
        'cached_GEO_rows':len(records),'missing_GEO_units':[u for u in keys if not any(r['unit']==u for r in records)],
        'expression_read':False,'clinical_statistics_run':False})
    print(json.dumps(rr,ensure_ascii=False,indent=2))
def fetch(mode):
    records=read(O/'geo_technical_units.csv')
    if mode=='experiments':
        ids=','.join(r['experiment'] for r in records if r['experiment'])
        url='https://www.ebi.ac.uk/ena/browser/api/xml/'+ids;name='scoped_experiments.xml'
    else:
        url='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP657180&result=read_run&fields=run_accession,experiment_accession,sample_accession,secondary_sample_accession,sample_alias,library_name,experiment_title&format=tsv'
        name='study_run_metadata.tsv'
    receipt=O/(name+'.receipt.json')
    assert not receipt.exists(),'Existing attempt: do not automatically retry'
    v={'start':datetime.now(timezone.utc).isoformat(),'url':url,'attempt':1,'scope':'public metadata only'}
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'public-metadata-audit/1.0'}),timeout=45) as f:
            data=f.read(5_000_001);assert len(data)<=5_000_000
            v.update(status=f.status,bytes=len(data),content_type=f.headers.get('Content-Type'))
        (O/name).write_bytes(data);v['sha256']=sha(O/name)
    except Exception as e:
        v['error']=type(e).__name__+': '+str(e);v['status']='STOP';raise
    finally:
        v['end']=datetime.now(timezone.utc).isoformat();save(receipt.name,v)
    print(json.dumps(v,ensure_ascii=False))
if __name__=='__main__':
    if sys.argv[1]=='collect':collect()
    elif sys.argv[1] in ('experiments','runs'):fetch(sys.argv[1])
    elif sys.argv[1]=='close':
        scoped=read(O/'geo_technical_units.csv')
        with (O/'study_run_metadata.tsv').open(encoding='utf-8-sig') as f: runs=list(csv.DictReader(f,delimiter='\t'))
        exps={e.attrib['accession']:e for e in ET.parse(O/'scoped_experiments.xml').getroot().findall('EXPERIMENT')}
        out=[]
        for r in scoped:
            matches=[x for x in runs if x['experiment_accession']==r['experiment']]
            assert len(matches)==1
            e=exps[r['experiment']]
            assert e.findtext('DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME')==r['GSM']
            out.append({**r,'run':matches[0]['run_accession'],'n_public_runs':len(matches),
                        'library_name':matches[0]['library_name'],'sample_alias':matches[0]['sample_alias'],
                        'patient_ID_exposed_by_library_fields':False})
        assert len(out)==26 and len({r['run'] for r in out})==26
        tab('technical_link_audit.csv',out)
        before=json.loads((O/'input_hashes_before.json').read_text(encoding='utf-8'))
        post=[{**x,'post_sha256':sha(R/x['path']),'unchanged':sha(R/x['path'])==x['sha256']} for x in before]
        assert all(x['unchanged'] for x in post)
        save('input_integrity_post.json',post)
        save('closeout_receipt.json',{'working_units':14,'distinct_composite_linked_clinical_records':14,
          'ICM':7,'NICM':7,'direct_patient_bridge_found':False,'public_technical_units_covered':13,
          'public_GEX_runs':13,'public_ADT_runs':13,'known_duplicate_patient_links':0,
          'independent_patient_count':'14 strongly supported but provisionally linked; not directly certified',
          'verdict':'PROVISIONAL_14_PATIENT_LINKS / INDEPENDENCE_NOT_FULLY_CLOSED',
          'clinical_inference':'No unqualified confirmed-patient inference; assumption-based exploratory sample-level analysis only with explicit design',
          'expression_read':False,'clinical_statistics_run':False,'protected_inputs_unchanged':len(post)})
        code="from pathlib import Path\nimport csv, json\np=Path.cwd()\nrows=list(csv.DictReader((p/'14unit_patient_evidence.csv').open(encoding='utf-8-sig')))\nassert len(rows)==14\nassert len({r['clinical_Label'] for r in rows})==14\nassert all(r['five_field_n']=='1' for r in rows)\nprint(json.loads((p/'closeout_receipt.json').read_text()))\n"
        save('metadata_checks.ipynb',{'nbformat':4,'nbformat_minor':5,'metadata':{'kernelspec':{'name':'python3','display_name':'Python 3','language':'python'}},'cells':[{'cell_type':'markdown','metadata':{},'source':['Metadata-only review. Run from this notebook folder. No expression or clinical statistics. Full provenance in the review script.']},{'cell_type':'code','metadata':{},'execution_count':None,'outputs':[],'source':code.splitlines(True)}]})
        files=list(O.iterdir())+[Path(__file__),R/'reports/GSE314596_14unit_independence_review_20261015.md']
        save('output_manifest.json',[{'path':str(p.relative_to(R)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files if p.is_file() and p.name!='output_manifest.json'])
        print('METADATA REVIEW COMPLETE; 26 technical rows; 9 protected inputs unchanged; no clinical statistics')
