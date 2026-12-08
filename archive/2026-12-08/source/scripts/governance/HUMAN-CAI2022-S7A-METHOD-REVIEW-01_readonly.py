"""Read-only source audit. No expression access, statistical tests, or enrichment."""
from pathlib import Path
import csv, hashlib, io, json, logging, urllib.request, zipfile, math, re
from datetime import datetime, timezone
from openpyxl import load_workbook
from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1'
SRC = OUT / 'sources'
SRC.mkdir(parents=True, exist_ok=True)
OLD = ROOT / 'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2/sources'
LOG = OUT / 'source_access.jsonl'

def record(obj):
    with LOG.open('a', encoding='utf-8') as f:
        f.write(json.dumps({'time_utc':datetime.now(timezone.utc).isoformat(), **obj}, ensure_ascii=False)+'\n')

def retrieve(name):
    target = SRC / name
    if target.exists() and zipfile.is_zipfile(target):
        return target
    attempt = 1
    if target.exists():
        partial = SRC / (name + '.attempt1.partial')
        if partial.exists(): raise RuntimeError('retry budget exhausted; manual check required')
        target.rename(partial)
        attempt = 2
        record({'event':'prior_download_validation_failed','name':name,'reason':'missing ZIP central directory; preserved partial','next_attempt':2})
    elif (SRC / (name + '.attempt1.partial')).exists():
        raise RuntimeError('retry already attempted; no automatic restart')
    url = 'https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-022-35281-7/MediaObjects/' + name
    record({'event':'request_start','url':url,'attempt':attempt})
    try:
        with urllib.request.urlopen(url, timeout=45) as response:
            record({'event':'http_headers','name':name,'attempt':attempt,'status':response.status,'headers':dict(response.headers)})
            data = response.read(30*1024*1024+1)
        if len(data)>30*1024*1024: raise ValueError('small attachment size limit exceeded')
        if not data.startswith(b'PK'): raise ValueError('not an XLSX ZIP')
        target.write_bytes(data)
        if not zipfile.is_zipfile(target): raise ValueError('download incomplete: missing ZIP central directory')
        record({'event':'request_complete','name':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()})
        return target
    except Exception as exc:
        record({'event':'request_failed','name':name,'attempt':attempt,'type':type(exc).__name__,'message':str(exc),'automatic_retry':False})
        raise

with zipfile.ZipFile(OLD/'SUPPLEMENTARY_CODE_AND_DATA.zip') as z:
    for suffix in ['DGE_MemLike.csv','gsea_funcs.R','GENE_SIGNATURE_CURATED_HCV.xlsx',
                   'plot_GSEA_from_DGE_file.R','find_DGE_regressBatch.R','README_code_locations.txt']:
        names=[n for n in z.namelist() if n.endswith('/'+suffix)]
        if len(names)!=1: raise ValueError((suffix,names))
        target=SRC/suffix
        data=z.read(names[0])
        if target.exists() and target.read_bytes()!=data: raise ValueError('source conflict')
        if not target.exists(): target.write_bytes(data)
        record({'event':'exact_zip_member_copy','member':names[0],'sha256':hashlib.sha256(data).hexdigest()})

for name in ['41467_2022_35281_MOESM7_ESM.xlsx','41467_2022_35281_MOESM8_ESM.xlsx','41467_2022_35281_MOESM9_ESM.xlsx']:
    p=retrieve(name)
    w=load_workbook(p,read_only=True,data_only=True)
    print(name, 'SHEETS',w.sheetnames)
    for s in w:
        it=s.iter_rows(values_only=True)
        print(s.title,s.max_row,s.max_column,'HEAD',list(next(it) for _ in range(min(3,s.max_row or 3))))

logging.getLogger('pypdf').setLevel(logging.ERROR)
r=PdfReader(OLD/'41467_2022_35281_MOESM1_ESM.pdf')
(OUT/'relevant_pdf_pages.txt').write_text('\n\n'.join(f'PDF PAGE {i+1}\n'+r.pages[i].extract_text() for i in [5,20,21,22]),encoding='utf-8')
try:
    import fitz
    d=fitz.open(OLD/'41467_2022_35281_MOESM1_ESM.pdf')
    d[21].get_pixmap(matrix=fitz.Matrix(1.5,1.5)).save(OUT/'supplement_S7_page22.png')
except ImportError:
    record({'event':'optional_render_unavailable','library':'fitz'})
print('Source audit only; NO expression, DE, enrichment, or patient robustness executed.')

def sheet_records(path, sheet):
    it=load_workbook(path,read_only=True,data_only=True)[sheet].values
    headers=next(it)
    return [dict(zip(headers,row)) for row in it if row[0] is not None]

de=sheet_records(SRC/'41467_2022_35281_MOESM7_ESM.xlsx','Phenotypes_DGE')
ge=sheet_records(SRC/'41467_2022_35281_MOESM9_ESM.xlsx','Phenotypes_GSEA')
old=list(csv.DictReader((SRC/'DGE_MemLike.csv').open(encoding='utf-8-sig')))
oldkeys={(r['cluster'],r['gene']):r for r in old}
newkeys={(r['cluster'],r['gene']):r for r in de}
common=set(oldkeys)&set(newkeys)
missing_old=set();missing_new=set()
for row in ge:
    for gene in re.findall(r'"([^"]+)"',str(row['leadingEdge'])):
        key=(row['condition'],gene)
        if key not in oldkeys: missing_old.add(key)
        if key not in newkeys: missing_new.add(key)
by_label=[]
for label in sorted({r['cluster'] for r in de}):
    a=[r for r in de if r['cluster']==label]
    by_label.append({'label':label,'published_de_rows':len(a),
        'zip_de_rows':sum(r['cluster']==label for r in old),
        'min_abs_log2FC':min(abs(r['avg_log2FC']) for r in a),
        'max_raw_p':max(r['p_val'] for r in a),
        'published_enrichment_rows':sum(r['condition']==label for r in ge)})
mast_path=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_supplement_v2/run01/fixed19_MAST_batch_one_vs_rest.csv'
mast=list(csv.DictReader(mast_path.open(encoding='utf-8-sig')))
sig=[r for r in mast if r['label']=='ML' and r['status']=='TESTED' and float(r['p_adj_Bonferroni_fullgenes'])<.05]
old_manifest=list(csv.DictReader((OLD.parent/'output_manifest.csv').open(encoding='utf-8-sig')))
check_paths=[mast_path,OLD.parent/'FINAL_RECEIPT.json',OLD.parent/'run01/MAST_receipt.json',
 ROOT/'reports/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_completion_v2.md',
 OLD.parent/'fixed19_pooled_cell_benchmark_classical_v2a.csv',OLD.parent/'Fig3d_all_comparisons_classical_v2a.csv']
checks=[]
for p in check_paths:
    rel=str(p.relative_to(ROOT));match=[r for r in old_manifest if Path(r['path'])==Path(rel)]
    if match:
        checks.append({'path':rel,'matches_frozen_manifest':p.stat().st_size==int(match[0]['bytes']) and hashlib.sha256(p.read_bytes()).hexdigest()==match[0]['sha256']})
audit={'scope':'existing-source/table audit; no new biological statistics',
 'phenotype_de_total':len(de),'phenotype_unique_genes':len({r['gene'] for r in de}),
 'duplicate_phenotype_gene_keys':len(de)-len(newkeys),'by_label':by_label,
 'zip_vs_published_shared_keys':len(common),'only_zip_keys':len(set(oldkeys)-set(newkeys)),
 'only_published_keys':len(set(newkeys)-set(oldkeys)),
 'shared_FC_max_delta_after_ln_to_log2':max(abs(float(oldkeys[k]['avg_logFC'])/math.log(2)-newkeys[k]['avg_log2FC']) for k in common),
 'shared_p_changed_at_rtol_1e_6':sum(not math.isclose(float(oldkeys[k]['p_val']),newkeys[k]['p_val'],rel_tol=1e-6,abs_tol=1e-200) for k in common),
 'published_gsea_rows':len(ge),'published_gene_sets':len({r['pathway'] for r in ge}),
 'display_sets_padj_lt_005_any_phenotype':len({r['pathway'] for r in ge if r['padj']<.05}),
 'set_size_minmax':[min(r['size'] for r in ge),max(r['size'] for r in ge)],
 'published_gsea_rows_size_below_10':sum(r['size']<10 for r in ge),
 'leading_edge_keys_missing_zip':sorted(missing_old),'leading_edge_keys_missing_published':sorted(missing_new),
 'existing_ML_vs_rest_significant_fixed19':[{k:r[k] for k in ['gene','n_label','n_rest','avg_log2FC','p_adj_Bonferroni_fullgenes']} for r in sig],
 'selected_frozen_checks':checks,'no_new_enrichment':True,'no_expression_read':True}
(OUT/'method_evidence.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
manifest=[]
for p in sorted(SRC.iterdir()):
    if p.is_file():manifest.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'usable':not p.name.endswith('.partial')})
with (OUT/'source_manifest.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=['path','bytes','sha256','usable']);writer.writeheader();writer.writerows(manifest)
record({'event':'source_review_complete','no_expression_read':True,'no_new_DE_or_enrichment':True,'selected_frozen_checks':checks})
print(json.dumps({'published_de_rows':len(de),'published_gsea_rows':len(ge),'prior_MAST_significant_ML':[r['gene'] for r in sig],'frozen_checks':checks},ensure_ascii=False))
