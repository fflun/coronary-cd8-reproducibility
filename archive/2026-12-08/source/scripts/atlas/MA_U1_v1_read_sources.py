"""Read only cached official SOFT metadata, never expression tables."""
import gzip,json
from pathlib import Path
root=Path(__file__).resolve().parents[2]/'results/MA_U1_v1/run01/source_cache'
for p in sorted(root.glob('*.soft.gz')):
    print('\nSOURCE',p.name)
    with gzip.open(p,'rt',encoding='utf-8') as f:
        for line in f:
            if line.lower().startswith('!sample_table_begin'):raise SystemExit('STOP: mixed expression table in SOFT')
            if line.startswith(('^','!Series_title','!Series_summary','!Series_overall_design','!Series_pubmed_id','!Series_relation','!Sample_title','!Sample_source_name','!Sample_characteristics','!Sample_treatment_protocol','!Sample_growth_protocol','!Sample_extract_protocol','!Sample_library','!Sample_relation','!Sample_supplementary_file')):print(line.rstrip())
p=root/'figshare_21900735.json';j=json.loads(p.read_text(encoding='utf-8'))
print('\nSOURCE',p.name)
for k in ['id','title','doi','description','references','related_materials','authors']:print(k,str(j.get(k)))
print('file metadata only',[(x['name'],x['size'],x['id']) for x in j.get('files',[])])
