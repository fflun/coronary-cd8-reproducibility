"""Independent arithmetic checks on the exported evidence only; no model/scoring."""
import csv,json,hashlib,statistics
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2]
P='HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01_v1_'
OUT=ROOT/'results/HUMAN_CORONARY_HLAII_CELL_LINEAGE_CHECK_01_v1'
def read(n):
    with (ROOT/'results/tables'/(P+n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
c=read('cell_evidence');s=read('source_evidence');g=read('source_gene_contribution');p=read('fixed_pair_diagnostic')
assert len(c)==len({r['barcode'] for r in c})==3093
checks=1
for r in c:
    t=sum(int(r[x+'_count'])>0 for x in ['CD3D','CD3E','TRAC'])
    cd=sum(int(r[x+'_count'])>0 for x in ['CD8A','CD8B'])
    m=sum(int(r[x+'_count'])>0 for x in ['LST1','LYZ','CD68','S100A8','S100A9'])
    gd=int(r['TRDC_count'])>0 and (int(r['TRGC1_count'])>0 or int(r['TRGC2_count'])>0)
    assert int(r['t_core_detected'])==t and int(r['cd8_detected'])==cd and int(r['myeloid_panel_detected'])==m
    assert (r['alternate_rna_warning']=='True')==(m>=2 or gd)
    assert (r['evidence_layer']=='T_CD8_SUPPORTED_NO_COHERENT_ALTERNATE_DETECTED')==(t>=2 and cd>0 and m<2 and not gd)
    assert int(r['HLA_detected'])==sum(int(r[x+'_count'])>0 for x in ['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1'])
    checks+=4
for r in s:
    sub=[x for x in c if x['dataset']==r['dataset'] and x['state']==r['state'] and (r['scope']=='ORIGINAL_ALL' or x['in_fixed_matched']=='True')]
    assert len(sub)==int(r['n'])
    assert sum(int(x['HLA_detected'])>=2 for x in sub)==int(r['HLA_multi'])
    assert len({x['unit'] for x in sub if int(x['HLA_detected'])>=2 and x['evidence_layer']=='T_CD8_SUPPORTED_NO_COHERENT_ALTERNATE_DETECTED'})==int(r['units_with_TCD8_HLA_multi'])
    checks+=3
for r in g:
    sub=[x for x in c if x['dataset']==r['dataset'] and x['state']==r['state'] and (r['scope']=='ORIGINAL_ALL' or x['in_fixed_matched']=='True')]
    sub=[x for x in sub if ('TCD8_SUPPORTED' if x['evidence_layer']=='T_CD8_SUPPORTED_NO_COHERENT_ALTERNATE_DETECTED' else 'ALTERNATE_WARNING' if x['alternate_rna_warning']=='True' else 'OTHER_UNRESOLVED')==r['category']]
    assert len(sub)==int(r['n']) and sum(int(x[r['gene']+'_count']) for x in sub)==int(r['UMIs'])
    checks+=1
for r in read('input_integrity'):
    assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256']==r['post_sha256'];checks+=1
result={'status':'PASS','arithmetic_assertions':checks,'cells':len(c),'layers':dict(Counter(r['evidence_layer'] for r in c)),'marker_detection':{x:sum(int(r[x+'_count'])>0 for r in c) for x in ['LST1','LYZ','CD68','S100A8','S100A9','TRDC','TRGC1','TRGC2']},'source_details':[],'pair_details':[]}
for r in s:
    sub=[x for x in c if x['dataset']==r['dataset'] and x['state']==r['state'] and (r['scope']=='ORIGINAL_ALL' or x['in_fixed_matched']=='True')]
    h=[x for x in sub if int(x['HLA_detected'])>=2]
    detail=dict(r)
    detail['HLA_multi_T_supported']=sum(int(x['t_core_detected'])>=2 for x in h)
    detail['HLA_multi_CD8B_and_T']=sum(int(x['t_core_detected'])>=2 and int(x['CD8B_count'])>0 for x in h)
    detail['top5_cell_HLA_UMI_share']=sum(sorted([sum(int(x[z+'_count']) for z in ['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1']) for x in sub],reverse=True)[:5])/int(r['HLA_UMIs'])
    detail['TCD8_gene_UMI_share']={x['gene']:int(x['UMIs'])/int(x['all_UMIs']) for x in g if x['scope']==r['scope'] and x['dataset']==r['dataset'] and x['state']==r['state'] and x['category']=='TCD8_SUPPORTED'}
    result['source_details'].append(detail)
for ds in ['GSE198750','GSE314596']:
    for gene in ['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1']:
        rr=[r for r in p if r['dataset']==ds and r['gene']==gene]
        keep=[r for r in rr if int(r['both_TCD8_no_warning_pairs'])>0]
        result['pair_details'].append(dict(dataset=ds,gene=gene,original_pairs=sum(int(r['original_pairs']) for r in rr),retained_pairs=sum(int(r['both_TCD8_no_warning_pairs']) for r in rr),retained_units=len(keep),positive=sum(float(r['both_TCD8_delta_8_minus_0'])>0 for r in keep),zero=sum(float(r['both_TCD8_delta_8_minus_0'])==0 for r in keep),negative=sum(float(r['both_TCD8_delta_8_minus_0'])<0 for r in keep),mean_delta=statistics.mean(float(r['both_TCD8_delta_8_minus_0']) for r in keep)))
assert not (OUT/'independent_arithmetic_qa.json').exists()
(OUT/'independent_arithmetic_qa.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps(result,indent=2,ensure_ascii=False))
