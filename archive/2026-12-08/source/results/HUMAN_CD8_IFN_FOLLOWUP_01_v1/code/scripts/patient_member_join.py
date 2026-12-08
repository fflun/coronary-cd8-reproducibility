"""Project-authored CSV interface adapter: export existing deltas, no inference.
No averaging across cohorts/contrasts and no new test or patient score.
Usage: python patient_member_join.py --synthetic
Later: python patient_member_join.py --run-reviewed PROJECT REVIEWED_CONFIG OUTPUT
"""
import csv, json, sys, hashlib
from pathlib import Path

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def with_ids(rank,symbol,mapping):
    by={}
    for row in mapping:by.setdefault(row['symbol'],[]).append(row['feature_id'])
    assert all(len(by.get(row[symbol],[]))==1 for row in rank),'Nonunique/missing mapping'
    return [{**row,'feature_id':by[row[symbol]][0]} for row in rank]

def join(rank, delta, symbol, genes, analysis_id, contrast):
    key=next(k for k in ['source_feature_id','feature_id'] if k in delta[0])
    rankkey=key if key in rank[0] else 'feature_id'
    assert rankkey in rank[0], 'Need explicit source-ID crosswalk; do not join by row order'
    assert len({x[symbol] for x in rank})==len(rank),'Ambiguous rank symbols'
    assert len({x[key] for x in delta})==len(delta),'Ambiguous delta IDs'
    by={x[symbol]:x[rankkey] for x in rank}; dd={x[key]:x for x in delta}
    pts=[x for x in delta[0] if x not in {key,'symbol','gene'}]
    out=[]
    for g in genes:
        fid=by.get(g); row=dd.get(fid,{})
        for pt in pts:
            v=row.get(pt,'')
            if v not in {'','NA','NaN'}: float(v)
            out.append(dict(analysis_id=analysis_id,contrast=contrast,gene=g,feature_id=fid or '',patient_unit=pt,
              existing_delta_logCPM=v,status='EXISTING_DESCRIPTIVE_VALUE' if v not in {'','NA','NaN'} else 'NOT_AVAILABLE',
              depth_adjusted=False))
    return out

def main():
    if sys.argv[1:] == ['--synthetic']:
        r=[dict(feature_id='f1',symbol='G1',logFC='-1')];d=[dict(feature_id='f1',P1='-2',P2='1')]
        a=join(r,d,'symbol',['G1','G2'],'S1','AB_minus_ref')
        assert a[0]['existing_delta_logCPM']=='-2' and a[1]['existing_delta_logCPM']=='1'
        assert a[2]['status']=='NOT_AVAILABLE' and all(x['contrast']=='AB_minus_ref' for x in a)
        b=join([dict(source_feature_id='s1',source_symbol='G1')],[dict(source_feature_id='s1',P1='3')],
               'source_symbol',['G1'],'S2','A_minus_B')
        assert b[0]['contrast']!=a[0]['contrast'] and b[0]['existing_delta_logCPM']=='3'
        assert with_ids([dict(gene='G1')],'gene',[dict(symbol='G1',feature_id='f1')])[0]['feature_id']=='f1'
        try:join(r+r,d,'symbol',['G1'],'bad','bad')
        except AssertionError:pass
        else:raise AssertionError('duplicates not rejected')
        print(json.dumps(dict(status='PASS',real_research_reads=0,checks=['ID joins','missing not zero','contrast separation','duplicate rejection'])))
        return
    assert len(sys.argv)==5 and sys.argv[1]=='--run-reviewed'
    root=Path(sys.argv[2]).resolve();cfg=json.loads(Path(sys.argv[3]).read_text('utf-8-sig'));output=Path(sys.argv[4]).resolve()
    assert cfg['approved'] is True and cfg['status']=='REVIEWED_FOR_EXECUTION'
    task=root/'reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1'
    assert output.is_relative_to(root/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1') and not output.exists()
    catalog=json.loads((task/'ANALYSIS_CATALOG.json').read_text('utf-8-sig'))
    manifest={x['path']:x['sha256_after'] for x in read(task/'SOURCE_MANIFEST.csv')}
    genes=sorted({x['gene'] for x in read(task/'IFN_MEMBER_INVENTORY.csv')})
    out=[]
    for s in catalog:
        # Symbol-only saved depth ranks lack source feature IDs; raw deltas already exported in baseline.
        if s['analysis_id'].endswith('_depth'):continue
        for k in ['rank_path','delta_path']+(['feature_mapping_path'] if 'feature_mapping_path' in s else []):
            assert hashlib.sha256((root/s[k]).read_bytes()).hexdigest()==manifest[s[k]]
        rank=read(root/s['rank_path'])
        if 'feature_mapping_path' in s:rank=with_ids(rank,s['symbol_column'],read(root/s['feature_mapping_path']))
        out+=join(rank,read(root/s['delta_path']),s['symbol_column'],genes,s['analysis_id'],s['contrast'])
    with output.open('x',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)

if __name__=='__main__':main()
