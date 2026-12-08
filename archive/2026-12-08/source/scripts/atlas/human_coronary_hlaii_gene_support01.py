"""Reuse exported eight-gene values and frozen pairs; no rank/module scoring."""
import csv, gzip, json, math, statistics, sys, shutil, hashlib
from pathlib import Path
from collections import Counter, defaultdict
from datetime import datetime, timezone
from fractions import Fraction
import human_coronary_within_unit_program01 as old

ROOT=old.ROOT
TASK='HUMAN-CORONARY-HLAII-GENE-SUPPORT-01'
PREFIX=TASK+'_v1'
OUT=ROOT/'results/HUMAN_CORONARY_HLAII_GENE_SUPPORT_01_v1'
BUNDLE=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle'
BASE=old.INPUTS['context'].parents[1]
GENES=('HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','IFNG','CD69','DUSP4','TNFRSF9')
INPUTS={'scores':old.INPUTS['scores'],'context':old.INPUTS['context'],'dictionary':old.INPUTS['dictionary'],
        'values':BUNDLE/'canonical_cell_values.csv.gz','export_manifest':BUNDLE/'canonical_manifest.json',
        'features':BUNDLE/'feature_inventory.csv','source_summary':BASE/'annotation_v2/canonical_source_group_evidence.csv',
        'source_features':BASE/'feature_coverage_v2/panel_layer_coverage.csv',
        'library_features':BASE/'feature_coverage_v2/raw_library_panel_retention.csv',
        'pairs':ROOT/'results/tables/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_frozen_quality_pairs.csv',
        'pair_freeze':ROOT/'results/HUMAN_CORONARY_IFN_DEPTH_SENSITIVITY_01_v1/quality_pairs_freeze.json',
        'unit_sensitivity':ROOT/'results/tables/HUMAN-CORONARY-IFN-DEPTH-SENSITIVITY-01_v1_unit_sensitivity.csv',
        'cell_annotations':BASE/'annotation_v2/working_cell_annotations_v2.csv',
        'group_annotations':BASE/'annotation_v2/working_group_annotations_v2.csv',
        'reused_impl':Path(old.__file__).resolve(),
        'extension':Path(__file__).with_name('human_coronary_hlaii_gene_support01_extras.py'),
        'plan':ROOT/'reports/tasks'/ (TASK+'_plan_v1.md'),'script':Path(__file__).resolve()}

def dump(name,x):
    (OUT/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def write(name,rows):
    p=ROOT/'results/tables'/(PREFIX+'_'+name+'.csv')
    assert rows and not p.exists()
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
        for r in rows:w.writerow({k:'NA' if v is None else v for k,v in r.items()})

def detect_stats(values):
    if not values:return dict(n=0,detected=None,fraction=None,mean_data=None)
    return dict(n=len(values),detected=sum(v[1]>0 for v in values),
                fraction=sum(v[1]>0 for v in values)/len(values),mean_data=statistics.fmean(v[1] for v in values))

def sign(x):return 'NA' if x is None else ('GROUP8_HIGHER' if x>0 else 'GROUP0_HIGHER' if x<0 else 'TIED')

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    assert not (OUT/'complete.json').exists()
    assert detect_stats([])==dict(n=0,detected=None,fraction=None,mean_data=None)
    s=detect_stats([(0,0),(1,.2),(3,.4)])
    assert s['detected']==2 and s['fraction']==2/3 and abs(s['mean_data']-.2)<1e-12
    assert sign(None)=='NA' and sign(Fraction(1,3)-Fraction(2,6))=='TIED'
    assert sum(Counter([0,1,1,2,8]).values())==5
    dump('environment_preflight.json',dict(python=sys.version,status='PASS',tests=6,
           dependencies='stdlib only',workers=1,real_data_read=False,utc=datetime.now(timezone.utc).isoformat()))
    pre={k:old.digest(p) for k,p in INPUTS.items()};dump('input_pre.json',pre)
    for name in ('PROJECT_CURRENT.md','STATUS.md'):shutil.copy2(ROOT/name,OUT/(name+'.before'))
    manifest=json.loads(INPUTS['export_manifest'].read_text(encoding='utf-8'))
    assert pre['values']==manifest['export']['sha256'] and INPUTS['values'].stat().st_size==manifest['export']['bytes']
    freeze=json.loads(INPUTS['pair_freeze'].read_text(encoding='utf-8'))
    assert pre['pairs']==freeze['sha256']
    assert set(r['marker'] for r in old.read(INPUTS['dictionary']) if r['program']=='activation_HLAII')==set(GENES)
    features=old.unique_index(old.read(INPUTS['features']),'gene')
    sf=old.unique_index(old.read(INPUTS['source_features']),'gene')
    availability=[]
    for g in GENES:
        assert features[g]['feature_present']=='TRUE'
        for ds in ('GSE198750','GSE314596'):
            assert sf[g][ds+'_slim']=='TRUE' and sf[g]['CD8_five']=='TRUE'
            availability.append(dict(dataset=ds,gene=g,export_feature_present=True,source_feature_retained=True,common_CD8_feature=True))
    libs=[r for r in old.read(INPUTS['library_features']) if r['dataset']=='GSE198750' and r['assigned_rowname'] in GENES]
    assert libs and all(r['retained_after_loader']=='TRUE' for r in libs)
    ctx=old.unique_index(old.read(INPUTS['context']),'barcode')
    scores=old.unique_index(old.read(INPUTS['scores']),'barcode')
    assert len(ctx)==16323 and ctx.keys()==scores.keys()
    vals={g:{} for g in GENES};total=0
    with gzip.open(INPUTS['values'],'rt',encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            total+=1
            if r['gene'] not in vals:continue
            g,b=r['gene'],r['barcode'];assert b in ctx and b not in vals[g]
            c,d=float(r['counts']),float(r['data'])
            assert math.isfinite(c) and math.isfinite(d) and c>=0 and d>=0 and c.is_integer() and (c>0)==(d>0)
            vals[g][b]=(int(c),d)
    assert total==manifest['export']['rows'] and all(set(v)==set(ctx) for v in vals.values())
    # Exact old hit reconciliation, not program re-scoring.
    for b in ctx:assert sum(vals[g][b][1]>0 for g in GENES)==int(scores[b]['hits_activation_HLAII'])
    bags=defaultdict(list)
    for b,r in ctx.items():
        if r['dataset'] not in ('GSE198750','GSE314596') or r['working_cluster'] not in ('SNN_WORK_0','SNN_WORK_8'):continue
        u=r['donor_id'] if r['dataset']=='GSE198750' else r['sample_batch']
        bags[r['dataset'],u,int(r['working_cluster'].rsplit('_',1)[1])].append(b)
    unit=old.read(INPUTS['unit_sensitivity']);pairs=old.read(INPUTS['pairs']);pbag=defaultdict(list)
    assert len(pairs)==234
    for p in pairs:
        for k in (0,8):
            b=p['barcode_group'+str(k)];assert b in bags[p['dataset'],p['unit'],k]
            pbag[p['dataset'],p['unit'],k].append(b)
    assert all(len(v)==len(set(v)) for v in pbag.values())
    # Compare to already saved source/group detection counts, without outcome-based selection.
    canon=[r for r in old.read(INPUTS['source_summary']) if r['evidence']=='existing_canonical_marker' and r['field'] in GENES and r['layer']=='data' and r['dataset'] in ('GSE198750','GSE314596') and r['working_cluster'] in ('SNN_WORK_0','SNN_WORK_8')]
    assert len(canon)==32
    for r in canon:
        ids=[b for b,c in ctx.items() if c['dataset']==r['dataset'] and c['working_cluster']==r['working_cluster']]
        v=[vals[r['field']][b] for b in ids];q=detect_stats(v)
        assert q['n']==int(r['n']) and q['detected']==int(float(r['n_detected'])) and abs(q['mean_data']-float(r['mean']))<1e-10
    genes,hitrows,cellrows=[],[],[]
    for r in unit:
        ds,u=r['dataset'],r['unit'];orig=[bags[ds,u,k] for k in (0,8)]
        for scope in ('ORIGINAL','MATCHED'):
            ids=orig if scope=='ORIGINAL' else [pbag[ds,u,k] for k in (0,8)]
            for k,bb in zip((0,8),ids):
                hh=Counter(int(scores[b]['hits_activation_HLAII']) for b in bb)
                assert sum(hh.values())==len(bb)
                for h in range(9):hitrows.append(dict(dataset=ds,unit=u,scope=scope,state=k,hits=h,n_cells=hh[h],denominator=len(bb),fraction=hh[h]/len(bb) if bb else None))
                cellrows.append(dict(dataset=ds,unit=u,scope=scope,state=k,n=len(bb),zero=hh[0],one=hh[1],multi=sum(hh[h] for h in range(2,9)),
                    any_detected=sum(hh[h] for h in range(1,9)),existing_score_median=statistics.median(float(scores[b]['score_activation_HLAII']) for b in bb) if bb else None))
            for g in GENES:
                a,b=[detect_stats([vals[g][key] for key in bb]) for bb in ids]
                delta=Fraction(b['detected'],b['n'])-Fraction(a['detected'],a['n']) if a['n'] and b['n'] else None
                genes.append(dict(dataset=ds,unit=u,scope=scope,gene=g,n0=a['n'],n8=b['n'],detected0=a['detected'],detected8=b['detected'],
                    fraction0=a['fraction'],fraction8=b['fraction'],detection_delta_8_minus_0=float(delta) if delta is not None else None,detection_direction=sign(delta),
                    mean_data0=a['mean_data'],mean_data8=b['mean_data'],mean_data_delta_8_minus_0=b['mean_data']-a['mean_data'] if a['n'] and b['n'] else None,
                    balanced_subset=r['interpretation_subset']))
    summaries,unitbreadth,hit_summary=[],[],[]
    for ds in ('GSE198750','GSE314596'):
        us=[r for r in unit if r['dataset']==ds]
        masks={
            'ORIGINAL_ALL':('ORIGINAL',[r['unit'] for r in us if int(r['original_n0'])>0 and int(r['original_n8'])>0]),
            'ORIGINAL_MATCHABLE':('ORIGINAL',[r['unit'] for r in us if int(r['pairs'])>0]),
            'MATCHED_ALL':('MATCHED',[r['unit'] for r in us if int(r['pairs'])>0]),
            'MATCHED_BALANCED':('MATCHED',[r['unit'] for r in us if r['interpretation_subset']=='True'])}
        for scope,(phase,uu) in masks.items():
            gg=[r for r in genes if r['dataset']==ds and r['scope']==phase and r['unit'] in uu]
            tmp=[]
            for g in GENES:
                rr=[r for r in gg if r['gene']==g];assert len(rr)==len(uu)
                tmp.append(dict(dataset=ds,scope=scope,gene=g,units=len(uu),equal_unit_detection0=statistics.fmean(r['fraction0'] for r in rr),
                    equal_unit_detection8=statistics.fmean(r['fraction8'] for r in rr),mean_detection_delta=statistics.fmean(r['detection_delta_8_minus_0'] for r in rr),
                    units_g8_higher=sum(r['detection_direction']=='GROUP8_HIGHER' for r in rr),units_g0_higher=sum(r['detection_direction']=='GROUP0_HIGHER' for r in rr),units_tied=sum(r['detection_direction']=='TIED' for r in rr),
                    mean_data_delta=statistics.fmean(r['mean_data_delta_8_minus_0'] for r in rr)))
            positive=sum(max(0,r['mean_detection_delta']) for r in tmp)
            for row in tmp:row['share_of_positive_detection_excess']=max(0,row['mean_detection_delta'])/positive if positive else None
            summaries+=tmp
            for u in uu:
                rr=[r for r in gg if r['unit']==u]
                unitbreadth.append(dict(dataset=ds,scope=scope,unit=u,genes_g8_higher=sum(r['detection_direction']=='GROUP8_HIGHER' for r in rr),genes_g0_higher=sum(r['detection_direction']=='GROUP0_HIGHER' for r in rr),genes_tied=sum(r['detection_direction']=='TIED' for r in rr)))
            for k in (0,8):
                rr=[r for r in cellrows if r['dataset']==ds and r['scope']==phase and r['unit'] in uu and r['state']==k]
                hit_summary.append(dict(dataset=ds,scope=scope,state=k,units=len(rr),n=sum(r['n'] for r in rr),zero=sum(r['zero'] for r in rr),one=sum(r['one'] for r in rr),multi=sum(r['multi'] for r in rr),
                    equal_unit_any_fraction=statistics.fmean(r['any_detected']/r['n'] for r in rr),equal_unit_multi_fraction=statistics.fmean(r['multi']/r['n'] for r in rr)))
    for r in cellrows:
        rr=[x for x in genes if x['dataset']==r['dataset'] and x['unit']==r['unit'] and x['scope']==r['scope']]
        if not r['n']:continue
        counts=sum(x['detected'+str(r['state'])] for x in rr)
        assert counts==sum(h['hits']*h['n_cells'] for h in hitrows if all(h[k]==r[k] for k in ('dataset','unit','scope','state')))
    write('gene_availability',availability);write('unit_gene_evidence',genes);write('gene_direction_summary',summaries)
    write('unit_gene_breadth',unitbreadth);write('hit_distribution',hitrows);write('unit_cell_breadth',cellrows);write('source_hit_summary',hit_summary)
    from human_coronary_hlaii_gene_support01_extras import describe
    describe(ctx,scores,vals,unit,bags,pbag,INPUTS,write,old)
    after={k:old.digest(p) for k,p in INPUTS.items()};assert pre==after
    write('input_integrity',[dict(input=k,path=str(INPUTS[k]),sha256_before=pre[k],sha256_after=after[k],same=True) for k in pre])
    dump('complete.json',dict(status='NUMERIC DESCRIPTION COMPLETE / NO RESCORING',cells_checked=len(ctx),hits_reconciled=16323,
       canonical_rows=total,source_gene_checks=len(canon),fixed_pairs=len(pairs),protected_inputs=len(pre),
       no_expression_object_read=True,no_new_scores=True,no_pairing_change=True,utc=datetime.now(timezone.utc).isoformat()))
    print(json.dumps(dict(matched_genes=[r for r in summaries if r['scope']=='MATCHED_ALL'],matched_hits=[r for r in hit_summary if r['scope']=='MATCHED_ALL']),ensure_ascii=False))

if __name__=='__main__':
    import traceback
    OUT.mkdir(parents=True,exist_ok=True)
    with (ROOT/'logs'/(PREFIX+'.log')).open('a',encoding='utf-8') as log:
        log.write(datetime.now(timezone.utc).isoformat()+' START standard-library existing-table audit\n')
        try:main();log.write(datetime.now(timezone.utc).isoformat()+' COMPLETE no rescoring/rematching/model\n')
        except Exception:log.write(traceback.format_exc());raise
