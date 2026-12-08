"""Fixed descriptive co-detection audit of existing exports; no scoring/annotation update."""
import csv,gzip,hashlib,json,math,statistics,sys,shutil,traceback
from pathlib import Path
from collections import defaultdict,Counter
from datetime import datetime,timezone
import human_coronary_hlaii_gene_support01 as previous

ROOT=previous.ROOT;TASK='HUMAN-CORONARY-HLAII-CELL-LINEAGE-CHECK-01';PREFIX=TASK+'_v1'
OUT=ROOT/'results/HUMAN_CORONARY_HLAII_CELL_LINEAGE_CHECK_01_v1'
TABLES=ROOT/'results/tables';PLAN=ROOT/'reports/tasks'/(TASK+'_plan_v1.md')
HLA=('HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1')
T=('CD3D','CD3E','TRAC');CD8=('CD8A','CD8B')
MYE=('LST1','LYZ','CD68','S100A8','S100A9');GD=('TRDC','TRGC1','TRGC2')
NK=('NKG7','GNLY','KLRD1','FCGR3A','KLRF1','NCAM1','NCR1')
EXTRA=('CD247','FCER1G','TYROBP','CTSS','CD4','SLC4A10','ZBTB16')
GENES=tuple(dict.fromkeys(HLA+T+CD8+MYE+GD+NK+EXTRA))
INPUTS={k:previous.INPUTS[k] for k in ('values','export_manifest','features','source_features','library_features','context','scores','dictionary','pairs','pair_freeze','unit_sensitivity','cell_annotations','group_annotations')}
INPUTS.update(old_hla=TABLES/'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_component_hit_summary.csv',old_genes=TABLES/'HUMAN-CORONARY-HLAII-GENE-SUPPORT-01_v1_unit_gene_evidence.csv',plan=PLAN,script=Path(__file__).resolve(),parent_script=Path(previous.__file__).resolve())
def digest(p):return previous.old.digest(p)
def read(p):return previous.old.read(p)
def dump(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def write(name,rows):
    p=TABLES/(PREFIX+'_'+name+'.csv');assert not p.exists(),str(p)
    assert rows
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows({k:'NA' if v is None else v for k,v in r.items()} for r in rows)
def classify(d):
    th=sum(d[g]>0 for g in T);ch=sum(d[g]>0 for g in CD8);mh=sum(d[g]>0 for g in MYE)
    gd=d['TRDC']>0 and (d['TRGC1']>0 or d['TRGC2']>0);nk=sum(d[g]>0 for g in NK)>=2
    warning=mh>=2 or gd
    if warning:layer='T_SUPPORTED_WITH_ALTERNATE_RNA_WARNING' if th>=2 else 'LIMITED_T_WITH_ALTERNATE_RNA_WARNING'
    elif th>=2 and ch:layer='T_CD8_SUPPORTED_NO_COHERENT_ALTERNATE_DETECTED'
    elif th>=2:layer='T_SUPPORTED_CD8_NOT_DETECTED'
    else:layer='LIMITED_T_NK_CONTEXT' if nk else 'LIMITED_T_OTHER'
    return dict(t_core_detected=th,cd8_detected=ch,myeloid_panel_detected=mh,gamma_delta_codetection=gd,nk_context=nk,alternate_rna_warning=warning,evidence_layer=layer)
def clean(r):return r['evidence_layer']=='T_CD8_SUPPORTED_NO_COHERENT_ALTERNATE_DETECTED'
def frac(a,b):return a/b if b else None
def med(v):return statistics.median(v) if v else None
def preflight():
    OUT.mkdir(parents=True,exist_ok=True)
    d=dict.fromkeys(GENES,0)
    assert classify(d)['evidence_layer']=='LIMITED_T_OTHER'
    for g in ('CD3D','TRAC','CD8B','NKG7','GNLY'):d[g]=1
    assert clean(classify(d)) and classify(d)['nk_context']
    d['TYROBP']=1;d['CTSS']=1;assert clean(classify(d))
    d['LYZ']=1;assert clean(classify(d))
    d['LST1']=1;assert classify(d)['evidence_layer']=='T_SUPPORTED_WITH_ALTERNATE_RNA_WARNING'
    d=dict.fromkeys(GENES,0);d['TRGC1']=1;assert not classify(d)['gamma_delta_codetection']
    d['TRDC']=1;assert classify(d)['gamma_delta_codetection']
    d=dict.fromkeys(GENES,0);d['CD3D']=1;d['TRAC']=1
    assert classify(d)['evidence_layer']=='T_SUPPORTED_CD8_NOT_DETECTED'
    assert frac(0,0) is None and frac(0,3)==0 and med([]) is None
    dump('environment_preflight.json',dict(status='PASS',synthetic_tests=9,python=sys.version,dependencies='stdlib',workers=1,threads=1,memory_budget_MB=512,plan_sha=digest(PLAN),script_sha=digest(Path(__file__)),real_data_read=False))
    print('PREFLIGHT PASS')
def run():
    pf=json.loads((OUT/'environment_preflight.json').read_text());assert pf['status']=='PASS' and pf['plan_sha']==digest(PLAN) and pf['script_sha']==digest(Path(__file__))
    assert not (OUT/'numeric_complete.json').exists()
    pre={k:digest(p) for k,p in INPUTS.items()};dump('input_pre.json',pre)
    for name in ('PROJECT_CURRENT.md','STATUS.md'):shutil.copy2(ROOT/name,OUT/(name+'.before'))
    mf=json.loads(INPUTS['export_manifest'].read_text());assert pre['values']==mf['export']['sha256']
    assert pre['pairs']==json.loads(INPUTS['pair_freeze'].read_text())['sha256']
    ctx=previous.old.unique_index(read(INPUTS['context']),'barcode');scores=previous.old.unique_index(read(INPUTS['scores']),'barcode')
    assert len(ctx)==16323 and ctx.keys()==scores.keys()
    feature=previous.old.unique_index(read(INPUTS['features']),'gene');coverage=previous.old.unique_index(read(INPUTS['source_features']),'gene')
    for g in GENES:
        assert feature[g]['feature_present']=='TRUE'
        for ds in ('GSE198750','GSE314596'):assert coverage[g][ds+'_slim']=='TRUE' and coverage[g]['CD8_five']=='TRUE'
    libraries=[r for r in read(INPUTS['library_features']) if r['dataset']=='GSE198750' and r['assigned_rowname'] in GENES]
    assert all(r['retained_after_loader']=='TRUE' for r in libraries)
    units=read(INPUTS['unit_sensitivity']);eligible={(r['dataset'],r['unit']) for r in units if int(r['original_n0'])>0 and int(r['original_n8'])>0}
    def key(r):return (r['dataset'],r['donor_id'] if r['dataset']=='GSE198750' else r['sample_batch'])
    selected={b:r for b,r in ctx.items() if key(r) in eligible and r['working_cluster'] in ('SNN_WORK_0','SNN_WORK_8')}
    values={b:{} for b in selected};total=0
    with gzip.open(INPUTS['values'],'rt',encoding='utf-8-sig',newline='') as f:
        for x in csv.DictReader(f):
            total+=1;b=x['barcode'];g=x['gene']
            if b not in values or g not in GENES:continue
            assert g not in values[b]
            c,d=float(x['counts']),float(x['data']);assert c.is_integer() and c>=0 and math.isfinite(d) and d>=0 and (c>0)==(d>0)
            values[b][g]=(int(c),d)
    assert total==mf['export']['rows'] and all(set(v)==set(GENES) for v in values.values())
    pairs=read(INPUTS['pairs']);assert len(pairs)==234
    pair_by={}
    for i,p in enumerate(pairs):
        for state in (0,8):
            b=p['barcode_group'+str(state)];assert b in selected and b not in pair_by
            assert key(ctx[b])==(p['dataset'],p['unit']) and ctx[b]['working_cluster']==f'SNN_WORK_{state}'
            pair_by[b]=i
    cell=[]
    for b,c in selected.items():
        counts={g:values[b][g][0] for g in GENES};r=dict(barcode=b,dataset=c['dataset'],unit=key(c)[1],unit_semantics='VERIFIED_DONOR' if c['dataset']=='GSE198750' else 'WORKING_SAMPLE_NOT_VERIFIED_DONOR',sample_batch=c['sample_batch'],state=int(c['working_cluster'].rsplit('_',1)[1]),frozen_pair_id=pair_by.get(b),in_fixed_matched=b in pair_by,HLA_detected=sum(counts[g]>0 for g in HLA),nCount_RNA=float(scores[b]['nCount_RNA']),nFeature_RNA=float(scores[b]['nFeature_RNA']))
        r.update(classify(counts));r.update({g+'_count':counts[g] for g in GENES});r.update({g+'_data':values[b][g][1] for g in HLA})
        for field in ('in_candidate127','in_supporting473','scrublet_score_available','scrublet_high_gt_0_2','scrublet_score'):r[field]=c[field] if c[field] not in ('','NA') else None
        for field in ('NK_like_boundary_reviewed_v1','lineage_resolution_reviewed_v1','main_rule_confounder_flag'):r['historical_'+field]=scores[b][field]
        cell.append(r)
    idx={r['barcode']:r for r in cell}
    bags=defaultdict(list)
    for r in cell:
        bags['ORIGINAL_ALL',r['dataset'],r['unit'],r['state']].append(r)
        if r['in_fixed_matched']:bags['MATCHED_ALL',r['dataset'],r['unit'],r['state']].append(r)
    def summarize(rr):
        hh=[r for r in rr if r['HLA_detected']>=2];counts=sum(sum(r[g+'_count'] for g in HLA) for r in rr)
        return dict(n=len(rr),HLA_multi=len(hh),HLA_multi_fraction=frac(len(hh),len(rr)),HLA_UMIs=counts,t_cd8_supported=sum(clean(r) for r in rr),HLA_multi_t_cd8_supported=sum(clean(r) for r in hh),HLA_multi_alternate_warning=sum(r['alternate_rna_warning'] for r in hh),HLA_multi_t_only=sum(r['evidence_layer']=='T_SUPPORTED_CD8_NOT_DETECTED' for r in hh),median_nCount=med([r['nCount_RNA'] for r in rr]),median_nFeature=med([r['nFeature_RNA'] for r in rr]))
    unitrows=[];layers=[];contrib=[]
    for (scope,ds,u,st),rr in sorted(bags.items()):
        common=dict(scope=scope,dataset=ds,unit=u,state=st);unitrows.append(common|summarize(rr))
        for layer in sorted({r['evidence_layer'] for r in rr}):
            sub=[r for r in rr if r['evidence_layer']==layer];layers.append(common|dict(evidence_layer=layer)|summarize(sub))
            for g in HLA:
                det=sum(r[g+'_count']>0 for r in sub);tdet=sum(r[g+'_count']>0 for r in rr)
                umi=sum(r[g+'_count'] for r in sub);tumi=sum(r[g+'_count'] for r in rr)
                data=sum(r[g+'_data'] for r in sub);tdata=sum(r[g+'_data'] for r in rr)
                contrib.append(common|dict(evidence_layer=layer,gene=g,n=len(sub),detected=det,total_detected=tdet,detected_share=frac(det,tdet),UMIs=umi,total_UMIs=tumi,UMI_share=frac(umi,tumi),data_sum=data,total_data_sum=tdata,data_share=frac(data,tdata)))
    sources=[];source_layers=[];source_gene=[]
    for scope,ds,st in sorted({(k[0],k[1],k[3]) for k in bags}):
        rr=[r for k,v in bags.items() if (k[0],k[1],k[3])==(scope,ds,st) for r in v];common=dict(scope=scope,dataset=ds,state=st)
        ur=[u for u in unitrows if (u['scope'],u['dataset'],u['state'])==(scope,ds,st)]
        hh=sum(u['HLA_multi'] for u in ur)
        sources.append(common|dict(units=len(ur),units_with_HLA_multi=sum(u['HLA_multi']>0 for u in ur),units_with_TCD8_HLA_multi=sum(u['HLA_multi_t_cd8_supported']>0 for u in ur),max_unit_HLA_multi_share=frac(max(u['HLA_multi'] for u in ur),hh))|summarize(rr))
        for layer in sorted({r['evidence_layer'] for r in rr}):source_layers.append(common|dict(evidence_layer=layer)|summarize([r for r in rr if r['evidence_layer']==layer]))
        for g in HLA:
            for category in ('TCD8_SUPPORTED','ALTERNATE_WARNING','OTHER_UNRESOLVED'):
                sub=[r for r in rr if ('TCD8_SUPPORTED' if clean(r) else 'ALTERNATE_WARNING' if r['alternate_rna_warning'] else 'OTHER_UNRESOLVED')==category]
                source_gene.append(common|dict(gene=g,category=category,n=len(sub),detected=sum(r[g+'_count']>0 for r in sub),all_detected=sum(r[g+'_count']>0 for r in rr),UMIs=sum(r[g+'_count'] for r in sub),all_UMIs=sum(r[g+'_count'] for r in rr),data_sum=sum(r[g+'_data'] for r in sub),all_data_sum=sum(r[g+'_data'] for r in rr)))
    pairdiag=[]
    for ds,u in sorted({(p['dataset'],p['unit']) for p in pairs}):
        ps=[p for p in pairs if (p['dataset'],p['unit'])==(ds,u)];kept=[p for p in ps if all(clean(idx[p['barcode_group'+str(s)]]) for s in (0,8))]
        for g in HLA:
            row=dict(dataset=ds,unit=u,gene=g,original_pairs=len(ps),both_TCD8_no_warning_pairs=len(kept))
            for label,pp in [('original',ps),('both_TCD8',kept)]:
                for s in (0,8):row[label+'_detected'+str(s)]=sum(idx[p['barcode_group'+str(s)]][g+'_count']>0 for p in pp) if pp else None
                row[label+'_delta_8_minus_0']=frac(row[label+'_detected8']-row[label+'_detected0'],len(pp)) if pp else None
            pairdiag.append(row)
    # Reconcile old results, independent of the new descriptive evidence layers.
    old_hits=[r for r in read(INPUTS['old_hla']) if r['part']=='HLA_four' and r['scope'] in ('ORIGINAL_ALL','MATCHED_ALL')]
    for o in old_hits:
        s=next(r for r in sources if (r['scope'],r['dataset'],r['state'])==(o['scope'],o['dataset'],int(o['state'])))
        assert s['n']==int(o['n']) and s['HLA_multi']==int(o['multi'])
    gene_checks=0
    for o in read(INPUTS['old_genes']):
        if o['gene'] not in HLA:continue
        scope={'ORIGINAL':'ORIGINAL_ALL','MATCHED':'MATCHED_ALL'}[o['scope']]
        for s in (0,8):
            rr=bags.get((scope,o['dataset'],o['unit'],s),[])
            if not rr:continue
            assert len(rr)==int(o['n'+str(s)]) and sum(r[o['gene']+'_count']>0 for r in rr)==int(o['detected'+str(s)])
            gene_checks+=1
    for common,rr in bags.items():
        sub=[r for r in layers if (r['scope'],r['dataset'],r['unit'],r['state'])==common]
        assert sum(r['n'] for r in sub)==len(rr) and sum(r['HLA_multi'] for r in sub)==sum(r['HLA_detected']>=2 for r in rr)
    write('cell_evidence',cell);write('unit_evidence',unitrows);write('unit_layer_evidence',layers);write('unit_gene_contribution',contrib);write('source_evidence',sources);write('source_layer_evidence',source_layers);write('source_gene_contribution',source_gene);write('fixed_pair_diagnostic',pairdiag)
    after={k:digest(p) for k,p in INPUTS.items()};assert after==pre
    write('input_integrity',[dict(name=k,path=str(INPUTS[k]),sha256=pre[k],post_sha256=after[k],unchanged=True) for k in pre])
    receipt=dict(status='DESCRIPTIVE_AUDIT_COMPLETE',cells=len(cell),matched_cells=len(pair_by),gene_count=len(GENES),source_value_rows=total,previous_gene_checks=gene_checks,old_source_checks=len(old_hits),protected_inputs=len(pre),new_scores=False,new_clinical_tests=False,membership_changed=False)
    dump('numeric_complete.json',receipt);print(json.dumps(sources,ensure_ascii=False,indent=2))

if __name__=='__main__':
    OUT.mkdir(parents=True,exist_ok=True)
    with (ROOT/'logs'/(PREFIX+'.log')).open('a',encoding='utf-8') as log:
        log.write(datetime.now(timezone.utc).isoformat()+' '+sys.argv[1]+' START\n')
        try:
            if sys.argv[1]=='preflight':preflight()
            elif sys.argv[1]=='run':run()
            else:raise ValueError('unknown mode')
            log.write(datetime.now(timezone.utc).isoformat()+' COMPLETE\n')
        except Exception:log.write(traceback.format_exc());raise
