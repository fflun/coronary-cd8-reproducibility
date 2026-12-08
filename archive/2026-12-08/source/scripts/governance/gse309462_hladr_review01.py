"""Independent standard-library arithmetic and key review; no matrix access."""
import json,csv,math,statistics,itertools,hashlib,collections,shutil,datetime
from pathlib import Path
from fractions import Fraction
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01'
RUN=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01'
R=RUN/'remote_final';checks=[]
def rd(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def test(n,ok):assert ok,n;checks.append(dict(test=n,status='PASS'))
def tstat(a,b):
 d=statistics.mean(a)-statistics.mean(b);v=statistics.variance(a)/len(a)+statistics.variance(b)/len(b)
 return d/math.sqrt(v) if v else (0. if d==0 else math.copysign(math.inf,d))
cfg=js(R/'config.json');summary=js(R/'numeric_summary.json');test('remote_exit',js(R/'science_exit.json')['exit']==0)
q=rd(R/'quality_cells.csv');qmap={r['canonical_cell_key']:r for r in q};test('unique_quality_keys',len(qmap)==len(q)==1437)
cells=[]
for e in cfg['eligibility']:
 if not e['include_ge3']:continue
 rr=rd(R/'patients'/e['sample']/'HLA_DRB1_cells.csv');cells+=rr
 test(e['sample']+'_n',len(rr)==e['n_memory']+e['n_cytotoxic'])
 test(e['sample']+'_key_fields',all(all(r[k]==qmap[r['canonical_cell_key']][k] for k in qmap[r['canonical_cell_key']]) for r in rr))
 test(e['sample']+'_state_counts',collections.Counter(r['old_state'] for r in rr)=={'MEMORY_ONLY':e['n_memory'],'CYTOTOXIC_ONLY':e['n_cytotoxic']})
 test(e['sample']+'_count_and_flag',all(int(r['HLA_DRB1_UMI'])>=0 and (r['detected']=='True')==(int(r['HLA_DRB1_UMI'])>0) for r in rr))
 test(e['sample']+'_normalization',all(abs(float(r['log1p_CP10k'])-math.log1p(int(r['HLA_DRB1_UMI'])*10000/int(r['total_UMI'])))<1e-12 for r in rr))
test('no_Sample10',not any(r['sample']=='Sample10' for r in cells))
cellmap={r['canonical_cell_key']:r for r in cells};test('all_cells_keys',set(cellmap)==set(qmap) and len(cellmap)==len(cells))
matched=collections.defaultdict(set)
for p in rd(R/'depth_pairs.csv'):
 s=p['sample'];a=cellmap[p['memory_key']];b=cellmap[p['cytotoxic_key']]
 test('pair_'+str(len(checks)),a['sample']==b['sample']==s and a['old_state']=='MEMORY_ONLY' and b['old_state']=='CYTOTOXIC_ONLY' and p['memory_key'] not in matched[s] and p['cytotoxic_key'] not in matched[s] and abs(float(p['delta_logUMI_SD']))<=.25 and abs(float(p['delta_lognFeature_SD']))<=.25)
 matched[s].update([p['memory_key'],p['cytotoxic_key']])
end={};groups={}
for r in rd(R/'patient_endpoints.csv'):
 s=r['sample'];mode=r['mode'];groups[s]=r['group'];cc=[x for x in cells if x['sample']==s and (mode=='original' or x['canonical_cell_key'] in matched[s])]
 f={}
 for state,prefix in [('MEMORY_ONLY','memory'),('CYTOTOXIC_ONLY','cytotoxic')]:
  vv=[x for x in cc if x['old_state']==state];n=len(vv);k=sum(int(x['HLA_DRB1_UMI'])>0 for x in vv)
  test(s+mode+prefix,int(r[prefix+'_n'])==n and int(r[prefix+'_detected'])==k)
  f[prefix]=Fraction(k,n) if n else None
 d=100*(f['cytotoxic']-f['memory']) if all(v is not None for v in f.values()) else None
 test(s+mode+'_delta',(r['delta']=='NA' and d is None) or (d is not None and abs(float(d)-float(r['delta']))<1e-10))
 end[(s,mode)]=d
for r in rd(R/'comparison_results.csv'):
 ids=r['patients'].split(';') if r['patients'] else [];mode='depth_matched' if r['branch'].startswith('depth') and not r['branch'].endswith('_original') else 'original'
 a=[end[(s,mode)] for s in ids if groups[s]=='symptomatic'];b=[end[(s,mode)] for s in ids if groups[s]=='asymptomatic']
 test(r['branch']+'_group_n',len(a)==int(r['n_sym']) and len(b)==int(r['n_asym']))
 if r['D']!='NA':test(r['branch']+'_effect',abs(float(sum(a)/len(a)-sum(b)/len(b))-float(r['D']))<1e-10)
main=[e['sample'] for e in cfg['eligibility'] if e['include_ge5']];a=[float(end[(s,'original')]) for s in main if groups[s]=='symptomatic'];b=[float(end[(s,'original')]) for s in main if groups[s]=='asymptomatic']
vals=a+b;obs=abs(tstat(a,b));extreme=0
for ix in itertools.combinations(range(10),5):
 aa=[vals[i] for i in ix];bb=[vals[i] for i in range(10) if i not in ix];extreme+=abs(tstat(aa,bb))>=obs-1e-10
test('pure_python_primary_P',abs(extreme/252-summary['primary']['P'])<1e-12)
loo=rd(R/'leave_one_patient_out.csv')
for r in loo:
 ids=[s for s in main if s!=r['omitted']];aa=[end[(s,'original')] for s in ids if groups[s]=='symptomatic'];bb=[end[(s,'original')] for s in ids if groups[s]=='asymptomatic']
 test('LOO_'+r['omitted'],abs(float(sum(aa)/len(aa)-sum(bb)/len(bb))-float(r['D']))<1e-10)
events=[json.loads(line) for line in (R/'execution.jsonl').read_text().splitlines()]
test('matching_before_target',next(i for i,e in enumerate(events) if e['event']=='QUALITY_MATCH_LOCKED_BEFORE_HLA')<next(i for i,e in enumerate(events) if e['event']=='HLA_EXTRACTION_START'))
for r in js(R/'depth_freeze.json')['files']:test('depth_freeze_'+r['file'],sha(R/r['file'])==r['sha256'])
with (RUN/'independent_review.json').open('x',encoding='utf-8') as f:json.dump(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='PASS',checks=checks,n_checks=len(checks),primary_extreme=extreme,permutations=252,new_expression_read=False),f,indent=2)
for name in ['patient_endpoints','comparison_results','leave_one_patient_out','depth_coverage','depth_pairs','primary_permutations']:
 dest=ROOT/'results/tables'/f'{TASK}_{name}_v1.csv';assert not dest.exists();shutil.copyfile(R/(name+'.csv'),dest)
for name in ['patient_state_gap','effect_sensitivity']:
 dest=ROOT/'results/figures'/f'{TASK}_{name}_v1.png';assert not dest.exists();shutil.copyfile(R/(name+'.png'),dest)
print(json.dumps(dict(checks=len(checks),primary=summary['primary'],LOO_range=summary['LOO_range'],robustness=summary['robustness'])))
