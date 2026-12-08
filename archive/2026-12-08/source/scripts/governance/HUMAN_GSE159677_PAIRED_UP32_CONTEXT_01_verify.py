"""Independent arithmetic implementation: Python stdlib, no executor import or numpy."""
import csv, json, math, statistics as st, hashlib
from pathlib import Path
from collections import defaultdict
from datetime import datetime, timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE159677_PAIRED_UP32_CONTEXT_01_v1/run01'
TAB=ROOT/'results/tables'; P='HUMAN-GSE159677-PAIRED-UP32-CONTEXT-01_v1_'
RP='HUMAN-GSE159677-UP32-READINESS-01_v1_';MP='HUMAN-GSE159677-PAIRED-MEMORY-PROGRAM-01_v1_'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
checks=0;max_error=0.
def close(a,b):
    global checks,max_error
    a=float(a);b=float(b);e=abs(a-b);max_error=max(max_error,e)
    assert math.isclose(a,b,rel_tol=1e-11,abs_tol=1e-12),(a,b)
    checks+=1
def check(a):
    global checks
    assert a;checks+=1
def q(values,p):
    a=sorted(values);x=(len(a)-1)*p;i=math.floor(x);j=math.ceil(x)
    return a[i]+(x-i)*(a[j]-a[i])
genes=defaultdict(list)
for r in read(TAB/(RP+'program_gene_freeze.csv')):genes[r['program']].append(r['gene'])
programs=['UP32_unique','UP32_nonoverlap','cytotoxic4']
raw=read(ROOT/'results/HUMAN_GSE159677_UP32_READINESS_01_v1/fixed_CD8_program_counts.csv')
saved=read(TAB/(P+'cell_scores.csv'))
memory={r['barcode']:r for r in read(TAB/(MP+'cell_memory_scores.csv'))}
bounds={(r['patient'],r['field']):(float(r['common_lower']),float(r['common_upper'])) for r in read(TAB/(MP+'depth_ranges.csv'))}
check(len(raw)==len(saved)==len({r['barcode'] for r in raw})==6450)
groups=defaultdict(list); features=defaultdict(list)
for a,b in zip(raw,saved):
    for key in ['barcode','patient','tissue','GSM','final_low_level_celltypes','counts_total','nFeature']:
        check(a[key]==b[key])
    total=float(a['counts_total']);scores={};det={}
    for p in programs:
        vals=[math.log1p(10000*float(a[g])/total) for g in genes[p]]
        scores[p]=math.fsum(vals)/len(vals);det[p]=sum(float(a[g])>0 for g in genes[p])
        close(scores[p],b[p]);close(det[p],b[p+'_detected'])
        if p=='UP32_unique':
            for gene,v in zip(genes[p],vals):features[gene].append((v,float(a[gene])>0))
    close(memory[a['barcode']]['memory_score'],b['memory8_reused'])
    inside=all(bounds[(a['patient'],f)][0]<=float(a[f])<=bounds[(a['patient'],f)][1] for f in ['counts_total','nFeature'])
    check(inside==(b['in_fixed_depth_overlap']=='True'))
    for mode in ['unrestricted']+(['fixed_depth_overlap'] if inside else []):
        for state in ['all_CD8',a['final_low_level_celltypes']]:
            groups[(mode,state,a['patient'],a['tissue'])].append((scores,det,total,float(a['nFeature'])))
paired=read(TAB/(P+'paired_patient.csv')); computed={}
for r in paired:
    a=groups[(r['mode'],r['state'],r['patient'],'PA')];b=groups[(r['mode'],r['state'],r['patient'],'AC')]
    check(len(a)==int(r['PA_n']) and len(b)==int(r['AC_n']))
    eligible=len(a)>=20 and len(b)>=20;check(eligible==(r['eligible']=='True'))
    pa=st.median(x[0][r['program']] for x in a);ac=st.median(x[0][r['program']] for x in b)
    close(pa,r['PA_median']);close(ac,r['AC_median'])
    if eligible:
        close(ac-pa,r['D']);computed[(r['mode'],r['state'],r['program'],r['patient'])]=ac-pa
    else:check(r['D']=='NA')
for r in read(TAB/(P+'group_summary.csv')):
    vals=[v for k,v in computed.items() if k[:3]==(r['mode'],r['state'],r['program'])]
    check(len(vals)==int(r['n_eligible_patients']))
    check(sum(v>0 for v in vals)==int(r['up']) and sum(v<0 for v in vals)==int(r['down']))
    if len(vals)==3:
        close(st.mean(vals),r['equal_patient_mean_D']);close(st.median(vals),r['median_D']);close(min(vals),r['min_D']);close(max(vals),r['max_D'])
    else:check(all(r[c]=='NA' for c in ['equal_patient_mean_D','median_D','min_D','max_D']))
for r in read(TAB/(P+'tissue_scores.csv')):
    a=groups[(r['mode'],r['state'],r['patient'],r['tissue'])];v=[x[0][r['program']] for x in a]
    close(len(a),r['n']);close(st.median(v),r['median']);close(q(v,.25),r['q25']);close(q(v,.75),r['q75'])
    close(st.mean(v),r['mean']);close(sum(x==0 for x in v)/len(v),r['zero_fraction'])
    close(st.median(x[1][r['program']] for x in a),r['median_detected_genes'])
    close(st.median(x[2] for x in a),r['counts_median']);close(st.median(x[3] for x in a),r['nFeature_median'])
for r in read(TAB/(P+'leave_one_patient_out.csv')):
    vals=[v for k,v in computed.items() if k[:3]==('unrestricted','all_CD8','UP32_unique') and k[3]!=r['omitted_patient']]
    check(len(vals)==2);close(st.mean(vals),r['mean_D'])
for r in read(TAB/(P+'depth_coverage_same_patient_baseline.csv')):
    if r['eligible']=='True':close(computed[('unrestricted',r['state'],r['program'],r['patient'])],r['same_patient_unrestricted_D'])
    else:check(r['same_patient_unrestricted_D']=='NA')
for r in read(TAB/(P+'state_composition.csv')):
    n=len(groups[(r['mode'],r['state'],r['patient'],r['tissue'])]);tot=len(groups[(r['mode'],'all_CD8',r['patient'],r['tissue'])])
    close(n,r['n']);close(tot,r['total_CD8']);close(n/tot,r['fraction'])
for r in read(TAB/(P+'minimum50_identity_check.csv')):check(int(r['PA_n'])>=50 and int(r['AC_n'])>=50 and r['identical_to_primary_patient_set']=='True')
means={g:st.mean(x[0] for x in a) for g,a in features.items()}
for r in read(TAB/(P+'pooled_gene_contribution_no_disease_test.csv')):
    gene=r['gene'];close(means[gene],r['mean_log_expression']);close(means[gene]/246,r['mean_score_contribution'])
    close(means[gene]/math.fsum(means.values()),r['share_of_pooled_mean_score']);close(sum(x[1] for x in features[gene]),r['detected_cells'])
check(sum(v==0 for v in means.values())==29)
pre=json.loads((RUN/'protected_inputs_pre.json').read_text(encoding='utf-8'))
for r in pre:
    path=ROOT/r['path'];check(path.stat().st_size==r['bytes'] and hashlib.sha256(path.read_bytes()).hexdigest()==r['sha256'])
receipt=dict(status='PASS',time=datetime.now(timezone.utc).isoformat(),assertions=checks,max_abs_numeric_error=max_error,
    implementation='stdlib csv/math.log1p/math.fsum/statistics; no main script or numpy import',
    coverage='all 6450 cells x three new scores; pairing; NA; all tissue/group summaries; depth masks/baselines; LOO; composition; pooled gene contributions; input hashes',
    independent_external_audit=False,scientific_method_changed=False)
(RUN/'independent_arithmetic_QA.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
print(json.dumps(receipt,indent=2))
