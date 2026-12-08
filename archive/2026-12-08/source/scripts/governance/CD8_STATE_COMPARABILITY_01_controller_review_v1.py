"""Independent, CSV-only acceptance of the descriptive final02 package.
No executor imports, expression scoring, RDS, network, or state selection.
"""
from pathlib import Path
from collections import Counter
import hashlib, json, math
from datetime import datetime, timezone
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01'
FINAL = RUN/'final02'
OUT = ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/controller_review_v1'
CHECKS = []
def rd(p):
    return pd.read_csv(ROOT/p if not Path(p).is_absolute() else p, dtype=str,
                       encoding='utf-8-sig', keep_default_na=False)
def js(p): return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''): h.update(block)
    return h.hexdigest()
def ck(name, value, detail=''):
    CHECKS.append(dict(check=name, passed=bool(value), detail=str(detail)))
def truth(x): return str(x).lower() in ('true','1')
def close(a,b): return math.isclose(float(a),float(b),rel_tol=1e-11,abs_tol=1e-12)
def counts(values): return dict(Counter(str(x) for x in values))
def num(x): return int(float(x))

manifests = [RUN/'shared/output_manifest.json',FINAL/'shared/output_manifest.json']
for manifest in manifests:
    m=js(manifest); paths=[a['path'] for a in m['files']]
    ck(str(manifest.relative_to(ROOT))+' unique', len(paths)==len(set(paths)))
    for a in m['files']:
        p=ROOT/a['path']
        ck('manifest '+a['path'],p.exists() and p.stat().st_size==a['bytes'] and sha(p)==a['sha256'])
    if manifest == manifests[-1]:
        actual={p.relative_to(ROOT).as_posix() for p in FINAL.rglob('*') if p.is_file() and p!=manifest}
        ck('final tree exact coverage', actual=={x for x in paths if x.startswith(FINAL.relative_to(ROOT).as_posix()+'/')})
for folder in (RUN,FINAL):
    for a in js(folder/'shared/input_pre_post.json'):
        ck('execution pre-post '+a['path'],a.get('unchanged') is True and a['sha256']==a['post_sha256'])
        if a['path'] != 'PROJECT_CURRENT.md':
            ck('current input '+a['path'],sha(ROOT/a['path'])==a['post_sha256'])
    qc=rd(folder/'shared/QC.csv')
    ck('QC no failures '+folder.name,set(qc.status)=={'PASS'},len(qc))

hp=rd('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')
hu=rd('results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/resume02/tables/cell_source_overlay.csv')
mp=rd('results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/delivery/tables/per_cell_reference_map.csv')
for species,n,k,source,key,cl,co,lab in [
    ('human',16323,11,hp,'barcode','cluster','dataset','author_label'),
    ('mouse',1757,8,mp,'cell_key','original_cluster','original_cohort','refmap01_author_label')]:
    d=FINAL/species;c=rd(d/'cell_key_crosswalk.csv');s=rd(d/'sample_comparability.csv')
    ov=rd(d/'all_cluster_state_overview.csv');pc=rd(d/'protein_evidence_coverage.csv')
    ck(species+' barcode sequence/source',len(c)==n and c.cell_key.is_unique and c.cell_key.tolist()==source[key].tolist())
    for new,old in [('cluster',cl),('cohort',co),('reference_label',lab)]: ck(species+' exact '+new,c[new].tolist()==source[old].tolist())
    ck(species+' cluster coverage',len(ov)==k and set(ov.cluster)==set(c.cluster))
    ck(species+' sample registry',s.sample_key.is_unique and len(s)==(54 if species=='human' else 29))
    sets={'candidate127':127,'supporting473':473,'reference_TPEX':18} if species=='human' else {'broad315':315,'context15':15,'joint13':13,'historical_KEEP70':70,'reference_Tpex':2,'gamma_review95':95}
    for field,total in sets.items(): ck(species+' '+field,sum(c[field].map(truth))==total)
    if species=='human':
        ck('human sample crosswalk',c.sample_key.tolist()==hu.source_unit_key.tolist())
        for a,b in [('candidate127','reviewed_in_candidate127'),('supporting473','reviewed_in_supporting473')]: ck('human membership exact '+a,c[a].map(truth).tolist()==hu[b].map(truth).tolist())
    else:
        ck('mouse unit exact',c.sample_key.tolist()==(mp.original_cohort+'::'+mp.original_registered_unit).tolist())
        for a,b in [('broad315','layer_L2_memory_preserving_exploratory'),('context15','layer_L3_memory_checkpoint_context'),('joint13','layer_old_joint_unchanged')]: ck('mouse exact '+a,c[a].map(truth).tolist()==mp[b].map(truth).tolist())
    cs=Counter(zip(c.cluster,c.sample_key));cr=Counter(zip(c.cluster,c.reference_label));sn=Counter(c.sample_key);cn=Counter(c.cluster)
    for r in s.to_dict('records'):
        sub=c[c.sample_key==r['sample_key']];den=num(r['n_CD8'])
        ck(species+' sample denominator '+r['sample_key'],den==len(sub))
        for field,col in [('original_cluster_counts_json','cluster'),('reference_label_counts_json','reference_label')]: ck(species+' '+field+' '+r['sample_key'],jsval:=json.loads(r[field])==counts(sub[col]))
        for field in sets:
            nn=sum(sub[field].map(truth));value=r['proportion_'+field]
            ck(species+' sample membership '+r['sample_key']+' '+field,num(r['n_'+field])==nn and (value=='NA' if den==0 else close(value,nn/den)))
    for r in rd(d/'cluster_by_sample.csv').to_dict('records'):
        expected=cs[r['cluster'],r['sample_key']];den=sn[r['sample_key']]
        ck(species+' long sample '+r['cluster']+' '+r['sample_key'],num(r['n'])==expected and num(r['sample_CD8_n'])==den and close(r['fraction_of_cluster'],expected/cn[r['cluster']]) and (r['fraction_of_sample_CD8']=='NA' if not den else close(r['fraction_of_sample_CD8'],expected/den)))
    for r in rd(d/'cluster_by_reference_label.csv').to_dict('records'):
        ck(species+' long reference '+r['cluster']+' '+r['reference_label'],num(r['n'])==cr[r['cluster'],r['reference_label']] and close(r['fraction_of_cluster'],cr[r['cluster'],r['reference_label']]/cn[r['cluster']]))
    for r in ov.to_dict('records'):
        sub=c[c.cluster==r['cluster']]
        ck(species+' overview '+r['cluster'],num(r['n_CD8'])==len(sub) and json.loads(r['reference_label_counts_json'])==counts(sub.reference_label) and json.loads(r['sample_counts_json'])==counts(sub.sample_key) and close(r['largest_sample_fraction'],max(Counter(sub.sample_key).values())/len(sub)))
    for r in rd(d/'proposed_comparisons.csv').to_dict('records'):
        ck(species+' proposed only '+r.get('route',r.get('contrast_id','')),not truth(r['execution_authorized']))
        keys=json.loads(r['contrast_eligible_sample_keys_json']) if r['contrast_eligible_sample_keys_json'] not in ('','NA') else []
        if keys:
            sub=s[s.sample_key.isin(keys)]
            ck(species+' contrast scope '+r.get('route',r.get('contrast_id','')),len(keys)==len(set(keys)) and len(sub)==len(keys) and num(r['contrast_CD8_denominator'])==sum(sub.n_CD8.map(num)))
        if r['contrast_groups_json'] not in ('','NA'):
            for group in json.loads(r['contrast_groups_json']):
                sub=s[s.sample_key.isin(group['sample_keys'])]
                ck(species+' contrast group '+group['group']+' '+r.get('route',r.get('contrast_id','')),len(sub)==group['registered_units'] and sum(sub.n_CD8.map(num))==group['CD8_n'] and sum(sub.n_CD8.map(num)>0)==group['CD8_positive_units'])
    ck(species+' protein coverage sum',sum(pc.n_existing_same_cell_ADT_values.map(num))==(7149 if species=='human' else 607))
    ck(species+' protein described subset',sum(pc.n_in_previously_evaluated_target_subset.map(num))==(8 if species=='human' else 106))
    ck(species+' protein no invented whole-cluster effect',set(pc.whole_cluster_protein_effect)=={'NOT_EVALUATED'})

s=rd(FINAL/'human/sample_comparability.csv');p=rd(FINAL/'human/proposed_comparisons.csv')
ck('GSE184073 known pools repaired',all('NOT_APPLICABLE' not in x for x in s.loc[s.dataset=='GSE184073','pool_membership_knownness']) and set(s.loc[s.dataset=='GSE184073','pool_size'])=={'3','4'})
for route,n in [('Ctl vs Athero, separate from CAV',39),('Ctl vs CAV, separate from Athero',42),('Athero vs CAV',15)]: ck('317680 contrast '+route,num(p.loc[p.route==route,'contrast_CD8_denominator'].iloc[0])==n)
old=rd('results/MA_S1_v1/run01/tables/working_annotation_decisions.csv').set_index('cluster')
ov=rd(FINAL/'mouse/all_cluster_state_overview.csv').set_index('cluster')
ck('mouse original annotation exact',all(ov.loc[k,'original_working_annotation']==old.loc[k,'working_annotation'] for k in old.index))
scores=rd('results/MA_S1_v1/run01/tables/cell_program_scores.csv')
for r in rd(FINAL/'mouse/existing_program_by_cluster.csv').to_dict('records'):
    v=pd.to_numeric(scores.loc[scores.cluster==r['cluster'],r['program']],errors='coerce')
    ck('existing score description '+r['cluster']+' '+r['program'],num(r['n_total'])==len(v) and num(r['n_evaluable'])==v.notna().sum() and ((r['median']=='NA' and r['mean']=='NA') if v.notna().sum()==0 else close(r['median'],v.median()) and close(r['mean'],v.mean())))
hist=rd(FINAL/'mouse/historical_70_9_13_preserved.csv')
ck('external historical9 retained',sum(hist.set_name=='original9')==9 and not set(hist.loc[hist.set_name=='original9','cell_key'])&set(mp.cell_key))
ck('STATUS historical unchanged',sha(ROOT/'STATUS.md')=='21d6e32b156976fb8688f0b34ed02157759e0193756b64ec5550c111423e381d')
OUT.mkdir(parents=True,exist_ok=True)
result=dict(status='PASS' if all(x['passed'] for x in CHECKS) else 'NEEDS_REVIEW',utc=datetime.now(timezone.utc).isoformat(),checks=CHECKS,manifest_sha256=sha(manifests[-1]),limitations=['No SSH/RDS/main analysis rerun','Source-case scientific interpretation reviewed separately','PROJECT_CURRENT administrative updates excluded from scientific drift checks'])
with (OUT/'controller_checks_v1.json').open('x',encoding='utf-8') as f: json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(dict(status=result['status'],checks=len(CHECKS),failed=[x for x in CHECKS if not x['passed']],manifest_sha256=result['manifest_sha256']),ensure_ascii=False))
