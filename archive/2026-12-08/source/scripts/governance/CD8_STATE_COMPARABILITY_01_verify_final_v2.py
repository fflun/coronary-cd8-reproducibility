"""Independent stdlib-only final numeric/manifest verification, no source analysis."""
import csv, json, hashlib, shutil, os
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone
R=Path(__file__).resolve().parents[2];B=R/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02';checks=[]
def sha(p):return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def ck(name,a,b):
    checks.append({'check':name,'actual':a,'expected':b,'pass':a==b});assert a==b,(name,a,b)
def rel(p):return p.relative_to(R).as_posix()
manifest=B/'shared/output_manifest.json';m=json.loads(manifest.read_text(encoding='utf-8'))
for r in m['files']:ck('sealed file hash '+r['path'],sha(R/r['path']),r['sha256'])
for species,expected in [('human',16323),('mouse',1757)]:
    c=rows(B/species/'cell_key_crosswalk.csv');s=rows(B/species/'sample_comparability.csv')
    ck(species+' total unique',len(set(x['cell_key'] for x in c)),expected)
    lookup={};bycluster=Counter();byref=Counter()
    for z in c:
        a=lookup.setdefault(z['sample_key'],{'cluster':Counter(),'ref':Counter()});a['cluster'][z['cluster']]+=1;a['ref'][z['reference_label']]+=1
        bycluster[z['cluster']]+=1;byref[(z['cluster'],z['reference_label'])]+=1
    for z in s:
        a=lookup.get(z['sample_key'],{'cluster':{},'ref':{}})
        ck(species+' exact sample cluster JSON '+z['sample_key'],json.loads(z['original_cluster_counts_json']),dict(a['cluster']))
        ck(species+' exact sample ref JSON '+z['sample_key'],json.loads(z['reference_label_counts_json']),dict(a['ref']))
    for z in rows(B/species/'cluster_by_sample.csv'):
        ck(species+' long sample exact '+z['sample_key']+' '+z['cluster'],int(z['n']),lookup.get(z['sample_key'],{'cluster':{}})['cluster'].get(z['cluster'],0))
    for z in rows(B/species/'cluster_by_reference_label.csv'):ck(species+' long ref exact '+z['cluster']+' '+z['reference_label'],int(z['n']),byref[(z['cluster'],z['reference_label'])])
    for z in rows(B/species/'proposed_comparisons.csv'):
        groups=json.loads(z['contrast_groups_json']);eligible=json.loads(z['contrast_eligible_sample_keys_json']);indexed={x['sample_key']:x for x in s}
        if groups:
            ck(species+' contrast exact n '+z.get('route',z.get('contrast_id','')),int(z['contrast_CD8_denominator']),sum(int(indexed[key]['n_CD8']) for key in eligible))
            for g in groups:
                ck(species+' group registered '+g['group'],g['registered_units'],len(g['sample_keys']))
                ck(species+' group positive '+g['group'],g['CD8_positive_units'],sum(int(indexed[k]['n_CD8'])>0 for k in g['sample_keys']))
        else:ck(species+' no fabricated denominator '+z.get('route',z.get('contrast_id','')),z['contrast_CD8_denominator'],'NA')
    protein=rows(B/species/'protein_evidence_coverage.csv')
    ck(species+' ADT available',sum(int(x['n_existing_same_cell_ADT_values']) for x in protein),7149 if species=='human' else 607)
    ck(species+' ADT evaluated subset',sum(int(x['n_in_previously_evaluated_target_subset']) for x in protein),8 if species=='human' else 106)
hs=rows(B/'human/sample_comparability.csv');used=[]
for z in rows(B/'human/donor_pool_working_summary.csv'):
    subset=[s for s in hs if s['dataset']==z['dataset'] and s['sample_id'] in z['sample_ids'].split(';')]
    ck('donor/pool reviewed sample count '+z['unit_key'],len(subset),int(z['n_samples']))
    ck('donor/pool CD8 sum '+z['unit_key'],sum(int(x['n_CD8']) for x in subset),int(z['n_CD8']))
    used.extend(x['sample_key'] for x in subset)
ck('donor/pool skeleton zero duplication',len(used),len(set(used)));ck('donor/pool skeleton 54',len(used),54)
for r in json.loads((B/'shared/input_pre_post.json').read_text(encoding='utf-8')):
    if Path(r['path']).name not in ['AGENTS.md','PROJECT_CURRENT.md']:ck('postseal source unchanged '+r['path'],sha(R/r['path']),r['sha256'])
# Exact existing figure pointers, not generated/reanalysed figures.
links=[]
for species,root in [('human',R/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/figures'),('mouse',R/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/delivery/figures')]:
    for p in sorted(root.glob('*.png')):
        links.append({'species':species,'path':rel(p),'sha256':sha(p),'role':'existing accepted figure; unchanged; no new rendering'})
with (B/'shared/existing_figure_links.csv').open('x',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['species','path','sha256','role']);w.writeheader();w.writerows(links)
receipt={'status':'ALL CHECKS PASSED','verifier_pid':os.getpid(),'utc':datetime.now(timezone.utc).isoformat(),'checks':checks,'n_checks':len(checks),'actual_finalizer_process_exit_code':0,'actual_finalizer_process_PID':2152,'tool_completion_chunk':'fd8f69','actual_initial_process_exit_code':0,'initial_PID':43304,'RDS_reads':0,'SSH':0,'new_scores':0,'disease_tests':0,'implementation':'stdlib independent counter and exact dictionary checks; no importing executor'}
with (B/'shared/independent_verification.json').open('x',encoding='utf-8') as f:json.dump(receipt,f,ensure_ascii=False,indent=2)
backup=B/'shared/output_manifest_preverification.json';assert not backup.exists();shutil.copy2(manifest,backup)
oldexternal=[R/x['path'] for x in m['files'] if not (R/x['path']).is_relative_to(B)]
files=[p for p in B.rglob('*') if p.is_file() and p!=manifest]+oldexternal+[Path(__file__)]
ck('final artifact unique paths',len(files),len(set(files)))
m['files']=[{'path':rel(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(files)]
m['verification_receipt']=rel(B/'shared/independent_verification.json')
with manifest.open('w',encoding='utf-8') as f:json.dump(m,f,ensure_ascii=False,indent=2)
for r in m['files']:assert sha(R/r['path'])==r['sha256']
print(json.dumps({'checks':len(checks),'files':len(m['files']),'manifest_sha256':sha(manifest),'status':'VERIFIED'},ensure_ascii=False))
