"""Seal the Controller review after explicit administrative STATUS update."""
from pathlib import Path
import json,hashlib,csv,datetime
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1';RUN=BASE/'run05_retry01';PRE=BASE/'resume01_ir1_restart01'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rec(rel):
    p=ROOT/rel;return {'path':rel,'bytes':p.stat().st_size,'sha256':sha(p)}
def csvread(n):
    with (RUN/'tables'/f'{n}.csv').open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sg(v):return (v>0)-(v<0)
def main():
    package=read(BASE/'retry01_controller_review/package_checks.json');assert package['package_files_verified']==187 and package['authorization_pre_post_current_verified']==71
    assert package['STATUS_before_controller_closeout_sha256']=='6510a171196cad6049c679fc35f1f61c9328013e9d38b0f4958934400f092a1f'
    rows=read(PRE/'evidence_package_manifest.json');assert len(rows)==187
    for r in rows:
        p=ROOT/r['path'];assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    extra=read(PRE/'interpretation_addendum_manifest.json')
    for r in extra['files']:
        p=ROOT/r['path'];assert sha(p)==r['sha256'] and p.stat().st_size==r['bytes']
    # Read-only verification of the interpretation-only addendum's directional statements.
    axes=('definition_depleted_HALLMARK_APOPTOSIS','definition_depleted_HALLMARK_GLYCOLYSIS','definition_depleted_HALLMARK_OXIDATIVE_PHOSPHORYLATION','tissue_retention_associated')
    ss=csvread('cohort_direction_summary');loo=csvread('leave_one_unit_out');evidence=[]
    for con in ('B1_fixed_1to5','N','M','A'):
        for axis in axes:
            g=[r for r in ss if r['dataset']=='GSE314596' and r['contrast']==con and r['feature']==axis]
            p=next(r for r in g if r['view']=='primary');sign=sg(float(p['median_effect']))
            flips=[r['view'] for r in g if r['view']!='primary' and r['applicable']=='TRUE' and r['median_effect']!='NA' and sg(float(r['median_effect']))!=sign]
            lv=[r for r in loo if r['dataset']=='GSE314596' and r['contrast']==con and r['feature']==axis]
            assert len(lv)==(20 if con=='N' else 21)
            assert all(r['median_effect']!='NA' and sg(float(r['median_effect']))==sign for r in lv)
            assert set(flips)==({'same_cluster'} if con=='N' and axis in (axes[0],axes[3]) else set()),(con,axis,flips)
            evidence.append({'contrast':con,'axis':axis,'actual_fixed_view_sign_changes':flips,'LOO_n':len(lv),'LOO_sign_changes':0})
    report='reports/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_v1.md'
    artifacts=[report,'STATUS.md','scripts/governance/HUMAN_CD8_BIOLOGY_01_run05_retry01_controller_review.py','scripts/governance/HUMAN_CD8_BIOLOGY_01_run05_retry01_package_review.py','scripts/governance/HUMAN_CD8_BIOLOGY_01_run05_retry01_controller_seal.py','results/HUMAN_CD8_BIOLOGY_01_v1/retry01_controller_review/numeric_checks.json','results/HUMAN_CD8_BIOLOGY_01_v1/retry01_controller_review/package_checks.json','results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/evidence_package_manifest.json','results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/evidence_package_seal.json','reports/HUMAN-CD8-BIOLOGY-01_run05_ir1_restart01_interpretation_addendum_v1.md','results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01/interpretation_addendum_manifest.json']
    out={'status':'PASS_WITH_DESCRIPTIVE_LIMITATIONS_CLOSED_FOR_AUTHORIZED_SCOPE','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'artifacts':[rec(x) for x in artifacts],'original_execution_STATUS_pre_post_sha256':package['STATUS_before_controller_closeout_sha256'],'STATUS_transition_reason':'Controller acceptance after executor stopped; execution-era source records preserved','final_executor_package_unchanged':187,'independent_numeric_checks':720,'actual_controller_visual_checks':3,'interpretation_addendum_checks':evidence,'human_membership_unchanged':{'CD8':16323,'candidate':127,'supporting':473,'primary':126,'reference':630,'strata':60},'identity_upgraded':False,'disease_analysis_authorized':False,'mouse_paused':True,'next_analysis_authorized':False}
    path=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_freeze_v1.json'
    with path.open('x',encoding='utf-8') as f:json.dump(out,f,ensure_ascii=False,indent=2)
    print(json.dumps({'freeze':str(path),'sha256':sha(path),'STATUS':sha(ROOT/'STATUS.md'),'report':sha(ROOT/report)},ensure_ascii=False))
if __name__=='__main__':main()
