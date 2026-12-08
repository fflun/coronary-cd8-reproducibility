"""Controller final package verification; saved evidence only. No SSH/RDS/R analysis."""
from pathlib import Path
import json,hashlib,sys,csv
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01';PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_restart01';OUT=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/retry01_controller_review'
sys.dont_write_bytecode=True;sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_CD8_BIOLOGY_01_run05_ir1_delivery_v1 as delivery
import HUMAN_CD8_BIOLOGY_01_run05_ir1_io_v1 as io
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify(rows,root):
    seen=set()
    for r in rows:
        p=(root/r['path']).resolve();assert p.is_relative_to(root.resolve()) and p not in seen;seen.add(p)
        assert p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],p
    return len(seen)
def main():
    path=PRE/'evidence_package_manifest.json';seal=read(PRE/'evidence_package_seal.json')
    assert sha(path)==seal['manifest']['sha256']=='dce279603f767a2a73c7507a6d65e1535eaea6d66eaa0c972aa575963ec78142'
    n=verify(read(path),ROOT);assert n==187
    rmanifest=read(RUN/'logs/final_output_manifest.json');rn=verify(rmanifest,RUN)
    process=io.process_identity(read(RUN/'logs/receipt.json'),read(RUN/'logs/exit.json'))
    original_exit=read(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05/logs/exit.json');assert original_exit['exit_code']==1
    fq=read(RUN/'logs/figure_QA_bound.json');iq=read(RUN/'logs/interpretation_QA_bound.json')
    result=delivery.evaluate(RUN,'real',process,fq,iq,rmanifest)
    assert result['evidence_package_complete'] is True and result['controller_pass'] is False
    authorization=read(RUN/'logs/authorization_input_pre_post.json');an=verify(authorization,ROOT)
    assert all(x['unchanged'] and x['sha256']==x['post_sha256'] for x in authorization)
    locked=read(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_ir1_preflight/implementation_lock.json')['files'];ln=verify(locked,ROOT);assert ln==12
    figs=[{'path':(RUN/'figures'/f'{name}.png').relative_to(ROOT).as_posix(),'sha256':sha(RUN/'figures'/f'{name}.png'),'actual_controller_visual_review':True} for name in ('proportions','unit_effects','sensitivity')]
    # Independently reconcile actual frozen metadata score availability against the reused note.
    with (RUN/'tables/reference_role_prelock.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    ds=[r for r in rows if r['dataset']=='GSE314596'];target=[r for r in ds if r['candidate_full127']=='TRUE'];available=[r for r in ds if r['scrublet_score'] not in ('NA','')]
    score={'CD8':len(ds),'score_recorded':len(available),'target':len(target),'target_recorded':sum(r['scrublet_score'] not in ('NA','') for r in target),'recorded_le_0_2':sum(float(r['scrublet_score'])<=.2 for r in available)}
    assert score=={'CD8':13330,'score_recorded':159,'target':121,'target_recorded':2,'recorded_le_0_2':0}
    answer={'status':'PACKAGE_VERIFIED_FOR_CONTROLLER_LIMITED_SCIENTIFIC_ACCEPTANCE','package_files_verified':n,'run_manifest_files_verified':rn,'authorization_pre_post_current_verified':an,'original_lock_current_verified':ln,'delivery_independent_result':result,'parent_exit':1,'summary_recovery_exit':process['exit_code'],'figures':figs,'figure_review':'All three visually inspected; labels and signed values legible at native size; NA and N/A distinct. Dense descriptive appendix figures, not final journal composites. Display rounding is not exact zero.','scrublet_current_frozen_metadata':score,'report_template_erratum':'Final executor report Engineering evidence paragraph retains stale actual_worker_trace.csv pointer. Authoritative evidence is actual_worker_process_evidence and original resource_samples; precise job trace is NOT_RECORDED as stated above. Old report preserved.','STATUS_before_controller_closeout_sha256':sha(ROOT/'STATUS.md'),'no_primary_analysis_rerun':True}
    with (OUT/'package_checks.json').open('x',encoding='utf-8') as f:json.dump(answer,f,ensure_ascii=False,indent=2)
    print(json.dumps(answer,ensure_ascii=False))
if __name__=='__main__':main()
