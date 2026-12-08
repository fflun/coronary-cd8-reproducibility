"""Stage A only: public metadata and existing count summaries; never expression."""
from pathlib import Path
import json, csv, hashlib, urllib.request, datetime, shutil
ROOT=Path(__file__).resolve().parents[1]
REPORT=ROOT/'reports/C2独立疾病验证_阶段A资格筛选_20261208_v1'
TABLE=ROOT/'results/tables/C2_EXTERNAL_STAGE_A_20261208_v1'
for d in [REPORT/'sources', REPORT/'admin_before', TABLE]: d.mkdir(parents=True,exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def init():
    protected=['reports/C2独立疾病验证_生信项目书_20261208_v1/01_后续生信项目书.md','results/C2_STIMULUS_REFERENCE_20261208_v1/run01/inputs/gene_sets_frozen.json','results/C2_STIMULUS_REFERENCE_20261208_v1/run01/plan.json','results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/programs_frozen.json','results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_patient_coverage_v1.csv','results/tables/HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv']
    dst=REPORT/'protected_before.json'
    if not dst.exists(): dst.write_text(json.dumps({p:sha(ROOT/p) for p in protected},ensure_ascii=False,indent=2),encoding='utf-8')
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        target=REPORT/'admin_before'/name
        if not target.exists(): shutil.copy2(ROOT/name,target)
    (REPORT/'scope.json').write_text(json.dumps({'date':'2026-12-08','authorization':'Stage A only; maximum five candidates; stop for user decision','allowed':['existing metadata and count summaries','public literature and small metadata','synthetic design-matrix check','future-plan amendment'],'prohibited':['new cohort expression loading','new C2 mapping','disease differential tests','stage B/C','new execution chat'],'candidates':['GSE309462','GSE253903','GSE289422','GSE183852','SCP1303']},ensure_ascii=False,indent=2),encoding='utf-8')
def fetch(url,name,cap=15_000_000):
    out=REPORT/'sources'/name
    if out.exists(): return {'file':name,'reused':True,'bytes':out.stat().st_size}
    rec={'url':url.split('?')[0],'file':name,'start_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'attempt':1}
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'C2-stage-A-metadata-audit/1.0'})
        with urllib.request.urlopen(req,timeout=35) as r:
            data=r.read(cap+1)
            if len(data)>cap: raise ValueError('metadata-only size cap exceeded')
            rec.update(status=r.status,bytes=len(data),content_type=r.headers.get('Content-Type'))
        out.write_bytes(data); rec['sha256']=sha(out)
    except Exception as e: rec['error']=str(e)
    rec['end_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (REPORT/'sources/fetch_log.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(rec,ensure_ascii=False)+'\n')
    return rec
if __name__=='__main__':
    init()
    jobs=[('https://api.github.com/repos/alkoenig/Atlas_of_Human_Heart_Failure_Lavine/git/trees/main?recursive=1','Koenig_repo_tree.json'),('https://singlecell.broadinstitute.org/single_cell/study/SCP1303/single-nuclei-profiling-of-human-dilated-and-hypertrophic-cardiomyopathy','SCP1303_portal.html'),('https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/eurheartj/PAP/10.1093_eurheartj_ehag553/1/ehag553_supplementary_data.pdf','EHJ_supplement.pdf')]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=3) as ex:
        for r in ex.map(lambda j:fetch(*j),jobs): print(json.dumps(r,ensure_ascii=False))
