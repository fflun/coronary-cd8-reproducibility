"""Local bounded adoption and one final authorized read-only transport attempt."""
from pathlib import Path
import sys,json,hashlib,difflib,subprocess,datetime
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parents[2]
PRE=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/resume01_preflight'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def main():
    assert not PRE.exists(),'Existing preflight; inspect, do not overwrite'
    freeze=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01-RESUME-01_authorization_freeze_v1.json'
    assert sha(freeze)=='a80b39cb001bddbc8c4079f0c9949390b2b067db5265c8d2a118c4d46fd6872f'
    auth=json.loads(freeze.read_text(encoding='utf-8'))
    for x in auth['inputs']:
        p=ROOT/x['path'];assert p.suffix.lower()!='.rds' and p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path']
    assert not (ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05').exists()
    PRE.mkdir()
    save(PRE/'authorization_input_pre.json',auth['inputs'])
    for old,new,label in [('HUMAN_CD8_BIOLOGY_01_executor_e2e_candidate_v1.R','HUMAN_CD8_BIOLOGY_01_run05_science_v1.R','science'),('HUMAN_CD8_BIOLOGY_01_e2e_closeout_core_v1.R','HUMAN_CD8_BIOLOGY_01_run05_core_v1.R','core'),('HUMAN_CD8_BIOLOGY_01_e2e_closeout_delivery_v1.py','HUMAN_CD8_BIOLOGY_01_run05_delivery_v1.py','delivery')]:
        a=(ROOT/'scripts/atlas'/old).read_text(encoding='utf-8');b=(ROOT/'scripts/atlas'/new).read_text(encoding='utf-8')
        (PRE/(label+'.diff')).write_text(''.join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile=old,tofile=new)),encoding='utf-8')
    rfiles=['science','core','parallel','toy']
    expr=';'.join("invisible(parse('scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_"+n+"_v1.R',encoding='UTF-8'))" for n in rfiles)+";cat('PARSE ONLY PASS; no main/no RDS\\n')"
    cp=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','-e',expr],cwd=ROOT,capture_output=True)
    (PRE/'local_parse.stdout').write_bytes(cp.stdout);(PRE/'local_parse.stderr').write_bytes(cp.stderr)
    save(PRE/'local_parse.json',{'exit_code':cp.returncode,'RDS_reads':0,'main_invoked':False});assert cp.returncode==0
    import HUMAN_CD8_BIOLOGY_01_run05_delivery_v1 as d
    base=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/e2e_ir1_preflight01'
    read=lambda p:json.loads(p.read_text(encoding='utf-8'))
    manifest=read(base/'packaging_tests/success_manifest.json');fq=read(base/'logs/figure_QA_bound.json');iq=read(base/'logs/interpretation_review_bound.json');process={'status':'EXIT_CONFIRMED','exit_code':0}
    good=d.evaluate(base,'synthetic',process,fq,iq,manifest)
    missing=d.evaluate(base,'synthetic',process,fq,iq,manifest[1:])
    assert isinstance(good,dict) and good['evidence_package_complete'] and not missing['evidence_package_complete']
    save(PRE/'adopted_API_checks.json',{'dict_return':True,'complete_synthetic':good,'missing_required':missing,'real_execution':False})
    save(PRE/'transport_prior_attempts.json',{'source':'Current executor tool outputs; preserved without credentials','endpoint':'biotrainee.cn:8061','attempts':[{'phase':'initial','exit_code':1,'stderr':'Connection closed by 180.157.101.184 port 8061'},{'phase':'bounded_retry_1','exit_code':1,'stderr':'Connection closed by 180.157.101.184 port 8061'}],'next_attempt':'bounded_retry_2_final','controller_limit':'two retries after original; same endpoint only'})
    remote="""
import pathlib,socket,os,json
r=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas')
assert socket.gethostname()=='staru06-server'
m={x.split(':')[0]:int(x.split()[1])*1024 for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemAvailable:','MemTotal:'))}
print(json.dumps(dict(host=socket.gethostname(),load=os.getloadavg(),affinity=len(os.sched_getaffinity(0)),memory=m,run05_exists=(r/'results/HUMAN_CD8_BIOLOGY_01_v1/run05').exists(),RDS_read=False)))
"""
    args=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','t130627@biotrainee.cn','python3 -']
    cp=subprocess.run(args,input=remote.encode(),capture_output=True,timeout=30)
    (PRE/'transport_final.stdout').write_bytes(cp.stdout);(PRE/'transport_final.stderr').write_bytes(cp.stderr)
    save(PRE/'transport_final.json',{'exit_code':cp.returncode,'argv':args,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'RDS_reads':0,'science_launched':False})
    save(PRE/'preparation_status.json',{'status':'READONLY_TRANSPORT_AVAILABLE_CONTINUE_PREFLIGHT' if cp.returncode==0 else 'RETURN / TRANSPORT_CONNECTION_CLOSED','local_parse_API':'PASS','remote_parallel_toy':'NOT_EXECUTED','implementation_lock':'NOT_FROZEN','real_scientific_result':'NOT_EXECUTED','RDS_reads':0,'run05_started':False})
    print(cp.stdout.decode(errors='replace'));print(cp.stderr.decode(errors='replace'));print('TRANSPORT_EXIT',cp.returncode)
if __name__=='__main__':main()
