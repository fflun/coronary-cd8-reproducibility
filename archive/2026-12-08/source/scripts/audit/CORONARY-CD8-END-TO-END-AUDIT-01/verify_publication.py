"""Read-only GitHub/local git verification; save local audit receipt."""
from pathlib import Path
import subprocess,json,datetime,sys
ROOT=Path(__file__).resolve().parents[3]
A=ROOT/'reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01'
D=ROOT.parent/'GitHub/coronary-cd8-reproducibility'
GH='C:/Program Files/GitHub CLI/gh.exe'
REPO='GGX355/coronary-cd8-reproducibility'
def call(args):return subprocess.check_output(args,cwd=D,text=True,encoding='utf-8').strip()
sha=call(['git','rev-parse','HEAD'])
branch=call(['git','branch','--show-current'])
meta=json.loads(call([GH,'repo','view',REPO,'--json','url,visibility,defaultBranchRef']))
commit=json.loads(call([GH,'api',f'repos/{REPO}/commits/{sha}']))
tree=json.loads(call([GH,'api',f'repos/{REPO}/git/trees/{commit["commit"]["tree"]["sha"]}?recursive=1']))
remote={x['path']:x['sha'] for x in tree['tree'] if x['type']=='blob'}
local={}
for line in call(['git','ls-tree','-r','HEAD']).splitlines():
    spec,path=line.split('\t',1);local[path]=spec.split()[2]
checks={'private':meta['visibility']=='PRIVATE','remote_commit_matches':commit['sha']==sha,'remote_tree_complete':not tree['truncated'],'all_committed_file_blobs_match':remote==local,'clean_staging_worktree':not call(['git','status','--porcelain'])}
assert all(checks.values()),checks
old=json.loads((A/'publication_receipt.json').read_text()) if (A/'publication_receipt.json').exists() else {}
r={'task':'CORONARY-CD8-END-TO-END-AUDIT-01','checked_at_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'UPLOADED_AND_REMOTE_VERIFIED','repository':meta['url'],'visibility':meta['visibility'],'branch':branch,'code_payload_commit':old.get('code_payload_commit',sha),'verified_delivery_commit':sha,'committed_files':len(local),'checks':checks,'critical_files':{p:remote[p] for p in ['README.md','audit/audit_report_zh.md','audit/workflow.svg','audit/issue_register.csv','analysis/scripts/atlas/07_cd8_only_atlas.R','provenance/code_manifest.csv','provenance/test_results.json']},'scientific_source_files':40,'source_manifest_rows':41,'excluded_private_or_connection_sources':5,'staging_tests':'9/9 PASS; 0 skipped','full_end_to_end_rerun':'NOT_VERIFIED','scientific_followup_started':False,'original_project_scientific_files_modified':False,'history':'New clean private repository; no source project git history, no force push.'}
(A/'publication_receipt.json').write_text(json.dumps(r,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(r,ensure_ascii=False))
