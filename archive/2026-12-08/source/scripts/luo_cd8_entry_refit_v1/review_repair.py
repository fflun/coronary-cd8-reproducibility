from control import call,RUN
import json
r=call('review_array_adapter_repair',"""
assert json.loads((d/'assess_exit.json').read_text())['rc']==1
assert 'IndexError: boolean index did not match' in (d/'assess.log').read_text()
s=(d/'review_assess.py').read_text()
s=s.replace("labels=al.loc[common].values;samples=am.loc[common,'sample_batch'].values;datasets=am.loc[common,'dataset'].values", "labels=al.loc[common].to_numpy(dtype=str);samples=am.loc[common,'sample_batch'].to_numpy(dtype=str);datasets=am.loc[common,'dataset'].to_numpy(dtype=str)")
(d/'review_assess_attempt01.py').write_bytes((d/'review_assess.py').read_bytes());(d/'review_assess.py').write_text(s)
w=(d/'review_worker.py').read_text().replace("('review_preflight',[sys.argv[1],'-c',pre]),",'').replace("('assess',[sys.argv[1],'review_assess.py'])","('assess_attempt02',[sys.argv[1],'review_assess.py'])")
(d/'review_worker_attempt02.py').write_text(w)
py=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j=subprocess.Popen(['python3','review_worker_attempt02.py',py],cwd=d,stdout=open(d/'review_worker_attempt02.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
print(json.dumps(dict(pid=j.pid,fix='Pandas string extension to explicit NumPy string array',scientific_fit_repeated=False)))
""")
(RUN/'review_repair.json').write_text(json.dumps(r,indent=2));print(r)
