import json,sys
from g314596_paga_control import W,REMOTE,t,put,progress
label=sys.argv[1]
payload='root='+repr(REMOTE)+'\n'+r'''
from pathlib import Path
import json,subprocess,time
r=Path(root)/'analysis';pid=json.loads((r/'pid.json').read_text())['pid'];lines=subprocess.check_output(['ps','-u',str(__import__('os').getuid()),'-o','pid=,ppid=,etime=,pcpu=,rss=,args='],text=True).splitlines();parsed=[]
for x in lines:
 a=x.split(None,5)
 if len(a)==6:parsed.append(dict(pid=int(a[0]),ppid=int(a[1]),elapsed=a[2],cpu_percent=a[3],rss_kib=a[4],command=a[5]))
ids={pid}
for _ in range(5):ids|={x['pid'] for x in parsed if x['ppid'] in ids}
files=[dict(file=str(p.relative_to(r)),bytes=p.stat().st_size,modified=p.stat().st_mtime) for p in r.glob('k*/root*/*') if p.is_file() and p.name in ['all13330_dpt.csv','numeric_receipt.json','plot_receipt.json','loess_values.csv.gz']]
plot_progress=[dict(combo=str(d.relative_to(r)),native_csv_written=len(list(d.glob('native_*.csv'))),pdf_bytes=(d/'all_paths_trends_and_native_heatmaps.pdf').stat().st_size if (d/'all_paths_trends_and_native_heatmaps.pdf').exists() else 0) for d in sorted(r.glob('k*/root*')) if d.is_dir()]
print(json.dumps(dict(now=time.time(),processes=[x for x in parsed if x['pid'] in ids],files=files,plot_progress=plot_progress,numeric_complete=sum(p.name=='numeric_receipt.json' for p in r.glob('k*/root*/numeric_receipt.json')),plot_complete=sum(p.name=='plot_receipt.json' for p in r.glob('k*/root*/plot_receipt.json')),exit=json.loads((r/'exit.json').read_text()) if (r/'exit.json').exists() else None)))
'''
z=json.loads(t.request(label,payload));put(W/'receipts'/(label+'.json'),z)
put(W/'STATUS_SNAPSHOT.json',dict(task='HUMAN-GSE314596-PAGA-DPT-01',dataset='GSE314596',n_cells=13330,n_patients=26,n_states=11,A=1295,B=1624,remote=REMOTE+'/analysis',local=str(W),numeric_complete=z['numeric_complete'],plot_complete=z['plot_complete'],running=bool(z['processes']),snapshot_remote_epoch=z['now'],pid=[p['pid'] for p in z['processes']],plot_progress=z['plot_progress'],exit=z['exit'],blockers=[],restarted=False))
progress('进程快照 numeric='+str(z['numeric_complete'])+'/6，plot='+str(z['plot_complete'])+'/6；'+str([(p['pid'],p['cpu_percent']) for p in z['processes']]));print(json.dumps({k:v for k,v in z.items() if k not in ['files','processes']},ensure_ascii=False,indent=2));print('PROCESS_CPU',[(p['pid'],p['cpu_percent']) for p in z['processes']])
