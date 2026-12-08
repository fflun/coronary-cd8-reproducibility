import sys,pathlib,json,hashlib,subprocess,time,os
run=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01');rec=run/'B/recovery01';body=pathlib.Path('/home/data/t130627/coronary_Tcell/atlas/data/references/HUMAN_CD8_STATE_REFERENCE_01_v1/R1/CD8T_human_ref_v1.rds')
sys.path.insert(0,str(run/'scripts'))
import remote
remote.OUT=rec
# Same inspected rrun but independent recovery writer and versioned inspector.
src=(run/'scripts/remote.py').read_text().replace("RUN/'scripts/inspect.R'","OUT/'inspect_v2.R'")
ns={'__name__':'recovery_support'};exec(compile(src,'remote_recovery_adapter','exec'),ns);ns['OUT']=rec
try:
 ns['save'](rec/'reference_pre.json',ns['hashes'](body))
 ns['rrun']('body',body)
 ns['save'](rec/'reference_post.json',ns['hashes'](body))
 assert json.loads((rec/'reference_pre.json').read_text())==json.loads((rec/'reference_post.json').read_text())
 ns['save'](rec/'sealed.json',{'status':'REFERENCE_BODY_AUDIT_COMPLETE','reference_reads':1,'project_reads':0,'pre_post_equal':True})
except Exception as e:
 import traceback
 ns['save'](rec/'recovery_error.json',{'error':repr(e),'traceback':traceback.format_exc()});sys.exit(1)
