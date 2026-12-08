"""Preserved I0 revision in a new subtree; same reader and same scientific scope."""
import sys,base64,json
from pathlib import Path
import HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_transport as base
base.RUN=base.RUN/'interface_revision01'
base.REMOTE=base.REMOTE+'/interface_revision01'
base.RUN.mkdir(exist_ok=True)
(base.RUN/'logs').mkdir(exist_ok=True)
original=base.payload
def revised(phase,action):
 text=original(phase,action)
 if phase=='I0' and action=='launch':
  # Original payload is a Python literal CONFIG plus static transport body.
  import ast
  line,body=text.split('\n',1);config=ast.literal_eval(line.removeprefix('CONFIG='))
  for name,old,new in [('adapter.R','adapter.R','adapter_v2.R'),('preflight.R','preflight.R','preflight_v2.R')]:
   config['files'][name.replace('.R','_base.R')]=config['files'][name]
   p=base.ROOT/'scripts/atlas'/('HUMAN_TPEX_CLUSTER_REVIEW_01_M1_IR1_'+new)
   config['files'][name]=base64.b64encode(p.read_bytes()).decode()
  text='CONFIG='+repr(config)+'\n'+body
 return text
base.payload=revised
if __name__=='__main__':base.main()
