from pathlib import Path
import json,base64
import control
O=control.O
v=base64.b64encode((Path(__file__).parent/'runner.R').read_bytes()).decode()
z=control.call('repair_preflight01',f'new_runner={v!r}\n'+'''
assert not (d/'preflight.json').exists() and not (d/'extract_done.json').exists() and not (d/'TNK_counts.rds').exists()
assert json.loads((d/'preflight_exit.json').read_text())['rc']==1
assert 'arguments imply differing number of rows: 1, 0' in (d/'preflight.log').read_text()
a=d/'failed_preflight01';a.mkdir(exist_ok=False)
for f in list(d.iterdir()):
 if f.is_file() and (f.name.startswith(('SYN_','preflight')) or f.name in ['worker.log','runner.R','launch.json']):shutil.move(str(f),str(a/f.name))
(d/'runner.R').write_bytes(base64.b64decode(new_runner))
env=os.environ.copy();env['RETICULATE_PYTHON']=json.loads((b/'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python'];env['R_LIBS_USER']='/home/data/t130627/R_libs'
j=subprocess.Popen(['python3','worker.py'],cwd=d,env=env,stdout=open(d/'worker.log','x'),stderr=subprocess.STDOUT,start_new_session=True,stdin=subprocess.DEVNULL)
r=dict(pid=j.pid,reason='Seurat sanitizes underscores in synthetic feature names; use stable names',scientific_change=False,real_input_read_before_failure=False,archive=str(a));(d/'launch.json').write_text(json.dumps(r));(d/'technical_repair.json').write_text(json.dumps(r));print(json.dumps(r))
''')
(O/'repair_preflight01.json').write_text(json.dumps(z,indent=2));print(z)
