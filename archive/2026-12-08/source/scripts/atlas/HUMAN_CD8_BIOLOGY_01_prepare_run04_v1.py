import pathlib,hashlib,json,subprocess,difflib
ROOT=pathlib.Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run04'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,x):
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
assert not RUN.exists(),'Existing run04: RETURN'
expected={'reports/tasks/HUMAN-CD8-BIOLOGY-01-ENTRY-IR1_executor_task_v1.md':'0fe879ced8668c8442939feac75545028a2a4781b767c565ca9612f97c142140','results/tables/HUMAN-CD8-BIOLOGY-01-ENTRY-IR1_task_freeze_v1.json':'73d66125ef50815b51ded45e79309847de63e1b9543e83cca95abeab5e27c5db','scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run03_v1.R':'1255c99f56bf86cfc0774f73896471130a828f9e670a9cbd58eb96841db77f7f','scripts/atlas/HUMAN_CD8_BIOLOGY_01_PKEY_fixtures_run03_v1.R':'1995640ebc924d61c9054acf728e4f133406cf5956ad4499e332325aa40e5fa6'}
for n,h in expected.items():assert sha(ROOT/n)==h
records={}
for run,manifestname in [('run02','science_failure_output_manifest.json'),('run03','output_manifest.json')]:
 old=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1'/run/'logs';mp=old/manifestname
 for x in json.loads(mp.read_text(encoding='utf-8')):records[x['path']]=x
 for p in [mp,old/('science_failure_seal.json' if run=='run02' else 'seal.json')]:records[p.relative_to(ROOT).as_posix()]=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
for x in records.values():assert sha(ROOT/x['path'])==x['sha256'] and (ROOT/x['path']).stat().st_size==x['bytes']
for n,h in expected.items():records[n]=dict(path=n,bytes=(ROOT/n).stat().st_size,sha256=h)
snapshot=json.loads((ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/local_pre.json').read_text(encoding='utf-8'))
for x in snapshot:
 for base in [ROOT,ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs']:
  p=base/x['path'];assert sha(p)==x['sha256'];n=p.relative_to(ROOT).as_posix();records[n]=dict(path=n,bytes=p.stat().st_size,sha256=sha(p))
logs=RUN/'logs';logs.mkdir(parents=True)
save(logs/'preservation_pre.json',list(records.values()))
for stem in ['executor','PKEY_fixtures']:
 old=ROOT/f'scripts/atlas/HUMAN_CD8_BIOLOGY_01_{stem}_run03_v1.R';new=ROOT/f'scripts/atlas/HUMAN_CD8_BIOLOGY_01_{stem}_run04_v1.R'
 (logs/f'{stem}_run03_to_run04.diff').write_text(''.join(difflib.unified_diff(old.read_text(encoding='utf-8').splitlines(True),new.read_text(encoding='utf-8').splitlines(True),fromfile=old.name,tofile=new.name)),encoding='utf-8')
argv=['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','scripts/atlas/HUMAN_CD8_BIOLOGY_01_PKEY_fixtures_run04_v1.R','.','results/HUMAN_CD8_BIOLOGY_01_v1/run04/logs']
assert all(a.isascii() for a in argv)
save(logs/'entry_arguments.json',dict(argv=argv,cwd=str(ROOT),system_configuration_changed=False,science_sha256=sha(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run04_v1.R')))
with (logs/'fixtures.stdout').open('xb') as out,(logs/'fixtures.stderr').open('xb') as err:p=subprocess.run(argv,cwd=ROOT,stdout=out,stderr=err)
save(logs/'fixture_preflight.json',dict(exit_code=p.returncode,scientific_launches=0))
print((logs/'fixtures.stdout').read_text(encoding='utf-8'));print((logs/'fixtures.stderr').read_text(encoding='utf-8'))
assert p.returncode==0,'Fixture preflight failed: STOP'
