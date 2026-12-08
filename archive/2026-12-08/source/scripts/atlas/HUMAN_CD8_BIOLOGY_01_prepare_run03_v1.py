import pathlib,hashlib,json,subprocess,difflib
ROOT=pathlib.Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run03'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert not RUN.exists(),'Existing run03: RETURN'
for p,h in [('reports/tasks/HUMAN-CD8-BIOLOGY-01-PKEY-IR1_executor_task_v1.md','72153d5f213298885cdfa5d1e909d9c1048260e49e028e00aa0d6dbd3ba0ef08'),('results/tables/HUMAN-CD8-BIOLOGY-01-PKEY-IR1_task_freeze_v1.json','d1e0ce834f4b5ef93a137a2b5d7866d44ab708539606fdf8149c22daa2d84d36')]:assert sha(ROOT/p)==h
logs=RUN/'logs';logs.mkdir(parents=True)
oldrun=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run02'
manifest=oldrun/'logs/science_failure_output_manifest.json'
records=json.loads(manifest.read_text(encoding='utf-8'))
for x in records:assert sha(ROOT/x['path'])==x['sha256'] and (ROOT/x['path']).stat().st_size==x['bytes']
for p in [manifest,oldrun/'logs/science_failure_seal.json']:
 records.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
(logs/'old_run02_preservation_pre.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
old=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run02_v1.R';new=ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_executor_run03_v1.R'
(logs/'run02_to_run03.diff').write_text(''.join(difflib.unified_diff(old.read_text(encoding='utf-8').splitlines(True),new.read_text(encoding='utf-8').splitlines(True),fromfile=old.name,tofile=new.name)),encoding='utf-8')
with (logs/'fixtures.stdout').open('xb') as out,(logs/'fixtures.stderr').open('xb') as err:
 p=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe',str(ROOT/'scripts/atlas/HUMAN_CD8_BIOLOGY_01_PKEY_fixtures_run03_v1.R'),str(ROOT),str(logs)],stdout=out,stderr=err)
(logs/'fixture_preflight.json').write_text(json.dumps(dict(exit_code=p.returncode,science_script_sha256=sha(new),scientific_launches=0),indent=2),encoding='utf-8')
print((logs/'fixtures.stdout').read_text(encoding='utf-8'));print((logs/'fixtures.stderr').read_text(encoding='utf-8'))
assert p.returncode==0,'Fixture preflight failed: STOP'
