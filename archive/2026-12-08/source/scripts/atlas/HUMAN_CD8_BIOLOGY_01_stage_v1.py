"""Stage only named frozen inputs into a new task directory; no analysis restart."""
import json,hashlib,shutil,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_BIOLOGY_01_v1/run01'
HOST='t130627@biotrainee.cn'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def main():
    assert not RUN.exists(),'Output exists: STOP'
    mf=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01_input_manifest_v1.json'
    fr=ROOT/'results/tables/HUMAN-CD8-BIOLOGY-01_task_freeze_v1.json'
    freeze=json.loads(fr.read_text());m=json.loads(mf.read_text())
    controls=[freeze[k] for k in ['taskbook','manifest','programs','controller_memo','builder']]
    for r in m['local_inputs']+controls:
        p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
    cmd=['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10','-p','8061',HOST]
    probe="hostname; nproc; Rscript -e 'for(p in c(\"data.table\",\"jsonlite\",\"digest\",\"SeuratObject\",\"ggplot2\")) { cat(p, requireNamespace(p,quietly=TRUE), \"\\n\") }'; test ! -e "+REMOTE
    result=subprocess.run(cmd+[probe],capture_output=True,text=True,check=True)
    RUN.mkdir(parents=True)
    (RUN/'transport').mkdir();(RUN/'inputs').mkdir()
    (RUN/'transport/remote_environment.txt').write_text(result.stdout,encoding='utf-8')
    rows=[]
    paths=list(dict.fromkeys([r['path'] for r in m['local_inputs']+controls]+[str(fr.relative_to(ROOT)),'STATUS.md']))
    for rel in paths:
        p=ROOT/rel;dest=RUN/'inputs'/rel;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
        rows.append(dict(path=rel,bytes=p.stat().st_size,sha256=sha(p)))
    (RUN/'transport/local_pre.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
    archive=RUN/'transport/input_bundle.tar'
    with tarfile.open(archive,'w') as t:
        t.add(RUN/'inputs',arcname='inputs');t.add(RUN/'transport/local_pre.json',arcname='local_pre.json')
    subprocess.run(cmd+['mkdir -p '+REMOTE+'/transport'],check=True)
    subprocess.run(['scp','-q','-P','8061',str(archive),HOST+':'+REMOTE+'/transport/input_bundle.tar'],check=True)
    subprocess.run(cmd+['tar -xf '+REMOTE+'/transport/input_bundle.tar -C '+REMOTE],check=True)
    print(result.stdout);print('STAGED',len(rows),'snapshots; no analysis run')
if __name__=='__main__':main()
