"""One authorized prose-number correction and manifest reseal; no analysis."""
import csv,hashlib,json,shutil,sys
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1'
ERR=RUN/'errata/text_erratum01'
REPORT=ROOT/'reports/HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01_executor_evidence_v1.md'
MAN=RUN/'output_manifest.csv';SEAL=RUN/'seal_receipt.json'
SOURCE=RUN/'review/sensitivity_summary.csv'
OLD='U7_depth又为−0.943';NEW='U7_depth又为−0.937'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def now():return datetime.now(timezone.utc).isoformat()
def verify(rr):
 for x in rr:
  p=ROOT/x['path'];assert p.stat().st_size==int(x['bytes']) and sha(p)==x['sha256'],x['path']
if sys.argv[1]=='prepare':
 assert not ERR.exists();rr=rows(MAN);verify(rr)
 s=json.loads(SEAL.read_text());assert sha(MAN)==s['manifest_sha256']
 v=[x for x in rows(SOURCE) if x['pathway']=='Central.memory'][0]['U7_depth_NES'];assert v=='-0.936796641231337'
 assert REPORT.read_bytes().count(OLD.encode())==1
 ERR.mkdir(parents=True)
 for p,n in [(REPORT,'report.before.md'),(MAN,'output_manifest.before.csv'),(SEAL,'seal_receipt.before.json')]:shutil.copy2(p,ERR/n)
 dump(ERR/'preparation.json',dict(time=now(),status='PRE_CORRECTION_EVIDENCE_PRESERVED',source_value=v,source_sha256=sha(SOURCE),report_before_sha256=sha(REPORT),manifest_before_sha256=sha(MAN),artifacts_verified=len(rr)))
 print('PREPARED; source value '+v+'; '+str(len(rr))+' existing artifacts verified')
elif sys.argv[1]=='seal':
 assert not (ERR/'correction_record.json').exists()
 before=(ERR/'report.before.md').read_bytes();after=REPORT.read_bytes();assert after==before.replace(OLD.encode(),NEW.encode(),1)
 pre=json.loads((ERR/'preparation.json').read_text());assert sha(SOURCE)==pre['source_sha256']
 oldrows=rows(ERR/'output_manifest.before.csv');rr=[]
 for x in oldrows:
  p=ROOT/x['path']
  if p==REPORT:x=dict(path=x['path'],bytes=p.stat().st_size,sha256=sha(p))
  else:verify([x])
  rr.append(x)
 dump(ERR/'correction_record.json',dict(time=now(),type='AUTHORIZED_SINGLE_PROSE_NUMBER_CORRECTION',report=REPORT.relative_to(ROOT).as_posix(),line=81,old_text=OLD,new_text=NEW,source=SOURCE.relative_to(ROOT).as_posix(),source_field='Central.memory / U7_depth_NES',source_value=pre['source_value'],source_sha256=sha(SOURCE),report_before_sha256=pre['report_before_sha256'],report_after_sha256=sha(REPORT),original_manifest_sha256=pre['manifest_before_sha256'],original_artifacts_unchanged_except_report=len(oldrows)-1,new_scientific_computations=0,other_report_text_unchanged=True))
 for p in sorted(list(ERR.iterdir())+[Path(__file__).resolve()]):
  rr.append(dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)))
 assert len({x['path'] for x in rr})==len(rr)
 with MAN.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rr)
 verify(rr)
 seal=json.loads((ERR/'seal_receipt.before.json').read_text());seal.update(artifacts=len(rr),manifest_sha256=sha(MAN),text_erratum='errata/text_erratum01/correction_record.json',prior_manifest_sha256=pre['manifest_before_sha256'],report_sha256=sha(REPORT),resealed_at=now(),scientific_results_changed=False)
 dump(SEAL,seal);print(json.dumps(seal,ensure_ascii=False,indent=2))
else:raise SystemExit('prepare or seal required')
