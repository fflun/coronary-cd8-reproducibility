from pathlib import Path
import json,datetime
r=Path(__file__).resolve().parents[1]
progress={}
for mate,total in [('1',1973258398),('2',1897639299)]:
 final=r/'inputs'/('SRR22999300_'+mate+'.fastq.gz')
 candidates=sorted((r/'inputs').glob('SRR22999300_'+mate+'.fastq.gz.*.partial'))
 f=final if final.exists() else (candidates[-1] if candidates else None)
 receipts=[json.loads(p.read_text('utf-8')) for p in (r/'receipts').glob('SRR22999300_'+mate+'.fastq.gz.attempt*.json')]
 progress['R'+mate]=dict(bytes=f.stat().st_size if f else 0,expected_bytes=total,complete=final.exists(),last_write_utc=datetime.datetime.fromtimestamp(f.stat().st_mtime,datetime.timezone.utc).isoformat() if f else None,integrity=[dict(status=x['status'],attempt=x['attempt'],md5=x.get('md5'),gzip_crc=x.get('gzip_crc'),error=x.get('error')) for x in receipts])
s=dict(time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),download_pid=json.loads((r/'receipts/R1_RESUME_STARTED.json').read_text('utf-8'))['pid'],original_download_pid=18656,original_process_stopped_before_retry=True,mates=progress,terminal=(r/'receipts/INPUT_PREP_COMPLETED.json').exists(),VDJ_started=False)
(r/'receipts/LIVE_DOWNLOAD_PROGRESS.json').write_text(json.dumps(s,indent=2),encoding='utf-8')
with (r/'logs/download_progress.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(s)+'\n')
print(json.dumps(s))
