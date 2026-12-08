"""Read-only complete quality audit. Two mate files are independent workers.

Adapts the existing gse222318_ref710_check_pairs.py streaming FASTQ checks.
No assembly, filtering, correction, input write, or biological model.
"""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import collections,datetime,gzip,hashlib,io,json,os,sys,time

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/"results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run_ref710_01"
OUT=RUN/"quality_audit_01"
EXPECTED={
    "SRR22999300_1.fastq.gz":(1973258398,"04123b5fb109ad7ce67e9cff147b61b1"),
    "SRR22999300_2.fastq.gz":(1897639299,"da7b8bbf50c1b29b4fa0755a6971d1f2"),
}
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
class HashReader:
    def __init__(self,handle):self.handle=handle;self.md5=hashlib.md5();self.n=0
    def read(self,size=-1):
        b=self.handle.read(size);self.md5.update(b);self.n+=len(b);return b
def add_quality(hist,quality):
    n=quality.count(b"?")
    if n==len(quality):hist[63]+=n
    else:hist.update(quality)
def scan(name):
    start=now();path=RUN/"inputs"/name;before=path.stat()
    assert before.st_size==EXPECTED[name][0]
    hist=collections.Counter();lengths=collections.Counter();records=0;quality_bases=0;tick=time.monotonic()
    result=dict(file=name,start=start,pid=os.getpid(),input_write=False)
    try:
        with path.open("rb") as raw:
            hashed=HashReader(raw)
            with gzip.GzipFile(fileobj=hashed,mode="rb") as stream:
                while True:
                    header=stream.readline()
                    if not header:break
                    seq=stream.readline().rstrip(b"\r\n")
                    plus=stream.readline()
                    qual=stream.readline().rstrip(b"\r\n")
                    assert header.startswith(b"@") and plus.startswith(b"+")
                    assert seq and len(seq)==len(qual)
                    add_quality(hist,qual);lengths[len(qual)]+=1
                    quality_bases+=len(qual);records+=1
                    if records%1000000==0 and time.monotonic()-tick>20:
                        (OUT/(name+".progress.json")).write_text(json.dumps(dict(time=now(),records=records,quality_bases=quality_bases)))
                        tick=time.monotonic()
            assert hashed.n==before.st_size and hashed.md5.hexdigest()==EXPECTED[name][1]
        after=path.stat()
        assert before.st_size==after.st_size and before.st_mtime_ns==after.st_mtime_ns
        assert records==40796053 and quality_bases==6119407950
        result.update(status="PASS",records=records,total_quality_bases=quality_bases,
            ascii_histogram=dict(sorted(hist.items())),
            phred33_histogram={str(k-33):v for k,v in sorted(hist.items())},
            bases_q_ge_30=sum(v for k,v in hist.items() if k-33>=30),
            bases_q_gt_30=sum(v for k,v in hist.items() if k-33>30),
            read_lengths=dict(lengths),gzip_full_crc="PASS",md5=hashed.md5.hexdigest(),
            original_size_and_mtime_unchanged=True)
    except Exception as exc:
        result.update(status="FAIL",error=repr(exc));raise
    finally:
        result["end"]=now()
        with (OUT/(name+".quality.json")).open("x") as h:json.dump(result,h,indent=2)
    return result

if __name__=="__main__":
    OUT.mkdir(exist_ok=False)
    test=collections.Counter()
    for q in [b"???",b">?@!",b"@@"]:add_quality(test,q)
    assert test==collections.Counter({63:4,62:1,64:3,33:1})
    mock=gzip.compress(b"@x\nACG\n+\n>?@\n")
    reader=HashReader(io.BytesIO(mock))
    with gzip.GzipFile(fileobj=reader) as h:assert h.read()==b"@x\nACG\n+\n>?@\n"
    assert reader.n==len(mock) and reader.md5.hexdigest()==hashlib.md5(mock).hexdigest()
    preflight=dict(time=now(),status="PASS",python=sys.version,packages="stdlib only",
        synthetic_checks=["quality histogram Q0/Q29/Q30/Q31","gzip EOF CRC and compressed MD5 wrapper"],
        workers=2,parallel_unit="one immutable mate per worker",estimated_memory_MB_per_worker=32)
    (OUT/"ENVIRONMENT_AND_SYNTHETIC_PREFLIGHT.json").write_text(json.dumps(preflight,indent=2))
    (OUT/"STARTED.json").write_text(json.dumps(dict(time=now(),pid=os.getpid(),workers=2),indent=2))
    with ProcessPoolExecutor(max_workers=2) as pool:results=list(pool.map(scan,EXPECTED))
    summary=dict(status="PASS",time=now(),files=results,paired_reads=40796053,
        total_quality_bases=sum(r["total_quality_bases"] for r in results),
        actual_assembly_reruns=0,quality_characters_modified=False)
    with (OUT/"FULL_FASTQ_QUALITY_DISTRIBUTION.json").open("x") as h:json.dump(summary,h,indent=2)
    print(json.dumps(summary),flush=True)
