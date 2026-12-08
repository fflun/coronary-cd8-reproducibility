"""Bounded source staging and coverage audit only; no disease comparison."""
import argparse, csv, gzip, hashlib, io, json, sys, time, urllib.request, zipfile, struct, zlib, threading, concurrent.futures
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_GSE159677_PAIRED_CD8_MEASURABILITY_01_v1/run01'
RUN.mkdir(parents=True, exist_ok=True)
LOG = RUN / 'execution.jsonl'
LOG_LOCK=threading.Lock()

def event(action, **values):
    with LOG_LOCK:
        with LOG.open('a', encoding='utf-8') as f:
            f.write(json.dumps(dict(time=datetime.now(timezone.utc).isoformat(), action=action, **values),ensure_ascii=False)+'\n')

def fetch(url, name, limit):
    dest=RUN/'sources'/name
    dest.parent.mkdir(exist_ok=True)
    if dest.exists():
        event('existing_source_reused', name=name, bytes=dest.stat().st_size)
        return dest
    for attempt in (1,2):
        part=dest.with_suffix(dest.suffix+f'.attempt{attempt}.partial')
        if part.exists(): raise RuntimeError('Existing partial requires explicit progress review')
        event('download_start', url=url, attempt=attempt, max_bytes=limit)
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'research-metadata-readiness/1.0'})
            with urllib.request.urlopen(req, timeout=45) as r, part.open('wb') as out:
                expected=r.headers.get('Content-Length')
                if expected and int(expected)>limit: raise ValueError('Size exceeds scoped cap')
                size=0
                while True:
                    block=r.read(1024*1024)
                    if not block: break
                    size+=len(block)
                    if size>limit: raise ValueError('Stream exceeds scoped cap')
                    out.write(block)
            part.rename(dest)
            event('download_complete',url=url,attempt=attempt,bytes=size,sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
            return dest
        except Exception as e:
            event('download_error',url=url,attempt=attempt,error=repr(e))
            if isinstance(e,ValueError) or getattr(e,'code',0) in (401,403) or attempt==2: raise
            time.sleep(60)
    raise RuntimeError('unreachable')

def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['preflight','metadata','code','zip_directory','reference','reference_parallel']); a=p.parse_args()
    if a.action=='preflight':
        # Reuse the project's tested local array/HDF5 runtime, no installation.
        private=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'
        sys.path.insert(0,str(private))
        import numpy as np, pandas as pd, h5py
        x=np.array([[0,1,0],[2,0,0]])
        assert ((x>0).sum(axis=0)==[1,1,0]).all()
        test={'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'h5py':h5py.__version__,'private_packages':str(private),'synthetic_nonzero_check':'PASS','expression_read':False}
        (RUN/'environment_preflight.json').write_text(json.dumps(test,indent=2),encoding='utf-8')
        event('environment_preflight',**test);print(json.dumps(test));return
    if a.action=='code':
        refs=[
          ('https://raw.githubusercontent.com/MendenLab/Carotid_artery_plaque/main/scrna_analysis/ath_GSE159677_manual_annotation.ipynb','Pauli_GSE159677_manual_annotation.ipynb',1_000_000),
          ('https://api.github.com/repos/TorkamaniLab/Carotid.Art.Dis.scRNA_Seq/git/trees/main?recursive=1','original_author_tree.json',1_000_000),
          ('https://raw.githubusercontent.com/TorkamaniLab/Carotid.Art.Dis.scRNA_Seq/main/code/0300.00.00.Carotid.SC.NotebookGlobalCharacterization.01.ipynb','original_0300.ipynb',1_000_000)]
        for url,name,cap in refs:
            dest=fetch(url,name,cap)
            data=json.loads(dest.read_text(encoding='utf-8'))
            if 'cells' in data:
                src=[];out=[]
                for cell in data['cells']:
                    src.append(''.join(cell.get('source',[])))
                    for entry in cell.get('outputs',[]):
                        value=entry.get('text') or entry.get('data',{}).get('text/plain') or entry.get('data',{}).get('text/html') or []
                        out.append(''.join(value) if isinstance(value,list) else value)
                dest.with_suffix('.source.txt').write_text('\n\n'.join(src),encoding='utf-8')
                dest.with_suffix('.outputs.txt').write_text('\n\n'.join(out),encoding='utf-8')
                print(name, 'cells',len(data['cells']),'output_chars',sum(map(len,out)))
            else: print(json.dumps(data)[:300])
        return
    if a.action=='reference_parallel':
        meta=json.loads((RUN/'sources/zenodo17521879.json').read_text())
        url=meta['files'][0]['links']['self']
        member=next(x for x in json.loads((RUN/'zip_directory.json').read_text()) if x['name'].endswith('GSE159677_filtered_batch_corrected_clustered_annotated.rds'))
        dest=RUN/'sources'/Path(member['name']).name
        if dest.exists():raise RuntimeError('Reference already staged; do not redownload')
        prefix=dest.with_suffix('.rds.deflate.partial');prefix_size=prefix.stat().st_size
        # Previously verified range response records this exact member payload origin.
        start=11204
        assert any('bytes 11204-1085419961/1095854070' in line for line in LOG.read_text().splitlines())
        chunk_dir=RUN/'sources/reference_chunks';chunk_dir.mkdir(exist_ok=True)
        chunk_size=16*1024*1024
        jobs=[(offset,min(chunk_size,member['compressed_bytes']-offset)) for offset in range(prefix_size,member['compressed_bytes'],chunk_size)]
        failure_lock=threading.Lock(); failure_count=0; stop=threading.Event()
        event('parallel_transfer_resume',workers=4,internal_threads=1,prefix_bytes=prefix_size,chunk_bytes=chunk_size,old_transfer_stopped=True)
        def get_chunk(job):
            nonlocal failure_count
            offset,n=job;path=chunk_dir/f'{offset:012d}.deflate'
            if path.exists():
                assert path.stat().st_size==n;return path
            for attempt in (1,2):
                if stop.is_set():raise RuntimeError('Transfer retry budget stopped')
                part=path.with_suffix(f'.attempt{attempt}.partial')
                if part.exists():raise RuntimeError('Prior partial requires inspection')
                event('chunk_start',offset=offset,bytes=n,attempt=attempt)
                try:
                    req=urllib.request.Request(url,headers={'Range':f'bytes={start+offset}-{start+offset+n-1}'})
                    with urllib.request.urlopen(req,timeout=45) as r,part.open('wb') as out:
                        expected=f'bytes {start+offset}-{start+offset+n-1}/{meta["files"][0]["size"]}'
                        if r.status!=206 or r.headers.get('Content-Range')!=expected:raise ValueError('Range identity mismatch')
                        received=0
                        while True:
                            block=r.read(1024*1024)
                            if not block:break
                            out.write(block);received+=len(block)
                            if received>n:raise ValueError('Range size overflow')
                    assert received==n,'Truncated range'
                    part.rename(path);event('chunk_complete',offset=offset,bytes=n);return path
                except Exception as exc:
                    with failure_lock:failure_count+=1; count=failure_count
                    event('chunk_error',offset=offset,attempt=attempt,error=repr(exc),global_failure_count=count)
                    if count>=2 or isinstance(exc,ValueError) or getattr(exc,'code',0) in (401,403):stop.set();raise
                    time.sleep(60)
            raise RuntimeError('Unreachable')
        paths={};completed=prefix_size
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            futures={pool.submit(get_chunk,j):j for j in jobs}
            for f in concurrent.futures.as_completed(futures):
                job=futures[f];paths[job[0]]=f.result();completed+=job[1]
                print(f'staged {completed}/{member["compressed_bytes"]}',flush=True)
        dec=zlib.decompressobj(-15);crc=0;size=0;sha=hashlib.sha256()
        staged=dest.with_suffix('.rds.extracting')
        with staged.open('wb') as out:
            for part in [prefix]+[paths[o] for o,n in jobs]:
                with part.open('rb') as src:
                    for block in iter(lambda:src.read(1024*1024),b''):
                        raw=dec.decompress(block);out.write(raw);crc=zlib.crc32(raw,crc);size+=len(raw);sha.update(raw)
            raw=dec.flush();out.write(raw);crc=zlib.crc32(raw,crc);size+=len(raw);sha.update(raw)
        assert dec.eof and size==member['bytes'] and crc==member['crc32'],'Member integrity mismatch'
        staged.rename(dest)
        receipt=dict(file=dest.name,bytes=size,sha256=sha.hexdigest(),zip_member_crc32=crc,member_crc_match=True,full_zip_MD5_checked=False,bulk_read=False,expression_read=False)
        (RUN/'reference_staging_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
        event('reference_staged',**receipt);print(json.dumps(receipt));return
    if a.action=='reference':
        # Only the published GSE159677 reference member; never fetch/read bulk RDS.
        meta=json.loads((RUN/'sources/zenodo17521879.json').read_text())
        url=meta['files'][0]['links']['self']
        entries=json.loads((RUN/'zip_directory.json').read_text())
        member=next(x for x in entries if x['name'].endswith('GSE159677_filtered_batch_corrected_clustered_annotated.rds'))
        dest=RUN/'sources'/Path(member['name']).name
        if dest.exists():event('reference_reused',bytes=dest.stat().st_size);return
        # Range headers and data live in a single fixed published member.
        offset=member['offset']
        req=urllib.request.Request(url,headers={'Range':f'bytes={offset}-{offset+29}'})
        with urllib.request.urlopen(req,timeout=45) as r:
            if r.status!=206:raise ValueError('Range unavailable')
            header=r.read(31)
        if len(header)!=30 or header[:4]!=b'PK\x03\x04':raise ValueError('Invalid ZIP local header')
        values=struct.unpack('<4s5H3I2H',header)
        start=offset+30+values[-2]+values[-1];end=start+member['compressed_bytes']-1
        compressed=dest.with_suffix('.rds.deflate.partial')
        for attempt in (1,2):
            done=compressed.stat().st_size if compressed.exists() else 0
            if done==member['compressed_bytes']:break
            event('reference_download_start',url=url,attempt=attempt,start=start+done,end=end,remaining=member['compressed_bytes']-done)
            try:
                req=urllib.request.Request(url,headers={'Range':f'bytes={start+done}-{end}'})
                with urllib.request.urlopen(req,timeout=45) as r, compressed.open('ab') as out:
                    if r.status!=206:raise ValueError('Range unavailable; no fallback bulk download')
                    event('reference_response',status=r.status,content_range=r.headers.get('Content-Range'))
                    progress=done
                    while True:
                        block=r.read(4*1024*1024)
                        if not block:break
                        out.write(block);done+=len(block)
                        if done>member['compressed_bytes']:raise ValueError('Member size overflow')
                        if done-progress>=64*1024*1024:
                            event('reference_download_progress',bytes=done);print(f'reference member {done}/{member["compressed_bytes"]}',flush=True);progress=done
                if done!=member['compressed_bytes']:raise IOError('Truncated member')
                event('reference_download_complete',bytes=done);break
            except Exception as exc:
                event('reference_download_error',attempt=attempt,error=repr(exc))
                if isinstance(exc,ValueError) or getattr(exc,'code',0) in (401,403) or attempt==2:raise
                time.sleep(60)
        dec=zlib.decompressobj(-15);crc=0;size=0;sha=hashlib.sha256()
        staged=dest.with_suffix('.rds.extracting')
        with compressed.open('rb') as src,staged.open('wb') as out:
            for block in iter(lambda:src.read(1024*1024),b''):
                raw=dec.decompress(block);out.write(raw);crc=zlib.crc32(raw,crc);size+=len(raw);sha.update(raw)
            raw=dec.flush();out.write(raw);crc=zlib.crc32(raw,crc);size+=len(raw);sha.update(raw)
        assert dec.eof and size==member['bytes'] and crc==member['crc32'], 'member integrity conflict'
        staged.rename(dest)
        receipt=dict(file=dest.name,bytes=size,sha256=sha.hexdigest(),zip_member_crc32=crc,member_crc_match=True,full_zip_MD5_checked=False,bulk_read=False,expression_read=False)
        (RUN/'reference_staging_receipt.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8')
        event('reference_staged',**receipt);print(json.dumps(receipt));return
    if a.action=='zip_directory':
        meta=fetch('https://zenodo.org/api/records/17521879','zenodo17521879.json',2_000_000)
        data=json.loads(meta.read_text(encoding='utf-8'))
        files=data['files']; assert len(files)==1
        f=files[0]; url=f['links']['self']; size=f['size']
        event('zenodo_file_metadata',name=f['key'],bytes=size,checksum=f['checksum'],url=url)
        class RemoteFile(io.RawIOBase):
            def __init__(self):self.pos=0
            def seekable(self):return True
            def readable(self):return True
            def tell(self):return self.pos
            def seek(self,offset,whence=0):
                self.pos=offset if whence==0 else (self.pos+offset if whence==1 else size+offset)
                return self.pos
            def read(self,n=-1):
                n=size-self.pos if n<0 else min(n,size-self.pos)
                if n==0:return b''
                if n>2_000_000:raise ValueError('Directory-only scope cap')
                start=self.pos;end=start+n-1
                req=urllib.request.Request(url,headers={'Range':f'bytes={start}-{end}','User-Agent':'research-metadata-readiness/1.0'})
                event('range_start',start=start,end=end,url=url)
                with urllib.request.urlopen(req,timeout=45) as response:
                    if response.status!=206:raise ValueError('Server did not honor Range; no whole archive read')
                    out=response.read(n+1)
                    if len(out)!=n:raise ValueError(f'Unexpected range length {len(out)} != {n}')
                event('range_complete',start=start,end=end,bytes=len(out));self.pos+=n
                return out
        with zipfile.ZipFile(RemoteFile()) as z:
            entries=[{'name':i.filename,'bytes':i.file_size,'compressed_bytes':i.compress_size,'compression':i.compress_type,'offset':i.header_offset,'crc32':i.CRC} for i in z.infolist()]
        (RUN/'zip_directory.json').write_text(json.dumps(entries,indent=2),encoding='utf-8')
        print(json.dumps(entries,indent=2));return
    dest=fetch('https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4837nnn/GSM4837528/suppl/GSM4837528_Aggregated.Sample.Meta.txt.gz','GSM4837528_Aggregated.Sample.Meta.txt.gz',20_000_000)
    with gzip.open(dest,'rt') as f:
        rows=list(csv.reader(f,delimiter='\t'))
    preview={'rows':len(rows)-1,'header':rows[0],'preview':rows[1:4]}
    (RUN/'metadata_preview.json').write_text(json.dumps(preview,indent=2),encoding='utf-8')
    event('metadata_read', rows=len(rows)-1,header=rows[0],expression_read=False)
    print(json.dumps(preview,indent=2))

if __name__=='__main__':
    try: main()
    except Exception as exc:
        event('execution_error',error=repr(exc));raise
