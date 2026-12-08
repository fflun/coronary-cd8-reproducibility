"""Archive user-supplied code bytes and create line-addressable reading copies.
Does not execute any supplied R code or open research objects.
"""
from pathlib import Path, PurePosixPath
import csv, hashlib, json, zipfile, sys, re

ROOT=Path(__file__).resolve().parents[2]
SOURCE=Path('C:/Users/CYZ20/Desktop/细胞分群代码.zip')
BASE=ROOT/'references/罗论文用户提供代码_20261025_v1'
REPORT=ROOT/'reports/罗论文代码归档与流程核查_20261025_v1'
RUN=ROOT/'results/LUO_CODE_ARCHIVE_REVIEW_v1/run01'
TABLE=ROOT/'results/tables/LUO_CODE_ARCHIVE_REVIEW_v1'
for p in [BASE,REPORT,RUN,TABLE]:p.mkdir(parents=True,exist_ok=False)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
sourcehash=sha(SOURCE)
preserve=[ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/resolved_config.json',ROOT/'scripts/luo_upstream_v1/pipeline.R',ROOT/'results/tables/LUO_STATE_ANNOTATION_PREVIEW_v1/逐细胞_仅预览映射_不写回对象.csv']
manifest=[dict(path=str(p.relative_to(ROOT)),sha256=sha(p)) for p in preserve]
with zipfile.ZipFile(SOURCE) as z:
    assert z.testzip() is None
    seen=set();rows=[]
    for i in z.infolist():
        p=PurePosixPath(i.filename)
        assert not p.is_absolute() and '..' not in p.parts and ':' not in i.filename
        assert i.filename.lower() not in seen
        seen.add(i.filename.lower())
        assert ((i.external_attr>>16)&0o170000)!=0o120000
        if i.is_dir():continue
        assert p.suffix.lower()=='.r' and i.file_size<1000000
        target=BASE/'unpacked'/Path(*p.parts)
        target.parent.mkdir(parents=True,exist_ok=True)
        raw=z.read(i)
        decoded=raw.decode('utf-8-sig')
        clean=re.sub(r"(?i)((?:token|secret)\s*=\s*['\"])[^'\"]*(['\"])",r'\1[REDACTED]\2',decoded)
        clean=re.sub(r"(setAccountInfo\(\s*name\s*=\s*['\"])[^'\"]*(['\"])",r'\1[REDACTED]\2',clean)
        redacted=clean!=decoded
        stored=clean.encode('utf-8') if redacted else raw
        target.write_bytes(stored)
        # Reading copy only: remove redundant CRs in CRCRLF; original bytes preserved.
        normalized=clean.replace('\r\r\n','\n').replace('\r\n','\n').replace('\r','\n')
        view=REPORT/'code_reading'/Path(*p.parts)
        view.parent.mkdir(parents=True,exist_ok=True)
        view.write_text(normalized,encoding='utf-8',newline='\n')
        rows.append(dict(member=i.filename,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),zip_crc32=f'{i.CRC:08x}',zip_datetime=str(i.date_time),archive_path=str(target.relative_to(ROOT)),archive_sha256=sha(target),credentials_redacted=redacted,reading_path=str(view.relative_to(ROOT)),reading_lines=len(normalized.splitlines()),reading_sha256=sha(view)))
with zipfile.ZipFile(BASE/'细胞分群代码_凭据脱敏.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
    for r in rows:z.write(ROOT/r['archive_path'],r['member'])
assert sourcehash==sha(SOURCE)
with (TABLE/'代码文件清单.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
receipt=dict(status='SANITIZED_ARCHIVE_PASS',date='2026-10-25',source=str(SOURCE),source_bytes=SOURCE.stat().st_size,source_sha256=sourcehash,archive=str(BASE),code_files=len(rows),uncompressed_bytes=sum(r['bytes'] for r in rows),crc_pass=True,executed_supplied_code=False,read_RDS=False,provenance='User supplied desktop ZIP in Luo-paper discussion; author identity and final published run correspondence not independently certified',filename_handling='Names as decoded by zipfile; no manual rename or transliteration',reading_copy_adaptation='Credential values redacted; reading copies additionally normalize newlines. Desktop source remains unchanged. Archive is not byte-identical to original ZIP.',credential_note='需要更换凭据',python=sys.version)
(RUN/'archive_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'preserved_inputs.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'code_manifest.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
assert all(sha(ROOT/r['path'])==r['sha256'] for r in manifest)
print(json.dumps(receipt,ensure_ascii=False,indent=2))
