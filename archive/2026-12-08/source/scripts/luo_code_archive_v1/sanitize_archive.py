"""Remove unrelated credential values from only newly created review artifacts."""
from pathlib import Path
import re,json,csv,zipfile,hashlib
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'references/罗论文用户提供代码_20261025_v1'
REPORT=ROOT/'reports/罗论文代码归档与流程核查_20261025_v1'
RUN=ROOT/'results/LUO_CODE_ARCHIVE_REVIEW_v1/run01'
TABLE=ROOT/'results/tables/LUO_CODE_ARCHIVE_REVIEW_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
rows=json.loads((RUN/'code_manifest.json').read_text(encoding='utf-8'))
for r in rows:
    p=ROOT/r['archive_path'];raw=p.read_bytes();txt=raw.decode('utf-8-sig')
    clean=re.sub(r"(?i)((?:token|secret)\s*=\s*['\"])[^'\"]*(['\"])",r'\1[REDACTED]\2',txt)
    clean=re.sub(r"(setAccountInfo\(\s*name\s*=\s*['\"])[^'\"]*(['\"])",r'\1[REDACTED]\2',clean)
    changed=clean!=txt
    if changed:p.write_bytes(clean.encode('utf-8'))
    view=ROOT/r['reading_path']
    view.write_text(clean.replace('\r\r\n','\n').replace('\r\n','\n').replace('\r','\n'),encoding='utf-8',newline='\n')
    r.update(archive_sha256=sha(p),credentials_redacted=changed,reading_sha256=sha(view))
newzip=BASE/'细胞分群代码_凭据脱敏.zip'
assert not newzip.exists()
with zipfile.ZipFile(newzip,'w',compression=zipfile.ZIP_DEFLATED) as z:
    for r in rows:z.write(ROOT/r['archive_path'],r['member'])
# Only delete the exact duplicate created by this turn, never the desktop source.
duplicate=BASE/'细胞分群代码.zip'
assert duplicate.resolve().parent==BASE.resolve()
receipt=json.loads((RUN/'archive_receipt.json').read_text(encoding='utf-8'))
assert sha(duplicate)==receipt['source_sha256']
duplicate.unlink()
receipt.update(status='SANITIZED_ARCHIVE_PASS',reading_copy_adaptation='Unrelated credential values redacted in project archive and reading copies; reading copies additionally normalize newlines. Desktop original unchanged; archive ZIP not byte-identical.',credential_note='需要更换凭据',sanitized_zip_sha256=sha(newzip),redacted_files=sum(r['credentials_redacted'] for r in rows))
assert sha(Path(receipt['source']))==receipt['source_sha256']
(RUN/'archive_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'code_manifest.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding='utf-8')
with (TABLE/'代码文件清单.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('Sanitized project copies; desktop original unchanged; credential values not printed.')
