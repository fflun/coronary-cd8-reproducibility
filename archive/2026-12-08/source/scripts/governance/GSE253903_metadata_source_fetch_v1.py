"""Bounded public-metadata retrieval only; no expression, SSH, or protected writes."""
import argparse
import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_GSE253903_METADATA_REVIEW_01_v1/sources'
OUT.mkdir(parents=True, exist_ok=True)

def now():
    return datetime.now(timezone.utc).isoformat()

def main():
    p = argparse.ArgumentParser()
    p.add_argument('name')
    p.add_argument('url')
    a = p.parse_args()
    assert Path(a.name).name == a.name
    target = OUT / a.name
    receipt = OUT / (a.name + '.receipt.json')
    if receipt.exists() or target.exists():
        raise SystemExit('Prior evidence exists; do not overwrite or retry a completed source.')
    record = {'url': a.url, 'destination': str(target), 'scope': 'PUBLIC_METADATA_ONLY', 'attempts': []}
    for i in range(2):
        row = {'attempt': i + 1, 'start_utc': now()}
        try:
            req = urllib.request.Request(a.url, headers={'User-Agent': 'GSE253903-metadata-review/1.0'})
            with urllib.request.urlopen(req, timeout=45) as response:
                payload = response.read(60 * 1024 * 1024 + 1)
                if len(payload) > 60 * 1024 * 1024:
                    raise ValueError('Public document exceeds 60 MiB cap.')
                row.update(http_status=response.status, final_url=response.url,
                           content_type=response.headers.get('Content-Type'), bytes=len(payload))
                if b'recaptcha' in payload[:20000].lower() or b'checking your browser' in payload[:20000].lower():
                    raise PermissionError('Browser verification page; no retry or bypass.')
                target.write_bytes(payload)
                row.update(ok=True, sha256=hashlib.sha256(payload).hexdigest())
        except Exception as exc:
            row.update(ok=False, error=f'{type(exc).__name__}: {exc}')
        row['end_utc'] = now()
        record['attempts'].append(row)
        receipt.write_text(json.dumps(record, indent=2), encoding='utf-8')
        print(json.dumps(row), flush=True)
        if row['ok']:
            return
        if 'HTTP Error 403' in row['error'] or 'HTTP Error 401' in row['error'] or 'PermissionError' in row['error']:
            break
        if i == 0:
            time.sleep(60)
    raise SystemExit(2)

if __name__ == '__main__':
    main()
