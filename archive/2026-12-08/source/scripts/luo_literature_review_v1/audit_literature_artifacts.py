"""Validate and inventory literature artifacts only; never load study data."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import unquote, urlsplit
from datetime import datetime, timezone
import hashlib
import json
import platform
import re
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / 'reports/陆瑶团队血管单细胞论文方法核查_20261023_v1'
SOURCES = REPORT / 'sources'


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.targets = []

    def handle_starttag(self, tag, attrs):
        self.targets.extend(value for key, value in attrs if key in ('src', 'href'))


def main():
    errors = []
    checked_links = 0
    for path in REPORT.glob('*'):
        if path.suffix == '.md':
            targets = re.findall(r'\]\(([^)]+)\)', path.read_text(encoding='utf-8'))
        elif path.suffix == '.html':
            parser = Links()
            parser.feed(path.read_text(encoding='utf-8'))
            targets = parser.targets
        else:
            continue
        for target in targets:
            url = urlsplit(target)
            if url.scheme or not url.path:
                continue
            checked_links += 1
            if not (path.parent / unquote(url.path)).exists():
                errors.append(f'Missing local link: {path.name}: {target}')
    zip_checks = []
    for path in SOURCES.glob('*.zip'):
        with zipfile.ZipFile(path) as archive:
            bad = archive.testzip()
            if bad:
                errors.append(f'ZIP CRC failure: {path.name}: {bad}')
            zip_checks.append({'file': path.name, 'members': len(archive.namelist()), 'crc_ok': bad is None})
    text_checks = []
    for path in SOURCES.glob('*_full.json'):
        article = json.loads(path.read_text(encoding='utf-8'))
        full = len(article['full_text']) == article['total_text_chars'] and not article['truncated']
        if not full:
            errors.append(f'Incomplete body: {path.name}')
        text_checks.append({'pmcid': article['pmcid'], 'chars': len(article['full_text']), 'complete': full})
    files = []
    for path in sorted(SOURCES.rglob('*')):
        if path.is_file():
            files.append({'path': path.relative_to(REPORT).as_posix(), 'bytes': path.stat().st_size,
                          'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
    result = {'generated_utc': datetime.now(timezone.utc).isoformat(), 'purpose': 'Literature artifact verification; no scientific analysis',
              'python': platform.python_version(), 'local_links_checked': checked_links,
              'zip_checks': zip_checks, 'full_text_checks': text_checks, 'errors': errors, 'source_files': files}
    (REPORT / '来源与文件校验.json').write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k: v for k, v in result.items() if k != 'source_files'}, ensure_ascii=False, indent=2))
    return bool(errors)


if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    raise SystemExit(main())
