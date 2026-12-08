"""Existing-source hash/feature/barcode audit ONLY. Never decompress matrices."""
import csv, gzip, hashlib, json, socket, sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1048576), b''): h.update(b)
    return h.hexdigest()

def main():
    control, output = map(Path, sys.argv[1:])
    assert not output.exists(), 'NO OVERWRITE'
    x = json.loads(control.read_text(encoding='utf-8'))
    def library(lib):
        records = []
        paths = {}
        for r in x['raw_files']:
            if r['library'] != lib: continue
            p = Path(r['path']); n = p.stat().st_size; h = sha(p)
            assert n == int(r['bytes']) and h == r['sha256'], 'RAW HASH CONFLICT: '+str(p)
            records.append(dict(path=str(p), bytes=n, sha256=h, status='PASS', library=lib))
            paths[p.name] = p
        with gzip.open(paths['features.tsv.gz'], 'rt') as f:
            features = [line.rstrip('\r\n').split('\t') for line in f]
        with gzip.open(paths['barcodes.tsv.gz'], 'rt') as f:
            barcodes = [line.strip() for line in f]
        assert len(barcodes) == len(set(barcodes)), 'RAW DUPLICATE WITHIN NAMESPACE'
        inventory = [r for r in x['feature_inventory'] if r['library'] == lib]
        actual = [(i+1, *r[:3]) for i,r in enumerate(features) if r[2] == 'Antibody Capture']
        expected = [(int(r['row_index_1based']),r['feature_id'],r['feature_name'],r['feature_type']) for r in inventory]
        assert actual == expected, 'FEATURE INVENTORY CONFLICT'
        keys = [r for r in x['crosswalk'] if r['library'] == lib]
        assert len({r['join_key'] for r in keys}) == len(keys)
        for r in keys:
            assert barcodes[int(r['raw_column_1based'])-1] == r['raw_barcode'], 'BARCODE CONFLICT'
        return dict(library=lib, raw_files=records, feature_rows=len(features), raw_cells=len(barcodes),
                    antibody_features=len(actual), checkpoint_keys_verified=len(keys), status='PASS')
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(library, ['G3','G4','F7']))
    receipt = dict(task='MA-ID-ADT-01',host=socket.gethostname(),utc=datetime.now(timezone.utc).isoformat(),
                   control_sha256=sha(control), script_sha256=sha(Path(__file__)),workers=2,threads_per_worker=1,
                   matrix_numeric_read=False, feature_barcode_metadata_read=True, libraries=results)
    with output.open('x',encoding='utf-8') as f: json.dump(receipt,f,indent=2)
    print(json.dumps(dict(status='REMOTE_METADATA_HASH_PASS',files=9,libraries=3,matrix_numeric_read=False)))

if __name__ == '__main__': main()
