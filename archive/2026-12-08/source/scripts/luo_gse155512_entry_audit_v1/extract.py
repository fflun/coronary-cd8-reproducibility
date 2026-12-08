"""Read only selected marker counts from frozen original matrices."""
import csv
import gzip
import hashlib
import io
import json
import platform
import sys
from pathlib import Path


def read_panel(stream, sample, requested_cells, genes):
    reader = csv.reader(stream, delimiter='\t')
    header = next(reader)
    assert header[0] == 'gene'
    cells = [sample + '_' + barcode for barcode in header[1:]]
    positions = [(column, cell) for column, cell in enumerate(cells, 1) if cell in requested_cells]
    assert {cell for _, cell in positions} == {cell for cell in requested_cells if cell.startswith(sample + '_')}
    output = {cell: {} for _, cell in positions}
    found = set()
    for row in reader:
        gene = row[0]
        if gene not in genes:
            continue
        assert gene not in found
        found.add(gene)
        for column, cell in positions:
            value = float(row[column])
            assert value >= 0 and value.is_integer()
            output[cell][gene] = int(value)
    return output, found


def main():
    run = Path(sys.argv[1])
    cfg = json.loads((run / 'config.json').read_text())
    fixture = io.StringIO('gene\tA\tB\nCD3E\t2\t0\nCD8A\t0\t3\n')
    result, found = read_panel(fixture, '004', {'004_A', '004_B'}, ['CD3E', 'CD8A', 'CD8B'])
    assert result['004_A']['CD3E'] == 2 and result['004_B']['CD8A'] == 3
    assert 'CD8B' not in found and 'CD8B' not in result['004_A']
    (run / 'extract_preflight.json').write_text(json.dumps(dict(status='PASS', synthetic_only=True, python=platform.python_version(), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), missing_not_zero=True)))
    parent = Path(cfg['parent_remote'])
    old_receipt = json.loads((parent / 'done.json').read_text())
    before = {name: hashlib.sha256((parent / name).read_bytes()).hexdigest() for name in old_receipt['input_hashes']}
    assert before == old_receipt['input_hashes']
    requested = set(cfg['cells'])
    rows = {}
    availability = []
    for sample in cfg['samples']:
        source = parent / 'inputs' / sample['filename']
        with gzip.open(source, 'rt') as stream:
            values, present = read_panel(stream, sample['id'], requested, cfg['genes'])
        rows.update(values)
        availability.extend(dict(sample=sample['id'], gene=gene, available=gene in present) for gene in cfg['genes'])
    assert set(rows) == requested
    with gzip.open(run / 'expanded_marker_counts.csv.gz', 'wt', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['barcode', *cfg['genes']])
        for cell in cfg['cells']:
            writer.writerow([cell, *[rows[cell].get(gene, '') for gene in cfg['genes']]])
    (run / 'marker_availability.json').write_text(json.dumps(availability))
    after = {name: hashlib.sha256((parent / name).read_bytes()).hexdigest() for name in old_receipt['input_hashes']}
    assert before == after
    (run / 'extraction_done.json').write_text(json.dumps(dict(status='COMPLETE', cells=len(rows), genes=len(cfg['genes']), source_hashes=before, input_unchanged=True, new_scientific_fit=False)))


if __name__ == '__main__':
    main()
