"""Rewrite speckle-style count/proportion matrices as sample x state tables."""
from pathlib import Path
import csv
from collections import defaultdict

root = Path(__file__).resolve().parents[2]
cd8_path = root / "results" / "tables" / "revision_v5_CD8_reannotation.csv"
out_dir = root / "results" / "tables"

counts = defaultdict(lambda: defaultdict(int))
states = set()
samples = set()
with cd8_path.open(encoding="utf-8") as f:
    r = csv.DictReader(f)
    for row in r:
        if row["dataset"] != "GSE314596" or row["keep_for_type_analysis"] != "TRUE":
            continue
        sid = row["sampleID"]
        st = row["cd8_state_v5"]
        counts[sid][st] += 1
        states.add(st)
        samples.add(sid)

states = sorted(states)
samples = sorted(samples)

def write_mat(path, transform):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sampleID"] + states)
        for sid in samples:
            tot = sum(counts[sid][st] for st in states)
            row = [sid]
            for st in states:
                n = counts[sid][st]
                if transform == "count":
                    row.append(n)
                elif transform == "prop":
                    row.append(round(n / tot, 6) if tot else 0)
                elif transform == "asin":
                    import math
                    p = n / tot if tot else 0
                    row.append(round(math.asin(math.sqrt(p)), 6))
            w.writerow(row)

write_mat(out_dir / "revision_v5_GSE314596_donor_cd8state_counts.csv", "count")
write_mat(out_dir / "revision_v5_GSE314596_donor_cd8state_props.csv", "prop")
write_mat(out_dir / "revision_v5_GSE314596_donor_cd8state_asin.csv", "asin")
print("rewrote 3 donor x state matrices", len(samples), "x", len(states))
