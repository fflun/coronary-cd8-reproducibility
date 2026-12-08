from pathlib import Path
from collections import Counter

path = Path("/home/data/t130627/project_TLO/data_raw/ASCVD/unused/GSE196943_gz/GSE196943/GSE196943_counts_matrix.txt")
with path.open("r", encoding="utf-8", errors="replace") as handle:
    header = handle.readline().strip().split()
    first_gene = handle.readline().strip().split()

cells = header
print("n_cells", len(cells))
print("n_fields_first_gene", len(first_gene))
print("first_cells", cells[:10])
print("last_cells", cells[-10:])
print("suffixes", Counter(x.rsplit("_", 1)[-1] for x in cells).most_common())
print("sample_prefixes", Counter(x.split("_")[0] for x in cells).most_common(20))
print("first_gene", first_gene[0] if first_gene else None)
print("counts_after_gene", len(first_gene) - 1 if first_gene else None)
