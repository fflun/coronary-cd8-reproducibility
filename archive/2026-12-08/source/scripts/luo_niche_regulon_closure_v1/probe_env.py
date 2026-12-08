"""Initialize LUO_NICHE_REGULON_CLOSURE_v1/run01 administrative_before snapshots
and run a read-free remote environment & package inventory check (NO study .rds read)."""
from pathlib import Path
import sys
import json
import shutil

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01"
R.mkdir(parents=True, exist_ok=True)

before_dir = R / "administrative_before"
if not before_dir.exists():
    before_dir.mkdir(parents=True)
    for nm in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
        shutil.copy2(ROOT / nm, before_dir / nm)

sys.path.insert(0, str(ROOT / "scripts/luo_author_code_v1"))
import transport
transport.RUN = R

code = r"""
from pathlib import Path
import os, json, subprocess

avail = int(next(v for v in Path('/proc/meminfo').read_text().splitlines() if v.startswith('MemAvailable:')).split()[1])
ncpu = len(os.sched_getaffinity(0))
load = os.getloadavg()

# Check R packages across all known libPaths without reading any .rds
r_cmd = '''
.libPaths(c(
  "/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01/task_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library",
  "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib",
  "/home/data/t130627/R_libs",
  .libPaths()
))
cand <- c("CellChat", "nichenetr", "liana", "SingleCellSignalR", "OmniPathR",
          "dorothea", "decoupleR", "AUCell", "viper", "RTN", "SCENIC", "GENIE3",
          "Seurat", "SeuratObject", "Matrix", "edgeR", "limma", "fgsea",
          "igraph", "BiocParallel", "future", "data.table")
ip <- installed.packages()[, c("Package", "Version", "LibPath")]
found <- ip[ip[, "Package"] %in% cand, , drop=FALSE]
res <- lapply(seq_len(nrow(found)), function(i) as.list(found[i, ]))
cat(jsonlite::toJSON(res, auto_unbox=TRUE))
'''
r_out = subprocess.check_output(["Rscript", "-e", r_cmd], text=True)

# Check Python envs and packages
py_envs = [
    "python3",
    "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python"
]
# Also list any conda/venv dirs under /home/data/t130627
extra_envs = []
base_u = Path("/home/data/t130627")
for sub in ["miniconda3/envs", "anaconda3/envs", "envs", ".conda/envs"]:
    p = base_u / sub
    if p.exists():
        for d in sorted(p.iterdir()):
            if (d / "bin/python").exists():
                extra_envs.append(str(d / "bin/python"))

py_info = {}
for pyb in py_envs + extra_envs[:8]:
    try:
        out = subprocess.check_output([pyb, "-c",
            "import importlib.metadata as md, json; "
            "pkgs = ['scanpy','anndata','decoupler','pyscenic','liana','cellphonedb','omnipath','scipy','sklearn','statsmodels','igraph','leidenalg']; "
            "d = {}; "
            "\nfor k in pkgs:\n"
            "  try: d[k] = md.version(k)\n"
            "  except Exception: pass\n"
            "print(json.dumps(d))"
        ], text=True, timeout=15)
        py_info[pyb] = json.loads(out.strip())
    except Exception as e:
        py_info[pyb] = {"error": str(e)}

# Check existence & byte size of GSE314596_integrated_annotated.rds and any lightweight metadata CSVs in /home/data/t130627/coronary_Tcell
ct_root = Path("/home/data/t130627/coronary_Tcell")
rds_full = ct_root / "GSE314596_integrated_annotated.rds"
top_files = []
for f in sorted(ct_root.iterdir()):
    if f.is_file():
        top_files.append({"name": f.name, "bytes": f.stat().st_size})
    elif f.is_dir():
        top_files.append({"dir": f.name})

# Also check if any cellchat/dorothea/regulon/omnipath db files are cached on server
db_hits = []
for pat in ["*cellchat*", "*dorothea*", "*collectri*", "*regulon*", "*ligand*", "*nichenet*", "*motif*"]:
    for hit in list(ct_root.glob("**/" + pat))[:10]:
        db_hits.append(str(hit))

print(json.dumps({
    "avail_GiB": round(avail / (1024**2), 2),
    "ncpu": ncpu,
    "load": load,
    "rds_full_exists": rds_full.exists(),
    "rds_full_bytes": rds_full.stat().st_size if rds_full.exists() else None,
    "r_packages": json.loads(r_out),
    "py_envs": py_info,
    "coronary_Tcell_entries": top_files[:40],
    "cached_dbs": sorted(set(db_hits))[:40],
}))
"""

raw = transport.request("00_probe_env", code, timeout=120)
res = json.loads(raw)
(R / "00_probe_env.json").write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(res, ensure_ascii=False, indent=2))
