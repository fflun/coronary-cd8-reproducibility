"""Remote worker for LUO_CLOSURE_ERRATA_v2/run01:
1. Parallel synthetic preflights (R sparse truncMean + Phipson-Smyth 2x-perm CellChatDB.human, Python decoupler + binary CSC; real_data_read = false)
2. Formal R compute (150,339 exact ISG closure + 26/26 denominator closure + 1,000-perm global & within-donor stratified adapted CellChatDB.human on GSE314596 & Wirka GSE131778 + fast binary CSC export)
3. Formal Python compute (GSE314596 15,973-cell DoRothEA + decoupler ULM/AUCell with ISG 188-cell state fixed & active-regulon positive counts exported)
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os
import json
import subprocess
import time

d = Path.cwd()
cores = sorted(os.sched_getaffinity(0))
RSCRIPT = "/usr/local/bin/Rscript"
SCANPY_PY = "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python"

base_env = dict(
    os.environ,
    R_LIBS_USER="/home/data/t130627/R_libs",
    RETICULATE_PYTHON=SCANPY_PY,
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    NUMBA_NUM_THREADS="1",
)

def run_step(step_name, exe, script_name, phase, cpus, gb):
    start = time.time()
    cmd = [
        "taskset", "-c", ",".join(map(str, cpus)),
        "prlimit", "--as=" + str(gb * 1024**3),
        exe, str(d / script_name), phase, str(d)
    ]
    with (d / f"{step_name}.log").open("x") as f:
        rc = subprocess.call(cmd, cwd=d, env=base_env, stdout=f, stderr=subprocess.STDOUT)
    rec = dict(step=step_name, phase=phase, exit_code=rc, seconds=round(time.time() - start, 3), cpu=cpus, memory_GiB=gb)
    (d / f"{step_name}_exit.json").write_text(json.dumps(rec, indent=2))
    if rc != 0:
        raise RuntimeError(f"STOP {step_name} (exit={rc})")
    return rec

# 1. Parallel synthetic preflights before reading any real study object
pf_recs = []
to_run = []
if (d / "r_preflight.json").exists() and json.loads((d / "r_preflight.json").read_text())["status"] == "R_PREFLIGHT_PASS":
    pf_recs.append(json.loads((d / "r_preflight_exit.json").read_text()))
else:
    to_run.append(("r_preflight", RSCRIPT, "r_niche_errata_v2.R", "preflight", cores[:2], 32))

if (d / "py_preflight.json").exists() and json.loads((d / "py_preflight.json").read_text())["status"] == "PY_PREFLIGHT_PASS":
    pf_recs.append(json.loads((d / "py_preflight_exit.json").read_text()))
else:
    to_run.append(("py_preflight", SCANPY_PY, "py_regulon_errata_v2.py", "preflight", cores[2:4], 24))

if to_run:
    with ThreadPoolExecutor(len(to_run)) as pool:
        futs = [pool.submit(run_step, *t) for t in to_run]
        pf_recs.extend([f.result() for f in futs])

# 2. Formal R compute (12 cores for 1,000-perm global + 1,000-perm donor-stratified after freeing 7GB Seurat)
if (d / "r_compute_done.json").exists() and json.loads((d / "r_compute_done.json").read_text())["status"] == "R_COMPUTE_COMPLETE":
    r_rec = json.loads((d / "r_compute_exit.json").read_text())
else:
    r_rec = run_step("r_compute", RSCRIPT, "r_niche_errata_v2.R", "compute", cores[:12], 128)

# 3. Formal Python compute (4 cores)
if (d / "py_compute_done.json").exists() and json.loads((d / "py_compute_done.json").read_text())["status"] == "PY_COMPUTE_COMPLETE":
    py_rec = json.loads((d / "py_compute_exit.json").read_text())
else:
    py_rec = run_step("py_compute", SCANPY_PY, "py_regulon_errata_v2.py", "compute", cores[:4], 48)

(d / "complete.json").write_text(json.dumps(dict(
    status="COMPLETE",
    preflights=pf_recs,
    r_compute=r_rec,
    py_compute=py_rec,
), indent=2))
