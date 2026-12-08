"""Remote worker for LUO_DOWNSTREAM_COMPLETION_v1/run01:
1. Parallel synthetic preflights (R + Scanpy Python, real_data_read = false)
2. R compute (CITE-seq 279-ADT proof + State Wilcox/Paired-edgeR DE + GO/Offline-KEGG/fgsea + Within-C2 Disease Pseudobulk + Trajectory bundle)
3. Scanpy Python compute (PAGA 5-state & 11-cluster + 6-combo k/root DPT + 25-bin multi-modal trajectory dynamics)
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

# 1. Synthetic preflights before reading any real object (reuse already-passed preflight per AGENTS.md)
pf_recs = []
to_run = []
if (d / "r_preflight.json").exists() and json.loads((d / "r_preflight.json").read_text())["status"] == "R_PREFLIGHT_PASS":
    pf_recs.append(json.loads((d / "r_preflight_exit.json").read_text()))
else:
    to_run.append(("r_preflight", RSCRIPT, "r_module_adt_de_pathway.R", "preflight", cores[:2], 32))

if (d / "py_preflight.json").exists() and json.loads((d / "py_preflight.json").read_text())["status"] == "PY_PREFLIGHT_PASS":
    pf_recs.append(json.loads((d / "py_preflight_exit.json").read_text()))
else:
    to_run.append(("py_preflight", SCANPY_PY, "py_module_paga_dpt.py", "preflight", cores[2:4], 24))

if to_run:
    with ThreadPoolExecutor(len(to_run)) as pool:
        futs = [pool.submit(run_step, *t) for t in to_run]
        pf_recs.extend([f.result() for f in futs])

# 2. Formal R compute (single read of LUO_CD8AB_result.rds + bounded_nonRNA_layers.rds; resume_a3 if A1+A2 already saved)
a1_a2_files = [
    "A1_all279_ADT_by_state_and_cluster.csv.gz",
    "A1_all279_ADT_paired_donor_tests.csv",
    "A1_donor_by_broadstate_multimodal.csv.gz",
    "A1_C2_internal_CD69_residency_strata.csv",
    "A2_Wilcox_C2_vs_AllOtherCD8.csv.gz",
    "A2_PairedPB_edgeR_C2_vs_AllOtherCD8.csv.gz",
    "A2_State_ORA_GO_KEGG_all_results.csv.gz",
    "A2_State_fgsea_KEGG_and_Programs.csv.gz",
]
r_phase = "resume_a3" if all((d / fn).exists() for fn in a1_a2_files) else "compute"
r_rec = run_step("r_compute", RSCRIPT, "r_module_adt_de_pathway.R", r_phase, cores[:4], 64)

# 3. Formal Scanpy PAGA + DPT trajectory compute
py_rec = run_step("py_compute", SCANPY_PY, "py_module_paga_dpt.py", "compute", cores[:4], 32)

(d / "complete.json").write_text(json.dumps(dict(
    status="COMPLETE",
    preflights=pf_recs,
    r_compute=r_rec,
    py_compute=py_rec
), indent=2))
