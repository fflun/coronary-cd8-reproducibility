"""Remote worker: synthetic preflight -> single-read extraction -> 2 isolated parallel fits."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os
import json
import subprocess
import time

d = Path.cwd()
cores = sorted(os.sched_getaffinity(0))
env = dict(
    os.environ,
    R_LIBS_USER="/home/data/t130627/R_libs",
    OMP_NUM_THREADS="4",
    OPENBLAS_NUM_THREADS="4",
    MKL_NUM_THREADS="4",
    NUMBA_NUM_THREADS="1",
)

def run(phase, cpus, gb):
    start = time.time()
    cmd = [
        "taskset", "-c", ",".join(map(str, cpus)),
        "prlimit", "--as=" + str(gb * 1024**3),
        "/usr/local/bin/Rscript", str(d / "pipeline.R"), phase, str(d)
    ]
    with (d / (phase + ".log")).open("x") as f:
        rc = subprocess.call(cmd, cwd=d, env=env, stdout=f, stderr=subprocess.STDOUT)
    rec = dict(phase=phase, exit_code=rc, seconds=time.time() - start, cpu=cpus, memory_GiB=gb)
    (d / (phase + "_exit.json")).write_text(json.dumps(rec, indent=2))
    if rc:
        raise RuntimeError("STOP " + phase)
    return rec

run("preflight", cores[:4], 32)
run("extract", cores[:4], 96)
with ThreadPoolExecutor(2) as pool:
    out = list(pool.map(lambda t: run(*t), [("LUO_CD8AB", cores[:4], 32), ("LUO_CD8A", cores[4:8], 32)]))
(d / "complete.json").write_text(json.dumps(dict(status="COMPLETE", fits=out), indent=2))
