"""Bounded read-only code audit: no RDS, network, mapping or scientific scoring.

Run with Python 3.12+: python code_repro_checks.py --root PROJECT_ROOT
Only the JSON audit receipt is created in the audit directory. R is used for
parse-only syntax checks, never source/eval of scientific entry points.
"""
from pathlib import Path
import argparse, ast, csv, hashlib, importlib.util, itertools, json, math, shutil, subprocess, sys

sys.dont_write_bytecode = True

def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    root = args.root.resolve()
    out = root / "reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01/working/code_test_results.json"
    assert out.parent.is_dir()
    results = []
    def record(name, ok, detail):
        results.append(dict(test=name, passed=bool(ok), detail=detail))

    # Independently model the two frozen predicates, not the saved verdict.
    source09 = (root / "scripts/atlas/09_cd8_identity01.R").read_text(encoding="utf-8")
    source10 = (root / "scripts/atlas/10_cd8_target01.R").read_text(encoding="utf-8")
    assert "state$score_context >= 0.70 & state$hits_context >= 3" in source09
    assert 'state$working_class %in% c("activated_CD8_overlap", "memory_preserving_candidate_context_sparse")' in source10
    checked = high_reachable = provisional_reachable = 0
    for context, hits, earlier in itertools.product([.54, .55, .699, .70, .90], [2,3,4,5], itertools.product([False,True], repeat=7)):
        checked += 1
        dysfunction = context >= .70 and hits >= 3
        activated = context >= .55 and hits >= 3
        working = "earlier_state" if any(earlier) else "dysfunction" if dysfunction else "activated_CD8_overlap" if activated else "memory_preserving_candidate_context_sparse"
        target = context >= .55 and hits >= 3 and working in {"activated_CD8_overlap", "memory_preserving_candidate_context_sparse"}
        high_reachable += target and context >= .70 and hits >= 4
        provisional_reachable += target
    record("historical_high_confidence_predicate_reachability", high_reachable == 0 and provisional_reachable > 0,
           {"synthetic_cases":checked,"high_branch_reachable":high_reachable,"provisional_reachable":provisional_reachable,"meaning":"Defect reproduced; passing test is NOT a valid biological negative test."})

    # Current pure contract module contains no launch; load without bytecode.
    p = root / "scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_delivery_v1.py"
    spec = importlib.util.spec_from_file_location("audited_contract", p)
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    def rejects(fn, message):
        try: fn()
        except mod.ContractError as e: return message in str(e)
        return False
    record("empty_manifest_rejected", rejects(lambda: mod.manifest_index(root, []), "EMPTY_MANIFEST"), "Old E05 defect is fixed in closeout successor.")
    record("empty_input_integrity_rejected", rejects(lambda: mod.input_integrity([], []), "EMPTY_INPUT_INTEGRITY"), "No vacuous all([]) pass.")
    record("path_traversal_rejected", rejects(lambda: mod.logical_path("../outside.csv"), "PATH_TRAVERSAL"), "No writes performed.")
    record("absolute_path_rejected", rejects(lambda: mod.logical_path("C:/outside.csv"), "ABSOLUTE_OR_DRIVE_PATH"), "No writes performed.")
    record("unregistered_required_file_rejected", rejects(lambda: mod.required_coverage(root, {}, ["AGENTS.md"]), "REQUIRED_FILE_NOT_REGISTERED"), "Only existence checked; content untouched.")
    r = {"path":"AGENTS.md", "bytes":(root/"AGENTS.md").stat().st_size, "sha256":hashlib.sha256((root/"AGENTS.md").read_bytes()).hexdigest()}
    record("duplicate_manifest_path_rejected", rejects(lambda: mod.manifest_index(root, [r,r]), "DUPLICATE_NORMALIZED_PATH"), "Tests actual successor module; no formal output mutation.")

    # Existing summary semantics. No new effect calculation.
    summary_path = root / "results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/cohort_direction_summary.csv"
    summary = rows(summary_path)
    fields = ["nominal_candidates","nominal_references","measured_candidates","measured_references","contributing_candidates","contributing_references"]
    na_rows = [r for r in summary if r.get("coverage_status") == "NOT_APPLICABLE"]
    bad = [i for i,r in enumerate(na_rows) if any(r[f] not in ("NA","") for f in fields)]
    record("current_summary_inapplicable_counts_remain_NA", len(na_rows)>0 and not bad, {"rows":len(na_rows),"six_fields":fields,"bad_rows":len(bad)})

    # Recompute 101 deterministic query support rows directly from saved kNN
    # indices and reference labels. This is NOT a new neighbor search.
    mp = root / "results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/mapping"
    toref, selfnn, support = [rows(mp/n) for n in ["nn_toref_indices.csv","nn_self_indices.csv","class_support.csv"]]
    reference = rows(mp/"reference_index_labels.csv")
    label = {int(r["index"]):r["label"] for r in reference}
    classes = [k for k in support[0] if k != "barcode"]
    n = len(support)
    assert n == len(toref) == len(selfnn) == 16323
    sample = sorted({round(i*(n-1)/100) for i in range(101)})
    weights = [.9**i for i in range(5)]
    total = sum(weights); maxerr = 0.0
    for i in sample:
        assert support[i]["barcode"] == toref[i]["barcode"] == selfnn[i]["barcode"]
        estimate = {c:0.0 for c in classes}
        for rank in range(1,6):
            qidx = int(selfnn[i][str(rank)])-1
            for j in range(1,6):
                c = label[int(toref[qidx][str(j)])]
                estimate[c] += weights[rank-1]/(5*total)
        maxerr=max(maxerr,max(abs(estimate[c]-float(support[i][c])) for c in classes))
    record("author_support_101_saved_query_rows", maxerr < 1e-12, {"sampled_rows":len(sample),"query_denominator":n,"classes":len(classes),"maximum_absolute_error":maxerr,"no_new_neighbors":True})

    # Parse actual scientific code and immediate dependencies; never evaluate.
    whitelist = json.loads((out.parent/"code_findings.json").read_text(encoding="utf-8"))["code_whitelist"]
    rfiles=[]; pfiles=[]; absent=[]
    for x in whitelist:
        fp=root/x["path"]
        if not fp.exists(): absent.append(x["path"]);continue
        if fp.suffix.lower()==".r":rfiles.append(fp.relative_to(root).as_posix())
        if fp.suffix.lower()==".py":
            ast.parse(fp.read_text(encoding="utf-8-sig"),filename=x["path"]);pfiles.append(x["path"])
    record("whitelist_sources_present",not absent,{"missing":absent,"total":len(whitelist)})
    record("python_AST_parse",True,{"files":pfiles,"executed":False})
    rscript=shutil.which("Rscript")
    if rscript:
        code='for(p in commandArgs(TRUE)){parse(file=p,encoding="UTF-8")};cat(R.version.string,"\\nPARSE_ONLY_FILES=",length(commandArgs(TRUE)),"\\n",sep="")'
        proc=subprocess.run([rscript,"--vanilla","-e",code,*rfiles],cwd=root,capture_output=True,text=True,timeout=45)
        record("R_parse_only",proc.returncode==0,{"files":len(rfiles),"stdout":proc.stdout.strip(),"stderr":proc.stderr.strip(),"exit":proc.returncode,"scientific_entry_executed":False})
    else: record("R_parse_only",False,{"reason":"LOCAL_R_NOT_AVAILABLE","scientific_entry_executed":False})
    prior_failures = []
    if out.exists():
        previous = json.loads(out.read_text(encoding="utf-8"))
        prior_failures = previous.get("preserved_prior_audit_failures", []) + [r for r in previous.get("tests", []) if not r["passed"]]
    result={"audit":"CORONARY-CD8-END-TO-END-AUDIT-01","scope":"static/synthetic/101 saved-result samples only","RDS_reads":0,"SSH_calls":0,"formal_writes":0,"full_end_to_end_rerun_verified":False,"python_audit_runtime":sys.version,"tests":results,"preserved_prior_audit_failures":prior_failures,"audit_tool_fix":"R parse-only paths now relative ASCII under project cwd; avoids Windows R non-ASCII argv conversion; no scientific code edited"}
    out.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps({"tests":len(results),"passed":sum(r["passed"] for r in results),"output":str(out)},ensure_ascii=False))

if __name__=="__main__":main()
