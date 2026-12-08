"""Independent arithmetic verification of the frozen paired-memory task.

Only reads the small extracted count sidecar and frozen CSV provenance. It never
opens H5AD, imports the execution script, or reads a source expression matrix.
Outputs are restricted to independent_* files in the already existing run01.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path


TASK = "HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01"
PATIENTS = ("CAR5", "CAR6", "CAR9", "CAR10", "CAR16")
GENES = ("TCF7", "LEF1", "CCR7", "SELL", "IL7R", "LTB", "MAL", "BCL2")
EXPECTED = {
    "CAR5": {"Control": 75, "Plaque": 66},
    "CAR6": {"Control": 140, "Plaque": 47},
    "CAR9": {"Control": 123, "Plaque": 136},
    "CAR10": {"Control": 21, "Plaque": 29},
    "CAR16": {"Control": 73, "Plaque": 89},
}
NA = {"", "NA", "NaN", "nan", "None", "null", "NOT_EVALUATED"}


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def number(value):
    if value is None or str(value) in NA:
        return None
    result = float(value)
    return result if math.isfinite(result) else None


def boolean(value):
    if str(value).lower() in {"true", "1"}:
        return True
    if str(value).lower() in {"false", "0"}:
        return False
    raise ValueError(f"Missing or nonboolean flag: {value!r}")


def file_sha256(path):
    with Path(path).open("rb") as stream:
        result = hashlib.file_digest(stream, "sha256").hexdigest()
    return result


class Checks:
    def __init__(self):
        self.rows = []

    def check(self, name, passed, observed=None, expected=None):
        self.rows.append({"check": name, "passed": bool(passed),
                          "observed": observed, "expected": expected})

    def equal(self, name, observed, expected):
        self.check(name, observed == expected, observed, expected)

    def close(self, name, observed, expected):
        observed = number(observed)
        expected = number(expected)
        if observed is None or expected is None:
            good = observed is expected
        else:
            good = math.isclose(observed, expected, rel_tol=1e-10, abs_tol=1e-11)
        self.check(name, good, observed, expected)


def summarize(values):
    """Descriptive equal-patient summaries; <3 patients has no group result."""
    if len(values) < 3:
        return {"n": len(values), "mean": None, "median": None, "min": None,
                "max": None, "positive": None, "negative": None, "zero": None}
    return {"n": len(values), "mean": statistics.fmean(values),
            "median": statistics.median(values), "min": min(values),
            "max": max(values), "positive": sum(x > 0 for x in values),
            "negative": sum(x < 0 for x in values), "zero": sum(x == 0 for x in values)}


def paired(scores, keys, patient_by_key, condition_by_key, minimum=20):
    groups = defaultdict(list)
    for key in keys:
        groups[(patient_by_key[key], condition_by_key[key])].append(scores[key])
    output = {}
    for patient in PATIENTS:
        control = groups[(patient, "Control")]
        plaque = groups[(patient, "Plaque")]
        eligible = len(control) >= minimum and len(plaque) >= minimum
        control_median = statistics.median(control) if control else None
        plaque_median = statistics.median(plaque) if plaque else None
        diagnostic_delta = (plaque_median - control_median
                            if control_median is not None and plaque_median is not None else None)
        output[patient] = {
            "n_control": len(control), "n_plaque": len(plaque),
            "median_control": control_median, "median_plaque": plaque_median,
            "eligible": eligible, "diagnostic_delta": diagnostic_delta,
            "delta": diagnostic_delta if eligible else None,
        }
    return output


def source_inputs(workspace):
    tables = workspace / "results" / "tables"
    ledger_path = tables / "HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv"
    overlay_path = tables / "HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1_cell_evidence_overlay.csv"
    depth_path = tables / "HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1_within_patient_common_depth_diagnostics.csv"
    ledger = read_csv(ledger_path)
    overlay = {row["cell_key"]: row for row in read_csv(overlay_path)}
    depth = {(row["patient"], row["condition"]): row for row in read_csv(depth_path)
             if row["layer"] == "cb"}
    return ledger, overlay, depth, [ledger_path, overlay_path, depth_path]


def synthetic_selftest(checks):
    checks.close("selftest_zero_score", statistics.fmean([math.log1p(0)] * 8), 0)
    checks.close("selftest_normalization", math.log1p(10000 * 1 / 10000), math.log(2))
    checks.close("selftest_odd_median", statistics.median([1, 0, 8]), 1)
    checks.close("selftest_even_median", statistics.median([1, 0, 8, 3]), 2)
    checks.close("selftest_na_preservation", number("NA"), None)
    checks.equal("selftest_no_two_patient_mean", summarize([1.0, 2.0])["mean"], None)
    checks.close("selftest_equal_patient_mean", summarize([1.0, -1.0, 3.0])["mean"], 1.0)


def reconstruct(workspace, checks):
    """Reconstruct keys, exact scores and prospective sensitivity memberships."""
    ledger, overlay, depth, read_paths = source_inputs(workspace)
    accepted = [row for row in ledger if boolean(row["broad_entry_accepted"])]
    checks.equal("frozen_author_ledger_count", len(ledger), 1894)
    checks.equal("frozen_broad_entry_count", len(accepted), 1742)
    expected_rows = {row["cell_key"]: row for row in accepted if row["patient"] in PATIENTS}
    checks.equal("frozen_computation_keys", len(expected_rows), 799)
    score_path = workspace / "results" / "tables" / f"{TASK}_v1_cell_memory_scores.csv"
    extracted = read_csv(score_path)
    rows = {row["cell_key"]: row for row in extracted}
    checks.equal("extracted_rows", len(extracted), 799)
    checks.equal("extracted_unique_keys", len(rows), len(extracted))
    checks.equal("extracted_key_set", set(rows) == set(expected_rows), True)
    patient_by_key = {key: row["patient"] for key, row in expected_rows.items()}
    condition_by_key = {key: row["condition"] for key, row in expected_rows.items()}
    expected_counts = Counter((row["patient"], row["condition"]) for row in expected_rows.values())
    for patient in PATIENTS:
        for condition in ("Control", "Plaque"):
            checks.equal(f"coverage_{patient}_{condition}", expected_counts[(patient, condition)],
                         EXPECTED[patient][condition])
    score = {"cb": {}, "raw": {}}
    log_values = {"cb": {}, "raw": {}}
    for key, row in rows.items():
        reference = expected_rows[key]
        checks.equal(f"patient_{key}", row["patient"], reference["patient"])
        checks.equal(f"condition_{key}", row["condition"], reference["condition"])
        checks.equal(f"evidence_stratum_{key}", row["evidence_stratum"], reference["evidence_stratum"])
        for layer, old_total_field in (("cb", "cellbender_counts"), ("raw", "raw_counts")):
            total = number(row[f"total_{layer}"])
            checks.check(f"positive_total_{layer}_{key}", total is not None and total > 0, total, ">0")
            checks.close(f"total_from_frozen_sidecar_{layer}_{key}", total, overlay[key][old_total_field])
            if total is None or total <= 0:
                raise ValueError("Invalid extracted total; cannot verify scoring")
            logs = []
            for gene in GENES:
                count = number(row[f"count_{layer}_{gene}"])
                checks.check(f"integer_count_{layer}_{gene}_{key}",
                             count is not None and count >= 0 and count.is_integer(), count, "nonnegative integer")
                if count is None or count < 0:
                    raise ValueError("Invalid extracted count")
                value = math.log1p(10000 * count / total)
                logs.append(value)
                checks.close(f"log_{layer}_{gene}_{key}", row[f"log_{layer}_{gene}"], value)
            log_values[layer][key] = logs
            score[layer][key] = statistics.fmean(logs)
            checks.close(f"score_{layer}_{key}", row[f"score_{layer}"], score[layer][key])
    keys = set(expected_rows)
    variants = {"primary": (keys, "cb", 20)}
    patient_subsets = {
        "high_coverage": ({"CAR5", "CAR9", "CAR16"}, 50),
        "same_batch": ({"CAR5", "CAR6", "CAR9", "CAR10"}, 20),
        "sample_bridge": ({"CAR9", "CAR10", "CAR16"}, 20),
        "same_batch_and_bridge": ({"CAR9", "CAR10"}, 20),
    }
    for name, (patients, minimum) in patient_subsets.items():
        variants[name] = ({key for key in keys if patient_by_key[key] in patients}, "cb", minimum)
    common_depth = set()
    for key in keys:
        bounds = depth[(patient_by_key[key], condition_by_key[key])]
        low, high = number(bounds["common_low"]), number(bounds["common_high"])
        total = float(overlay[key]["cellbender_counts"])
        if low is not None and high is not None and low <= total <= high:
            common_depth.add(key)
    variants["common_depth"] = (common_depth, "cb", 20)
    variants["raw_layer"] = (keys, "raw", 20)
    variants["P1_P2"] = ({key for key in keys if expected_rows[key]["evidence_stratum"] in {"DIRECT_P1", "PARTIAL_P2"}}, "cb", 20)
    variants["P3"] = ({key for key in keys if expected_rows[key]["evidence_stratum"] == "AUTHOR_CONTEXT_UNDERDETECTED_P3"}, "cb", 20)
    variants["exclude_doublet_warning"] = ({key for key in keys if not boolean(expected_rows[key]["doublet_score_warning"])}, "cb", 20)
    variants["exclude_raw_conflict"] = ({key for key in keys if not boolean(expected_rows[key]["raw_conflict"])}, "cb", 20)
    for patient in PATIENTS:
        variants[f"LOO_{patient}"] = ({key for key in keys if patient_by_key[key] != patient}, "cb", 20)
    paired_results = {name: paired(score[layer], selected, patient_by_key, condition_by_key, minimum)
                      for name, (selected, layer, minimum) in variants.items()}
    leave_gene_out = {}
    for index, gene in enumerate(GENES):
        reduced = {key: statistics.fmean(values[:index] + values[index + 1:])
                   for key, values in log_values["cb"].items()}
        leave_gene_out[gene] = paired(reduced, keys, patient_by_key, condition_by_key)
    return {"score": score, "rows": rows, "variants": variants, "paired": paired_results,
            "leave_gene_out": leave_gene_out, "inputs": read_paths + [score_path]}


def compare_outputs(workspace, reconstructed, checks):
    tables = workspace / "results" / "tables"
    paths = {}
    for name in ("paired_primary", "sensitivity", "sensitivity_membership", "sensitivity_summary",
                 "leave_one_gene_out", "gene_omission_summary"):
        paths[name] = tables / f"{TASK}_v1_{name}.csv"
    baseline = reconstructed["paired"]["primary"]
    primary = read_csv(paths["paired_primary"])
    checks.equal("primary_rows", len(primary), 5)
    checks.equal("primary_patient_set", {row["patient"] for row in primary} == set(PATIENTS), True)
    for row in primary:
        patient = row["patient"]
        expected = baseline[patient]
        for column, field in (("n_Control", "n_control"), ("n_Plaque", "n_plaque"),
                              ("median_Control", "median_control"), ("median_Plaque", "median_plaque"),
                              ("delta", "delta")):
            checks.close(f"primary_{column}_{patient}", row[column], expected[field])
    membership_rows = read_csv(paths["sensitivity_membership"])
    actual_membership = defaultdict(set)
    for row in membership_rows:
        actual_membership[row["variant"]].add(row["cell_key"])
    unique = {(row["variant"], row["cell_key"]) for row in membership_rows}
    checks.equal("sensitivity_membership_no_duplicates", len(unique), len(membership_rows))
    for name, (expected_keys, _layer, _minimum) in reconstructed["variants"].items():
        checks.equal(f"membership_{name}", actual_membership[name] == expected_keys, True)
    checks.equal("membership_variant_set", set(actual_membership) == set(reconstructed["variants"]), True)
    sensitivity_rows = read_csv(paths["sensitivity"])
    sensitivity = {(row["variant"], row["patient"]): row for row in sensitivity_rows}
    checks.equal("sensitivity_no_duplicate_pair", len(sensitivity), len(sensitivity_rows))
    expected_pairs = {(name, patient) for name in reconstructed["variants"] for patient in PATIENTS}
    checks.equal("sensitivity_complete_pair_set", set(sensitivity) == expected_pairs, True)
    for name, pairs in reconstructed["paired"].items():
        for patient, expected in pairs.items():
            row = sensitivity[(name, patient)]
            checks.equal(f"eligible_{name}_{patient}", boolean(row["eligible"]), expected["eligible"])
            for column, field in (("n_Control", "n_control"), ("n_Plaque", "n_plaque"),
                                  ("median_Control", "median_control"), ("median_Plaque", "median_plaque"),
                                  ("delta", "delta")):
                checks.close(f"sensitivity_{column}_{name}_{patient}", row[column], expected[field])
            if "diagnostic_delta" in row:
                checks.close(f"sensitivity_diagnostic_delta_{name}_{patient}", row["diagnostic_delta"],
                             expected["diagnostic_delta"])
            checks.close(f"same_patient_baseline_{name}_{patient}", row["same_patient_baseline_delta"],
                         baseline[patient]["delta"])
            if not expected["eligible"]:
                checks.check(f"reason_for_ineligible_{name}_{patient}", row["reason"] not in NA,
                             row["reason"], "explicit reason")
    summary_rows = read_csv(paths["sensitivity_summary"])
    summary_rows_by_name = {row["variant"]: row for row in summary_rows}
    checks.equal("summary_no_duplicates", len(summary_rows_by_name), len(summary_rows))
    checks.equal("summary_variant_set", set(summary_rows_by_name) == set(reconstructed["variants"]), True)
    numerical_fields = (("mean_delta", "mean"), ("median_delta", "median"),
                        ("min_delta", "min"), ("max_delta", "max"),
                        ("n_positive", "positive"), ("n_negative", "negative"), ("n_zero", "zero"))
    for name, pairs in reconstructed["paired"].items():
        patients = [patient for patient in PATIENTS if pairs[patient]["eligible"]]
        values = [pairs[patient]["delta"] for patient in patients]
        expected_summary = summarize(values)
        row = summary_rows_by_name[name]
        checks.close(f"summary_n_{name}", row["n_patients"], len(patients))
        actual_patients = {p for p in row["patients"].replace(",", ";").replace("|", ";").split(";") if p and p not in NA}
        checks.equal(f"summary_patients_{name}", actual_patients == set(patients), True)
        for column, field in numerical_fields:
            checks.close(f"summary_{column}_{name}", row[column], expected_summary[field])
        baseline_mean = (statistics.fmean(baseline[patient]["delta"] for patient in patients)
                         if len(patients) >= 3 else None)
        checks.close(f"summary_same_patient_baseline_{name}", row["same_patient_baseline_mean"], baseline_mean)
    gene_rows = read_csv(paths["leave_one_gene_out"])
    gene_by_pair = {(row["omitted_gene"], row["patient"]): row for row in gene_rows}
    checks.equal("gene_omission_no_duplicate_pairs", len(gene_by_pair), len(gene_rows))
    checks.equal("gene_omission_pair_set", set(gene_by_pair) == {(gene, patient) for gene in GENES for patient in PATIENTS}, True)
    gene_summary_rows = read_csv(paths["gene_omission_summary"])
    gene_summaries = {row["omitted_gene"]: row for row in gene_summary_rows}
    checks.equal("gene_summary_count", len(gene_summary_rows), 8)
    checks.equal("gene_summary_set", set(gene_summaries) == set(GENES), True)
    for gene, pairs in reconstructed["leave_gene_out"].items():
        for patient, pair in pairs.items():
            row = gene_by_pair[(gene, patient)]
            checks.close(f"leave_gene_delta_{gene}_{patient}", row["delta"], pair["delta"])
            checks.close(f"leave_gene_baseline_{gene}_{patient}", row["baseline_delta"], baseline[patient]["delta"])
        summary = summarize([pairs[patient]["delta"] for patient in PATIENTS])
        row = gene_summaries[gene]
        for column, field in numerical_fields:
            if column in row:
                checks.close(f"gene_summary_{column}_{gene}", row[column], summary[field])
        checks.close(f"gene_summary_mean_mandatory_{gene}", row["mean_delta"], summary["mean"])
        checks.close(f"gene_summary_baseline_{gene}", row["baseline_mean"],
                     statistics.fmean(baseline[patient]["delta"] for patient in PATIENTS))
    return list(paths.values())


def save_qa(workspace, reconstructed, checks, extra_inputs):
    run = workspace / "results" / "HUMAN_GSE247238_GSE294291_PAIRED_MEMORY_PROGRAM_01_v1" / "run01"
    if not run.is_dir():
        raise ValueError("Main execution run01 must already exist")
    output_json = run / "independent_numeric_verification.json"
    output_csv = run / "independent_numeric_checks.csv"
    if output_json.exists() or output_csv.exists():
        raise FileExistsError("Independent audit results already exist; do not overwrite")
    with output_csv.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("check", "passed", "observed", "expected"))
        writer.writeheader()
        writer.writerows(checks.rows)
    failed = [row for row in checks.rows if not row["passed"]]
    receipt = {
        "task": TASK, "verified_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "scope": "Independent standard-library arithmetic from extracted counts and frozen CSV metadata only",
        "status": "PASS" if not failed else "FAIL",
        "n_checks": len(checks.rows), "n_pass": len(checks.rows) - len(failed), "n_fail": len(failed),
        "source_expression_read": False, "H5AD_read": False, "main_helpers_imported": False,
        "no_extra_patients_genes_or_comparisons": True,
        "limitations": ["Does not independently re-extract counts from H5AD; checks extracted-count arithmetic only",
                        "Full biological interpretation and figure QA remain Controller responsibilities"],
        "inputs": [{"path": str(path.relative_to(workspace)), "bytes": path.stat().st_size,
                    "sha256": file_sha256(path)} for path in reconstructed["inputs"] + extra_inputs],
        "verifier_sha256": file_sha256(Path(__file__)),
        "checks_csv_sha256": file_sha256(output_csv), "failures": failed,
    }
    with output_json.open("w", encoding="utf-8") as stream:
        json.dump(receipt, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    print(json.dumps({key: receipt[key] for key in ("status", "n_checks", "n_pass", "n_fail")}, ensure_ascii=False))
    return 0 if not failed else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path.cwd())
    parser.add_argument("--selftest-only", action="store_true")
    args = parser.parse_args()
    checks = Checks()
    synthetic_selftest(checks)
    if args.selftest_only:
        print(json.dumps({"passed": all(row["passed"] for row in checks.rows), "checks": checks.rows}, ensure_ascii=False))
        return
    reconstructed = reconstruct(args.workspace.resolve(), checks)
    extra_inputs = compare_outputs(args.workspace.resolve(), reconstructed, checks)
    raise SystemExit(save_qa(args.workspace.resolve(), reconstructed, checks, extra_inputs))


if __name__ == "__main__":
    main()
