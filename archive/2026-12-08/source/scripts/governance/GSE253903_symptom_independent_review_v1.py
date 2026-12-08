"""Bounded independent audit of existing run01; standard library only.

Reads frozen tabular inputs, never RDS/expression matrices. Does not execute or
import R code. Writes exclusively run01/independent_review01. No rescreening.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import itertools
import json
import math
import statistics as st
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TASK = "HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01"
RUN = ROOT / "results/HUMAN_GSE253903_PATIENT_SYMPTOM_ASSOCIATION_01_v1/run01"
OUT = RUN / "independent_review01"
TABLE = ROOT / "results/tables"
ENTRY = "HUMAN-GSE253903-CD8-ENTRY-STATE-01_"
PROGRAMS = ["score_" + x for x in ("memory_progenitor_associated", "effector_memory", "cytotoxic", "exhaustion_associated", "cycling")]
LAYERS = {"A": "A_strong_pattern_candidate", "B": "B_intermediate_pattern_candidate", "C": "C_effector_like_pattern", "U": "U_unresolved_pattern", "C6": "HOLD_C6_mixed_RNA"}
QC: list[dict] = []
START = datetime.now(timezone.utc).isoformat()


def read_csv(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def load(name):
    return read_csv(RUN / f"{TASK}_{name}_v1.csv")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check(name, passed, detail=""):
    QC.append(dict(check=name, passed=bool(passed), detail=str(detail)))


def missing(value):
    return value is None or str(value).strip() in ("", "NA", "NaN", "nan")


def num(value):
    return math.nan if missing(value) else float(value)


def close(a, b, tol=1e-10):
    a, b = num(a), num(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= tol * max(1, abs(a), abs(b))


def indexed(rows, key):
    keys = [r[key] for r in rows]
    if any(missing(k) for k in keys) or len(keys) != len(set(keys)):
        raise ValueError(f"Missing or duplicate {key}")
    return dict(zip(keys, rows))


def student(x, y):
    if min(len(x), len(y)) < 2 or not all(math.isfinite(v) and 0 <= v <= 1 for v in x + y):
        raise ValueError("Invalid proportions or group sizes")
    delta = st.mean(x) - st.mean(y)
    variance = st.variance(x) / len(x) + st.variance(y) / len(y)
    if variance == 0:
        return 0.0 if delta == 0 else math.copysign(math.inf, delta)
    return delta / math.sqrt(variance)


def beta_fraction(a, b, x):
    """Lentz continued fraction for incomplete beta; no external package."""
    tiny, eps = 1e-300, 2e-15
    qab, qap, qam = a + b, a + 1, a - 1
    c = 1.0
    d = 1 - qab * x / qap
    d = tiny if abs(d) < tiny else d
    d = 1 / d
    h = d
    for m in range(1, 10001):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < eps:
            return h
    raise ArithmeticError("Incomplete-beta continued fraction failed to converge")


def regularized_beta(x, a, b):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lead = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1) / (a + b + 2):
        return lead * beta_fraction(a, b, x) / a
    return 1 - lead * beta_fraction(b, a, 1 - x) / b


def t_cdf(t, df):
    if df <= 0 or not math.isfinite(df):
        raise ValueError("Invalid t degrees of freedom")
    if t == 0:
        return 0.5
    half_tail = regularized_beta(df / (df + t * t), df / 2, 0.5) / 2
    return 1 - half_tail if t > 0 else half_tail


def t975(df):
    lo, hi = 0.0, 1.0
    while t_cdf(hi, df) < 0.975:
        hi *= 2
    for _ in range(80):
        mid = (lo + hi) / 2
        if t_cdf(mid, df) < 0.975:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def welch(x, y):
    ns, na = len(x), len(y)
    delta = st.mean(x) - st.mean(y)
    a, b = st.variance(x) / ns, st.variance(y) / na
    se = math.sqrt(a + b)
    df = (a + b) ** 2 / (a * a / (ns - 1) + b * b / (na - 1)) if se else math.nan
    width = t975(df) * se if se else math.nan
    return dict(n_S=ns, n_A=na, mean_S=st.mean(x), mean_A=st.mean(y), median_S=st.median(x), median_A=st.median(y), min_S=min(x), max_S=max(x), min_A=min(y), max_A=max(y), delta_pp=delta * 100, CI_low_pp=(delta - width) * 100, CI_high_pp=(delta + width) * 100, SE_proportion=se, Welch_df=df)


def permutation(values, group_s, ids):
    if len(ids) != len(set(ids)) or any(missing(i) for i in ids):
        raise ValueError("Invalid patient keys")
    if not len(values) == len(ids) == len(group_s):
        raise ValueError("Mismatched permutation inputs")
    obs = student([v for v, g in zip(values, group_s) if g], [v for v, g in zip(values, group_s) if not g])
    distribution = []
    for allocation in itertools.combinations(range(len(values)), sum(group_s)):
        chosen = set(allocation)
        stat = student([v for i, v in enumerate(values) if i in chosen], [v for i, v in enumerate(values) if i not in chosen])
        extreme = math.isinf(stat) if math.isinf(obs) else abs(stat) >= abs(obs) - 1e-12 * max(1, abs(obs))
        distribution.append(dict(symptomatic_patient_keys=";".join(ids[i] for i in allocation), T=stat, at_least_as_extreme=extreme))
    extreme_n = sum(r["at_least_as_extreme"] for r in distribution)
    return dict(T=obs, n_permutations=len(distribution), n_extreme=extreme_n, p_perm=extreme_n / len(distribution)), distribution


def effect(rows, field="p", do_permutation=True):
    x = [r[field] for r in rows if r["symptom"] == "Symptomatic"]
    y = [r[field] for r in rows if r["symptom"] == "Asymptomatic"]
    result = welch(x, y)
    distribution = []
    if do_permutation:
        stats, distribution = permutation([r[field] for r in rows], [r["symptom"] == "Symptomatic" for r in rows], [r["patient_unit_id"] for r in rows])
        result.update(stats)
    return result, distribution


def holm2(ps):
    order = sorted(range(2), key=lambda i: ps[i])
    out = [None, None]
    out[order[0]] = min(1, 2 * ps[order[0]])
    out[order[1]] = min(1, max(out[order[0]], ps[order[1]]))
    return out


def compare_result(label, expected, stored):
    diffs = {key: (value, stored.get(key)) for key, value in expected.items() if not close(value, stored.get(key), 1e-10)}
    check(label, not diffs, json.dumps(diffs))


def write_csv(name, rows):
    rows = list(rows)
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open("x", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows({k: ("NA" if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()} for r in rows)


def ranks(xs):
    ranks_by_value = {}
    for i, v in enumerate(sorted(xs), 1):
        ranks_by_value.setdefault(v, []).append(i)
    return [st.mean(ranks_by_value[v]) for v in xs]


def main():
    # Pure synthetic checks precede scientific table reads.
    # df1 and df2 have analytic quantiles. Decimal comparison constants at the
    # other degrees of freedom are only coarse cross-checks, not interval inputs.
    for df, known, tolerance in ((1, 1 / math.tan(math.pi * .025), 2e-13), (2, math.sqrt(2 * .95 ** 2 / (1 - .95 ** 2)), 2e-13), (10, 2.2281388519649385, 2e-10), (30, 2.0422724563012373, 2e-10)):
        check(f"toy_t975_df{df}", close(t975(df), known, tolerance), f"computed={t975(df):.16g}; reference={known:.16g}; reltol={tolerance}")
    ids = [str(i) for i in range(12)]
    toy = [0.01 * i for i in range(12)]
    gs = [i < 6 for i in range(12)]
    t, _ = permutation(toy, gs, ids)
    swapped, _ = permutation(toy, [not g for g in gs], ids)
    check("toy_swap_and_924", t["n_permutations"] == 924 and t["p_perm"] == swapped["p_perm"] and close(t["T"], -swapped["T"]))
    check("toy_462", permutation(toy[1:], gs[1:], ids[1:])[0]["n_permutations"] == 462)
    check("toy_zero_ties", permutation([0.0] * 12, gs, ids)[0]["p_perm"] == 1)
    infinity = permutation([1.0] * 6 + [0.0] * 6, gs, ids)[0]
    check("toy_infinite_T", math.isinf(infinity["T"]) and infinity["n_extreme"] == 2)
    for name, action in (("toy_missing_rejected", lambda: student([math.nan, .1], [.1, .2])), ("toy_duplicate_key_rejected", lambda: indexed([{"key": "a"}, {"key": "a"}], "key")), ("toy_missing_key_rejected", lambda: indexed([{"key": "NA"}], "key"))):
        try:
            action()
            check(name, False)
        except ValueError:
            check(name, True)
    check("toy_Holm2", holm2([.03, .01]) == [.03, .02])
    check("toy_zero_vs_missing", not missing("0") and missing("NA") and student([0, .1], [.1, .2]) < 0)
    if not all(r["passed"] for r in QC):
        raise RuntimeError("Independent environment/numerical toy failure")

    freeze = json.loads((TABLE / f"{TASK}_design_freeze_v1.json").read_text(encoding="utf-8-sig"))
    manifest = json.loads((TABLE / f"{TASK}_input_manifest_v1.json").read_text(encoding="utf-8-sig"))
    identity = []
    for item in manifest["scientific_inputs"] + [freeze["taskbook"], freeze["input_manifest"]]:
        path = ROOT / item["path"]
        actual = digest(path)
        passed = path.stat().st_size == item["bytes"] and actual == item["sha256"]
        check("frozen_identity:" + item["path"], passed)
        identity.append(dict(path=item["path"], expected_sha256=item["sha256"], pre_sha256=actual, expected_bytes=item["bytes"], pre_bytes=path.stat().st_size))
    if not all(r["passed"] for r in QC):
        raise RuntimeError("Frozen input identity conflict; statistical review stopped")

    frozen_cells = read_csv(TABLE / f"{ENTRY}PhaseCD_core_cell_scores_and_layers.csv.gz")
    core = indexed(read_csv(TABLE / f"{ENTRY}CD8_core_reviewed_v1.csv"), "cell_key")
    ext = indexed(read_csv(TABLE / f"{ENTRY}CD8_extended_reviewed_v1.csv"), "cell_key")
    bound = indexed(read_csv(TABLE / f"{ENTRY}CD8_boundary_reviewed_v1.csv"), "cell_key")
    annotation = indexed(read_csv(TABLE / f"{ENTRY}PhaseB_cell_annotations_reviewed_v1.csv"), "cell_key")
    fmap = indexed(frozen_cells, "cell_key")
    patient_source = indexed(read_csv(TABLE / "HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv"), "gsm")
    prior = indexed(read_csv(TABLE / f"{ENTRY}PhaseCD_candidate_by_source.csv"), "gsm")
    stored_pat = indexed(load("patient_endpoint_table"), "gsm")
    sidecar = indexed(load("analysis_cell_sidecar"), "cell_key")
    check("core_extended_boundary_counts", (len(core), len(ext), len(bound)) == (2698, 4088, 617))
    check("entry_disjoint_and_subset", set(core) <= set(ext) and not (set(ext) & set(bound)))
    check("exact_core_annotation_layer_sidecar_keys", set(core) == set(annotation) == set(fmap) == set(sidecar))
    check("patient12_keys_no_expansion", len(patient_source) == 12 and set(patient_source) == set(stored_pat) == set(prior) and len({r["patient_unit_id"] for r in patient_source.values()}) == 12)
    check("symptom_6_plus_6", Counter(r["symptom"] for r in patient_source.values()) == {"Symptomatic": 6, "Asymptomatic": 6})
    check("technical_runs_27_not_patients", sum(int(r["n_sequencing_runs"]) for r in patient_source.values()) == 27 and len({v for r in patient_source.values() for v in r["sequencing_runs"].split(";")}) == 27)
    check("frozen_layer_counts", Counter(r["exploratory_layer"] for r in frozen_cells) == {LAYERS[k]: v for k, v in dict(A=90, B=222, C=1114, U=1252, C6=20).items()})
    check("frozen_seven_clusters", set(r["cluster"] for r in frozen_cells) == set(map(str, range(7))))
    check("C6_20_all_HOLD", sum(r["cluster"] == "6" for r in frozen_cells) == 20 and all((r["cluster"] == "6") == (r["exploratory_layer"] == LAYERS["C6"]) for r in frozen_cells))
    check("C6_mechanical_B2_not_new_candidates", sum(r["cluster"] == "6" and r["pre_C6_rule_layer"] == LAYERS["B"] for r in frozen_cells) == 2)
    layer_members = {k for k, r in fmap.items() if r["exploratory_layer"] in (LAYERS["A"], LAYERS["B"])}
    actual_members = {k for k, r in sidecar.items() if r["exploratory_layer"] in (LAYERS["A"], LAYERS["B"])}
    check("exact_312_candidates_no_new_members", len(layer_members) == 312 and layer_members == actual_members)
    textfields = ["gsm", "cluster", "base_working_state", "overlay", "exploratory_layer"]
    check("all2698_sidecar_source_fields_unchanged", all(all(r[f] == sidecar[k][f] for f in textfields) and all(close(r[f], sidecar[k][f], 2e-12) for f in PROGRAMS + ["nCount", "nFeature"]) for k, r in fmap.items()))
    check("cell_key_join_vs_frozen_annotation", all(r["gsm"] == annotation[k]["gsm"] == core[k]["gsm"] and r["cluster"] == annotation[k]["cluster"] and r["base_working_state"] == annotation[k]["base_working_state"] for k, r in fmap.items()))
    check("sidecar_patient_metadata_join", all(sidecar[k]["patient_unit_id"] == patient_source[r["gsm"]]["patient_unit_id"] and sidecar[k]["symptom"] == patient_source[r["gsm"]]["symptom"] for k, r in fmap.items()))

    patients = []
    for gsm in sorted(patient_source):
        source = patient_source[gsm]
        rows = [r for r in frozen_cells if r["gsm"] == gsm]
        counts = Counter(r["exploratory_layer"] for r in rows)
        p = dict(gsm=gsm, patient_unit_id=source["patient_unit_id"], symptom=source["symptom"], N=len(rows), **{k: counts[layer] for k, layer in LAYERS.items()})
        p["Y"] = p["A"] + p["B"]
        for label, numerator in (("p", "Y"), ("p_A", "A"), ("p_B", "B")):
            p[label] = p[numerator] / p["N"]
        p["median_nCount"] = st.median(float(r["nCount"]) for r in rows)
        p["median_nFeature"] = st.median(float(r["nFeature"]) for r in rows)
        compare_result("patient_counts_proportions_depth:" + gsm, {k: v for k, v in p.items() if isinstance(v, (int, float))}, stored_pat[gsm])
        check("patient_metadata_exact:" + gsm, all(stored_pat[gsm][k] == v for k, v in source.items()))
        check("prior_source_counts:" + gsm, all(int(prior[gsm][layer]) == p[k] for k, layer in LAYERS.items()) and int(prior[gsm]["n_A_plus_B"]) == p["Y"] and int(prior[gsm]["n_core"]) == p["N"])
        patients.append(p)
    check("frozen_denominators12", [p["N"] for p in patients] == [65, 239, 120, 366, 21, 194, 561, 179, 433, 248, 147, 125])
    check("clinical_missingness_no_imputation", all(missing(stored_pat[g][f]) for g in patient_source for f in ("processing_date", "event_subtype", "event_date", "medication", "stenosis_degree")) and sum(missing(r["race_reviewed"]) for r in stored_pat.values()) == 3)
    check("zero_A_kept_and_no_missing_endpoints", all(math.isfinite(p[k]) for p in patients for k in ("p", "p_A", "p_B")) and all(p["N"] > 0 for p in patients) and sum(p["A"] == 0 for p in patients) == 2)

    results = []
    primary, primary_dist = effect(patients)
    compare_result("primary_all_numeric_fields", primary, load("primary_result")[0])
    results.append(dict(endpoint="A_plus_B", **primary))
    secondary = indexed(load("secondary_A_B_results"), "endpoint")
    sec_values = []
    for endpoint in ("A", "B"):
        result, _ = effect(patients, "p_" + endpoint)
        compare_result("secondary_" + endpoint, result, secondary[endpoint])
        sec_values.append(result)
    adjusted = holm2([r["p_perm"] for r in sec_values])
    for endpoint, result, adj in zip(("A", "B"), sec_values, adjusted):
        check("Holm2_" + endpoint, close(adj, secondary[endpoint]["p_Holm"]) and secondary[endpoint]["family_size"] == "2")
        results.append(dict(endpoint=endpoint, **result, p_Holm=adj, family_size=2))

    sensitivity = load("sensitivity")
    s1patients = [p for p in patients if p["N"] >= 50]
    check("S1_only_predefined_small_N_exclusion", len(s1patients) == 11 and [p["gsm"] for p in patients if p["N"] < 50] == ["GSM8029966"] and all((stored_pat[p["gsm"]]["S1_eligible"] == "TRUE") == (p["N"] >= 50) for p in patients))
    s1, s1dist = effect(s1patients)
    s1stored = [r for r in sensitivity if r["sensitivity"] == "S1"][0]
    compare_result("S1_effect_CI_P", {k: s1[k] for k in ("n_S", "n_A", "delta_pp", "CI_low_pp", "CI_high_pp", "p_perm", "n_permutations")}, s1stored)
    results.append(dict(endpoint="S1", **s1))
    loo = []
    for excluded in patients:
        remaining = [p for p in patients if p is not excluded]
        xs = [p["p"] for p in remaining if p["symptom"] == "Symptomatic"]
        ys = [p["p"] for p in remaining if p["symptom"] == "Asymptomatic"]
        delta = 100 * (st.mean(xs) - st.mean(ys))
        reversal = (0 if abs(delta) < 1e-12 else math.copysign(1, delta)) * (0 if abs(primary["delta_pp"]) < 1e-12 else math.copysign(1, primary["delta_pp"])) < 0
        saved = [r for r in sensitivity if r["sensitivity"] == "S2" and r["excluded_patient"] == excluded["patient_unit_id"]]
        check("LOO_one_row:" + excluded["gsm"], len(saved) == 1)
        compare_result("LOO_effect:" + excluded["gsm"], dict(delta_pp=delta, delta_change_pp=delta-primary["delta_pp"], primary_delta_pp=primary["delta_pp"], n_S=len(xs), n_A=len(ys)), saved[0])
        check("LOO_no_P_CI_and_members:" + excluded["gsm"], all(missing(saved[0][f]) for f in ("p_perm", "n_permutations", "CI_low_pp", "CI_high_pp")) and (saved[0]["direction_reversed"] == "TRUE") == reversal and saved[0]["patient_keys"].split(";") == [p["patient_unit_id"] for p in remaining] and list(map(int, saved[0]["denominators"].split(";"))) == [p["N"] for p in remaining] and list(map(int, saved[0]["numerators"].split(";"))) == [p["Y"] for p in remaining])
        loo.append(dict(excluded_patient=excluded["patient_unit_id"], delta_pp=delta, delta_change_pp=delta-primary["delta_pp"], direction_reversed=reversal))
    s3patients = [dict(p, p=p["Y"] / (p["N"] - p["C6"])) for p in patients]
    s3, _ = effect(s3patients, do_permutation=False)
    s3stored = [r for r in sensitivity if r["sensitivity"] == "S3"][0]
    compare_result("S3_effect_CI", {k: s3[k] for k in ("n_S", "n_A", "delta_pp", "CI_low_pp", "CI_high_pp")}, s3stored)
    check("S3_fixed_numerator_no_new_P", missing(s3stored["p_perm"]) and missing(s3stored["n_permutations"]) and list(map(int, s3stored["numerators"].split(";"))) == [p["Y"] for p in patients] and list(map(int, s3stored["denominators"].split(";"))) == [p["N"] - p["C6"] for p in patients])
    check("sensitivity_exact_scope_14", len(sensitivity) == 14 and Counter(r["sensitivity"] for r in sensitivity) == {"S1": 1, "S2": 12, "S3": 1})
    results.append(dict(endpoint="S3", **s3))
    for label, dist, expected_n in (("primary", primary_dist, 924), ("S1", s1dist, 462)):
        saved = indexed(load(label + "_permutation_distribution"), "symptomatic_patient_keys")
        expected = indexed(dist, "symptomatic_patient_keys")
        check(label + "_all_allocations_unique_exact", len(saved) == expected_n and set(saved) == set(expected))
        check(label + "_all_statistics_and_extreme_flags", all(close(r["T"], saved[k]["T"], 1e-10) and r["at_least_as_extreme"] == (saved[k]["at_least_as_extreme"] == "TRUE") for k, r in expected.items()))

    descriptions = load("patient_cluster_program_description")
    bad_desc = []
    for r in descriptions:
        cells = [c for c in frozen_cells if c["gsm"] == r["gsm"]]
        if r["grain"] == "patient_cluster":
            n = sum(c["cluster"] == r["field"][1:] for c in cells)
            expected, reason, good = n / len(cells), "AVAILABLE", n
        elif r["grain"] == "patient_layer":
            n = sum(c["exploratory_layer"] == r["field"] for c in cells)
            expected, reason, good = n / len(cells), "AVAILABLE", n
        else:
            if r["population"] == "fixed_A_plus_B":
                cells = [c for c in cells if c["exploratory_layer"] in (LAYERS["A"], LAYERS["B"])]
            values = [num(c[r["field"]]) for c in cells]
            n = len(values)
            finite = [v for v in values if math.isfinite(v)]
            good = len(finite)
            reason = "A_PLUS_B_LT5_MEDIAN_SUPPRESSED" if r["population"] == "fixed_A_plus_B" and n < 5 else "NO_FINITE_VALUES" if good == 0 else "AVAILABLE"
            expected = st.median(finite) if reason == "AVAILABLE" else math.nan
        if not (close(expected, r["value"]) and int(r["n_cells"]) == n and int(r["n_evaluable"]) == good and r["reason"] == reason):
            bad_desc.append((r["gsm"], r["field"], r["population"]))
    check("description_all240_rows_numeric_NA_threshold", len(descriptions) == 240 and not bad_desc, bad_desc)
    check("description_only_prespecified_fields", {r["field"] for r in descriptions if r["grain"] == "patient_program"} == set(PROGRAMS) and not any("p_value" in r or "p_perm" in r for r in descriptions))
    confounder = load("confounder_and_missingness")
    for r in confounder:
        if r["grain"] == "metadata_missingness":
            n = sum(not missing(p[r["field"]]) for p in stored_pat.values())
            check("missingness:" + r["field"], n == int(r["n_evaluable"]) and 12 - n == int(r["n_missing"]))
        else:
            values = [math.log1p(p["median_nCount"]) if r["field"] == "log1p_median_nCount" else p["median_nFeature"] if r["field"] == "median_nFeature" else math.log1p(p["N"]) for p in patients]
            rho = st.correlation(ranks([p["p"] for p in patients]), ranks(values))
            check("descriptive_spearman:" + r["field"], close(rho, r["rho"]) and r["n_evaluable"] == "12")
    for phase in ("input", "analysis", "figures_repair01"):
        receipt = json.loads((RUN / f"{phase}.receipt.json").read_text(encoding="utf-8-sig"))
        check("actual_R_receipt:" + phase, receipt["exit_code"] == 0 and receipt["script_sha256"] == digest(RUN / f"{phase}.executed.R"), f"pid={receipt['pid']}; start={receipt['start']}; end={receipt['end']}; exit={receipt['exit_code']}")
    check("no_new_candidate_or_threshold_computation_in_audit", True, "Audit code uses frozen exploratory_layer directly; original scientific input hashes and all 2698 sidecar layer/score records checked; does not assert an OS-level no-access audit.")
    for item in identity:
        item["post_sha256"] = digest(ROOT / item["path"])
        item["unchanged_during_review"] = item["pre_sha256"] == item["post_sha256"]
        check("review_preservation:" + item["path"], item["unchanged_during_review"])

    OUT.mkdir(exist_ok=True)
    write_csv("independent_qc_v1.csv", QC)
    write_csv("independent_patient_counts_v1.csv", patients)
    write_csv("independent_statistics_v1.csv", results)
    write_csv("independent_LOO_v1.csv", loo)
    write_csv("independent_primary_permutations_v1.csv", primary_dist)
    write_csv("independent_S1_permutations_v1.csv", s1dist)
    write_csv("input_identity_pre_post_v1.csv", identity)
    failures = [r for r in QC if not r["passed"]]
    status = "NUMERIC_REVIEW_PASS_WITH_INTERPRETATION_LIMITATIONS" if not failures else "REVIEW_FINDINGS_REQUIRE_CHECK"
    extreme_low, extreme_high = min(loo, key=lambda r: r["delta_pp"]), max(loo, key=lambda r: r["delta_pp"])
    report = f"""# GSE253903 症状关联：范围有限独立复核

状态：`{status}`。本报告不是 Controller 科学验收，不开放下一阶段。

## 已验证

- 标准库 Python 独立实现，未导入或调用源 R 函数；不读取表达矩阵/RDS、不重跑上游。数值 t 分布采用不完全 beta 连分式及二分求分位点，先以 df=1/2/10/30 的已知 97.5% 分位点检验，再进入真实小表复核。
- 冻结科学输入 18 项，以及任务书/input manifest 的 SHA-256 和 bytes 核对；逐 cell_key 连接冻结 core、annotation、layer 与 run01 sidecar，无行扩增。core2698/extended4088/boundary617；A90/B222/候选312/C1114/U1252/C6 HOLD20；12 匿名患者、症状6+6、27技术run不扩成患者。C6机械B命中2个未升候选。
- 主患者表12行的分子、分母、比例、深度中位数和继承元数据全核；未重算A/B规则/分位点/程序分数。全部924主排列、462个S1排列按患者键逐项比较T及极端性标记；Welch区间、Holm2、12 LOO、C6分母敏感性复核。
- 固定描述表240行（七群、C/U/HOLD和既有5程序）、实际可评价细胞数及 A+B<5 的NA抑制规则全核；缺失表/三个无P描述性相关核对；真实R执行回执和对应executed.R哈希核对。
- 本次 {len(QC)} 项记录中 PASS={len(QC)-len(failures)}、FAIL={len(failures)}，明细见 independent_qc_v1.csv。计数不代表全项目覆盖率。

## 独立数值

|项目|有症状−无症状 Δ（百分点）|近似95% Welch CI|置换P|
|---|---:|---|---:|
|主要A+B|{primary['delta_pp']:.12f}|[{primary['CI_low_pp']:.12f}, {primary['CI_high_pp']:.12f}]|{primary['n_extreme']}/{primary['n_permutations']} = {primary['p_perm']:.15f}|
|次要A|{sec_values[0]['delta_pp']:.12f}|[{sec_values[0]['CI_low_pp']:.12f}, {sec_values[0]['CI_high_pp']:.12f}]|{sec_values[0]['p_perm']:.15f}；Holm={adjusted[0]:.15f}|
|次要B|{sec_values[1]['delta_pp']:.12f}|[{sec_values[1]['CI_low_pp']:.12f}, {sec_values[1]['CI_high_pp']:.12f}]|{sec_values[1]['p_perm']:.15f}；Holm={adjusted[1]:.15f}|
|S1原N≥50|{s1['delta_pp']:.12f}|[{s1['CI_low_pp']:.12f}, {s1['CI_high_pp']:.12f}]|{s1['n_extreme']}/{s1['n_permutations']} = {s1['p_perm']:.15f}|
|S3去C6分母|{s3['delta_pp']:.12f}|[{s3['CI_low_pp']:.12f}, {s3['CI_high_pp']:.12f}]|按冻结要求不计算|

主组均值：有症状 {100*primary['mean_S']:.10f}%，无症状 {100*primary['mean_A']:.10f}%；观察T={primary['T']:.15f}。这是患者等权均值，不是pooled细胞比率。

12次LOO效应范围 [{extreme_low['delta_pp']:.12f}, {extreme_high['delta_pp']:.12f}] pp；最负为去除 {extreme_low['excluded_patient']}，最接近0为去除 {extreme_high['excluded_patient']}；方向反转 {sum(r['direction_reversed'] for r in loo)}/12。S1只去除GSM8029966/carotid_14（原N=21），主结果仍保留。S3分子不变且不增加P。

## 实质问题与解释边界

{"未发现本次覆盖范围内的计数、置换、区间、校正或预设敏感性数值错误。" if not failures else "以下核查未通过，须定位后由主控处理：" + json.dumps(failures, ensure_ascii=False)}

P≥0.05只支持本12例未取得充分关联证据，不证明无差异/等价；区间仍较宽。预设敏感性同向最多称方向一致，不能称充分稳健、因果、独立于年龄/性别/批次或跨队列复制。固定A/B是来源内相对RNA模式，不是绝对stem-like/Tpex身份或丰度；C6未解决、naive/Tcm/memory竞争解释未解除。

患者底表继承的 `analysis_execution_authorized_this_turn=False` 和 `pseudobulk_execution_authorized_this_turn=False` 是冻结metadata形成时的历史权限字段，不是本轮实时执行许可。原字段未改；下游需以本轮用户授权及实际回执解释，不可凭该列误报本次统计未获授权。此项为语义提示，非统计失败。

## 未验证与停点

本次未重验公开患者原始临床来源、未做患者身份/批次可交换性外部认证、不读取原始RDS、不判断实际测得模式是否生物学Tpex、不运行新模型。视觉复核另以人工记录补充（本脚本不自动制造视觉PASS）。输入hash保全不等于对所有系统访问的取证审计。本次仅提交有限复核证据，最终科学裁决由Controller完成。

建议下一步指令：请按本有限复核及原冻结方案完成Controller裁决；不自动启动新分析。
"""
    with (OUT / "independent_review_zh_v1.md").open("x", encoding="utf-8") as handle:
        handle.write(report)
    receipt = dict(status=status, start_utc=START, end_utc=datetime.now(timezone.utc).isoformat(), python=sys.version, executable=sys.executable, script=str(Path(__file__).resolve()), script_sha256=digest(__file__), external_dependencies=[], no_R_execution=True, no_RDS_expression_read=True, qc_count=len(QC), failures=failures)
    with (OUT / "review_execution_receipt_v1.json").open("x", encoding="utf-8") as handle:
        json.dump(receipt, handle, indent=2, ensure_ascii=False)
    write_csv("review_output_manifest_v1.csv", [dict(path=p.relative_to(ROOT).as_posix(), bytes=p.stat().st_size, sha256=digest(p)) for p in sorted(OUT.iterdir()) if p.is_file()])
    print(json.dumps(dict(status=status, checks=len(QC), failures=failures, statistics=results, LOO_range=[extreme_low, extreme_high], output=str(OUT)), indent=2, ensure_ascii=False))
    return 0 if not failures else 2


if __name__ == "__main__":
    raise SystemExit(main())
