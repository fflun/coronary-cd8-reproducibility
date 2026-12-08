"""Translate frozen B5 evidence into a cluster annotation and a separate identity record."""
import csv
import gzip
import hashlib
import json
import platform
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/LUO_B5_ADJUDICATION_v1/run01"
OUTPUT = ROOT / "results/tables/LUO_B5_PAPER_LABEL_20261118_v1"
MARKERS = ("TCF7", "CCR7", "SELL", "CD44")
LABEL = "TCF7hi CD8 T（参照罗论文图3.11的群体转录特征）"


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8-sig") as handle:
        yield from csv.DictReader(handle)


def write_rows(path, records):
    with path.open("x", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def indexed(path):
    records = list(rows(path))
    by_id = {row["barcode"]: row for row in records}
    assert len(by_id) == len(records), path
    return by_id


def naming(identity_supported, qc_flag):
    return (LABEL if identity_supported else "CD8身份待定",
            "Scrublet审计高分" if qc_flag else "未触发既有高分标记")


def run():
    assert naming(True, True)[0] == naming(True, False)[0] == LABEL
    assert naming(False, True)[0] == naming(False, False)[0] != LABEL
    inputs = json.loads((BASE / "input_manifest.json").read_text(encoding="utf-8"))
    entries = [inputs[key] for key in ["counts", "crosswalk", "paper", "paper_extract"]]
    previous = json.loads((BASE / "output_manifest.json").read_text(encoding="utf-8"))
    evidence_files = ["B5_all_evidence.csv.gz", "B5_independent_annotation_829.csv"]
    for filename in evidence_files:
        entries.append(next(row for row in previous if Path(row["path"]).name == filename))
    paths = {Path(entry["path"]).name: ROOT / entry["path"] for entry in entries}
    assert all(digest(ROOT / row["path"]) == row["sha256"] for row in entries)

    earlier = indexed(paths[evidence_files[1]])
    evidence = indexed(paths[evidence_files[0]])
    crosswalk = indexed(paths["fixed12688_all_partition_crosswalk.csv.gz"])
    expression = indexed(paths["fixed_panel_counts.csv.gz"])
    assert set(expression) == set(crosswalk) and len(expression) == 12688
    assert set(earlier) == set(evidence) == {bc for bc,row in crosswalk.items() if row["BASE_cluster"] == "LUO_V1_C5"}
    cluster_sizes = Counter(row["BASE_cluster"] for row in crosswalk.values())
    positives = defaultdict(Counter)
    records = []
    reasons = Counter()
    for bc, counts in expression.items():
        cluster = crosswalk[bc]["BASE_cluster"]
        for gene in MARKERS:
            positives[cluster][gene] += int(counts[gene]) > 0
        if bc not in earlier:
            continue
        prior, data = earlier[bc], evidence[bc]
        assert prior["sample_batch"] == data["sample_batch"] == crosswalk[bc]["sample_batch"]
        has_rna = int(counts["CD8A"]) + int(counts["CD8B"]) > 0
        has_protein_support = data["relative_CD8_protein_review"] == "True"
        identity_supported = has_rna or has_protein_support
        assert identity_supported == (prior["identity_evidence_supported"] == "True")
        high = float(data["recovered_scrublet_score"]) > 0.2
        assert high == (prior["existing_scrublet_audit_high"] == "True")
        name, flag = naming(identity_supported, high)
        reasons[identity_supported, high] += 1
        identity = ("CD8 RNA支持" if has_rna else
                    "CD8 RNA未检出，既有蛋白复核支持" if has_protein_support else
                    "CD8 RNA未检出，既有蛋白证据不足")
        records.append({"barcode": bc, "sample_batch": prior["sample_batch"], "计算簇":"B5",
                        "所属簇注释":LABEL, "逐细胞工作注释": name, "既有身份复核":identity,
                        "质控备注":flag, "原Scrublet分数":data["recovered_scrublet_score"],
                        "原11月15日决定":prior["annotation_decision"], "版本":"20261118_v1"})
    assert reasons == {(True, False):807,(True, True):10,(False, False):11,(False, True):1}
    ranked = sorted(cluster_sizes, key=lambda k: positives[k]["TCF7"]/cluster_sizes[k], reverse=True)
    assert ranked[0] == "LUO_V1_C5"
    metrics = [{"BASE_cluster": k, "cells":cluster_sizes[k],
                **{g+"_RNA_detected":positives[k][g] for g in MARKERS},
                **{g+"_pct":round(100*positives[k][g]/cluster_sizes[k],3) for g in MARKERS}} for k in ranked]
    OUTPUT.mkdir(parents=True, exist_ok=False)
    write_rows(OUTPUT/"B5_罗论文簇注释与身份备注.csv",records)
    write_rows(OUTPUT/"各簇论文核心marker检出.csv",metrics)
    saved = indexed(OUTPUT/"B5_罗论文簇注释与身份备注.csv")
    assert set(saved) == set(earlier) and sum(r["逐细胞工作注释"]==LABEL for r in saved.values())==817
    assert sum(r["所属簇注释"]==LABEL for r in saved.values())==829
    assert {bc for bc in earlier if earlier[bc]["annotation_decision"]=="HOLD_QC_AUDIT_RISK"} == {
        bc for bc in saved if saved[bc]["逐细胞工作注释"]==LABEL and saved[bc]["质控备注"]=="Scrublet审计高分"}
    receipt={"local_environment":platform.python_version(),"synthetic_label_QC_check":"pass",
             "inputs_verified":entries,"script_sha256":digest(Path(__file__)),
             "source_unchanged":all(digest(ROOT / e["path"])==e["sha256"] for e in entries),
             "cluster_cells":829,"identity_supported":817,"identity_uncertain":12,
             "qc_flag":11,"QC_only_released":10,"both":1,"changed_clustering":False,
             "output_sha256":{p.name:digest(p) for p in OUTPUT.glob("*.csv")}}
    assert receipt["source_unchanged"]
    (OUTPUT/"核验.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding="utf-8")
    print(metrics[0],reasons)


if __name__ == "__main__":
    run()
