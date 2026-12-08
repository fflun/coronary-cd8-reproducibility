"""Offline metadata inventory only. No FASTQ, expression or biological model."""
from pathlib import Path
import csv
import collections
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "reports/planning/HUMAN_GSE222318_RNA_TCR_REBUILD_FEASIBILITY_01_v1"

def write(name, rows):
    with (OUT / "tables" / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

ena = {r["run_accession"]: r for r in csv.DictReader(
    (OUT / "sources/ena_runs_authorized_network.tsv").open(encoding="utf-8"), delimiter="\t")}
xml = ET.parse(OUT / "sources/sra_all14_experiments.xml").getroot()
rows, originals, files = [], [], []
seen = set()
for package in xml.findall("EXPERIMENT_PACKAGE"):
    exp = package.find("EXPERIMENT")
    sample = package.find("SAMPLE")
    protocol = exp.findtext(".//LIBRARY_CONSTRUCTION_PROTOCOL")
    for run in package.findall("./RUN_SET/RUN"):
        acc = run.attrib["accession"]
        if acc in seen:
            continue
        seen.add(acc)
        er = ena[acc]
        orig = [f for f in run.findall("./SRAFiles/SRAFile") if f.get("supertype") == "Original"]
        names = [f.get("filename") for f in orig]
        assert len(names) == 2, (acc, names)
        matches = [re.match(r"^(AZ-.+?)-(TCR|5)-LIB_", n) for n in names]
        assert all(matches), (acc, names)
        aliases = {m.group(1) for m in matches}
        mods = {m.group(2) for m in matches}
        assert len(aliases) == len(mods) == 1
        alias = aliases.pop()
        modality = {"TCR": "TCR", "5": "GEX"}[mods.pop()]
        stats = run.findall("./Statistics/Read")
        lengths = {int(s.get("index")): s.get("average") for s in stats}
        attrs = {a.findtext("TAG"): a.findtext("VALUE") for a in sample.findall("./SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE")}
        rows.append(dict(sample=alias, gsm=er["sample_alias"], biosample=er["sample_accession"],
                         experiment=er["experiment_accession"], run=acc, modality=modality,
                         source_filename_R1=next(n for n in names if "_R1_" in n),
                         source_filename_R2=next(n for n in names if "_R2_" in n),
                         read1_length=lengths[0], read2_length=lengths[1],
                         read1_sd=stats[0].get("stdev"), read2_sd=stats[1].get("stdev"),
                         paired_spots=run.get("total_spots"), total_bases=run.get("total_bases"),
                         public=run.get("is_public"), group=attrs["group"],
                         chemistry_declared="10x Chromium Next GEM Single Cell 5' v2",
                         chemistry_protocol_confirmed="Single Cell 5' Kit v2" in protocol,
                         ena_fastq_bytes=sum(map(int, er["fastq_bytes"].split(";"))),
                         source_url=f"https://www.ncbi.nlm.nih.gov/sra/{acc}"))
        for f in orig:
            alt = f.find("Alternatives")
            originals.append(dict(sample=alias, run=acc, modality=modality,
                                  filename=f.get("filename"), bytes=f.get("size"),
                                  md5=f.get("md5"), declared_public=f.get("cluster") == "public",
                                  source_url=alt.get("url"), access_type=alt.get("access_type"),
                                  free_egress=alt.get("free_egress"),
                                  role="Original submission identity only; cloud delivery not selected or requested"))
        parts = [er[k].split(";") for k in ["fastq_ftp", "fastq_bytes", "fastq_md5"]]
        assert len(parts[0]) == len(parts[1]) == len(parts[2]) == 2
        for url, size, md5 in zip(*parts):
            files.append(dict(sample=alias, run=acc, modality=modality,
                              url="https://" + url, bytes=int(size), publisher_md5=md5,
                              body_downloaded=False, body_checksum_verified=False,
                              status="PUBLIC_CATALOGUE_ENDPOINT; HEAD only if separately receipted"))
assert seen == set(ena) and len(rows) == 28
assert all(int(r["total_bases"]) == int(r["paired_spots"]) * (
    int(r["read1_length"]) + int(r["read2_length"])) for r in rows)
prior = {r["sample"]: r for r in csv.DictReader(
    (ROOT / "exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/tables/GSE222318_sample_counts.csv").open(encoding="utf-8-sig"))}
pairs = []
for alias in sorted({r["sample"] for r in rows}):
    pair = [r for r in rows if r["sample"] == alias]
    assert len(pair) == 2 and {r["modality"] for r in pair} == {"GEX", "TCR"}
    assert len({r["gsm"] for r in pair}) == len({r["experiment"] for r in pair}) == len({r["biosample"] for r in pair}) == 1
    g, t = next(r for r in pair if r["modality"] == "GEX"), next(r for r in pair if r["modality"] == "TCR")
    pairs.append(dict(sample=alias, gsm=g["gsm"], biosample=g["biosample"],
                      experiment=g["experiment"], gex_run=g["run"], tcr_run=t["run"],
                      gex_read_lengths=f'{g["read1_length"]}+{g["read2_length"]}',
                      tcr_read_lengths=f'{t["read1_length"]}+{t["read2_length"]}',
                      gex_paired_spots=g["paired_spots"], tcr_paired_spots=t["paired_spots"],
                      ena_gex_bytes=g["ena_fastq_bytes"], ena_tcr_bytes=t["ena_fastq_bytes"],
                      ena_total_bytes=g["ena_fastq_bytes"]+t["ena_fastq_bytes"],
                      prior_metadata_cells=prior[alias]["cells"], disease_group=prior[alias]["group2"],
                      tissue_position=prior[alias]["position"],
                      sample_pair_evidence="same GSM/SAMN/SRX + original sample prefix + GEX/TCR filenames",
                      same_cell_barcode_overlap="NOT_TESTED; no reads or matrix loaded"))
write("RUN_INVENTORY.csv", sorted(rows, key=lambda r: (r["sample"], r["modality"])))
write("SAMPLE_PAIRS.csv", pairs)
write("FASTQ_FILE_MANIFEST.csv", files)
write("ORIGINAL_SUBMISSION_FILES.csv", originals)
# Read only the existing small metadata, never the RNA matrix.
metadata = ROOT / "exploratory/HUMAN_CD8_LARGE_ARTERY_EXPLORATORY_01_v1/sources/GSE222318_Cell_metadata.csv.gz"
with gzip.open(metadata, "rt", encoding="utf-8-sig", newline="") as f:
    reader = csv.DictReader(f)
    columns = reader.fieldnames
    examples = []
    key_audit = collections.defaultdict(lambda: dict(n=0, suffix=collections.Counter(), valid=0))
    unique_keys = set()
    for row in reader:
        if len(examples) < 3:
            examples.append(row)
        assert row[columns[0]] not in unique_keys
        unique_keys.add(row[columns[0]])
        item = key_audit[row["orig.ident"]]
        item["n"] += 1
        item["suffix"][row[columns[0]].rsplit("_", 1)[-1]] += 1
        item["valid"] += int(800 < float(row["nFeature_RNA"]) < 6000 and float(row["percent.mt"]) < 10)
    assert len(unique_keys) == 124901
    assert sum(v["valid"] for v in key_audit.values()) == 93397
    assert all(len(v["suffix"]) == 1 for v in key_audit.values())
(OUT / "receipts/EXISTING_METADATA_KEY_AUDIT.json").write_text(
    json.dumps(key_audit, indent=2), encoding="utf-8")
receipt = dict(runs=len(rows), pairs=len(pairs), fastq_files=len(files),
               ena_total_bytes=sum(f["bytes"] for f in files),
               metadata_columns=columns, metadata_first_keys=[r[columns[0]] for r in examples],
               metadata_first_samples=[r["orig.ident"] for r in examples],
               all_original_run_identities_verified=True,
               all_sra_base_totals_match_lengths=True,
               files_body_downloaded=0, scientific_models_run=0)
(OUT / "receipts/INVENTORY_VALIDATION.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
print(json.dumps(receipt))
print("\n".join(str(p) for p in pairs))
