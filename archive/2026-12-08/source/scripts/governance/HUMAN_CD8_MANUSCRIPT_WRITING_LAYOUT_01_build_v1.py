"""Writing/layout only. Read accepted small outputs; never load expression objects.

This script hashes source files, transcribes accepted values and assembles documents.
It does not fit models, score programs, change membership, or redraw data plots.
"""
from pathlib import Path
import csv
import hashlib
import json
import re
import shutil
from datetime import datetime, timezone
from html import escape
from PIL import Image, ImageOps, ImageDraw

ROOT = Path(__file__).resolve().parents[2]
TASK = "HUMAN-CD8-MANUSCRIPT-WRITING-LAYOUT-01"
A = "HUMAN-CD8-END-TO-END-EVIDENCE-AUDIT-AND-RESULTS-INTEGRATION-01"
B = "HUMAN-GSE253903-CD8-ENTRY-STATE-01"
F = "HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01"
S = "HUMAN-GSE253903-PATIENT-SYMPTOM-ASSOCIATION-01"
P = "HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01"
M = "HUMAN-GSE246315-MODULE-VALIDATION-01"
RUN = ROOT / "results/HUMAN_CD8_MANUSCRIPT_WRITING_LAYOUT_01_v1"
TABLES = ROOT / "results/tables"
REPORTS = ROOT / "reports"
LOG = ROOT / "logs" / (TASK + ".log")

def now():
    return datetime.now(timezone.utc).isoformat()

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024*1024), b""):
            h.update(b)
    return h.hexdigest()

def rel(p):
    return p.relative_to(ROOT).as_posix()

def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def writecsv(p, data):
    assert data, p
    with p.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)

def log(message):
    with LOG.open("a", encoding="utf-8") as f:
        f.write(f"{now()} {message}\n")

def main():
    RUN.mkdir(parents=True, exist_ok=True)
    (RUN / "qa").mkdir(exist_ok=True)
    previous_qa = TABLES / (TASK + "_numerical_claim_QA_v1.csv")
    if previous_qa.exists() and any(r["result"] == "FAIL" for r in rows(previous_qa)):
        saved = RUN / "qa/numerical_claim_QA_before_phrase_check_repair.csv"
        if not saved.exists():
            shutil.copy2(previous_qa, saved)
        log("ENGINEERING REPAIR: AssertionError: Writing source check failed; exact phrase check expected 'not replication of' while manuscript says 'does not replicate the original A/B rule'. Check aligned to actual explicit restriction; no manuscript/scientific change. Prior failed QA preserved.")
    log("START local writing/layout; no SSH; no expression/RDS loading; no new scientific analysis")
    log("AUTHORIZATION current user explicitly authorizes task; historical taskbook NOT_STARTED retained unchanged")
    log("Path discovery corrected nonexistent historical report/script guesses; no scientific operation attempted")
    tb = REPORTS / "tasks" / (TASK + "_executor_task_v1.md")
    assert sha(tb) == "9c3f8adbab4a993739b85be53a4193a6becec282e303d9d42b1c419961b5b2ee"
    pre = []
    for r in rows(TABLES / (A + "_output_manifest_v1.csv")):
        p = ROOT / r["path"]
        ok = p.exists() and p.stat().st_size == int(r["bytes"]) and sha(p) == r["sha256"]
        pre.append({"path": r["path"], "check": "PRIOR_DELIVERY_BYTES_SHA256", "result": "PASS" if ok else "FAIL"})
    writecsv(TABLES / (TASK + "_preflight_v1.csv"), pre)
    assert all(r["result"] == "PASS" for r in pre), "Prior delivery drift; do not assemble"
    figure_rows = rows(TABLES / (A + "_figure_order_v1.csv"))
    supp = rows(TABLES / (A + "_supplement_table_order_v1.csv"))
    claims = rows(TABLES / (A + "_claim_to_evidence_v1.csv"))
    previous = {str(Path(r["path"])): r for r in rows(TABLES / (A + "_input_snapshot_v1.csv"))}
    protected = {tb, ROOT / "STATUS.md", ROOT / "PROJECT_CURRENT.md"}
    protected.update(ROOT / r["path"] for r in rows(TABLES / (A + "_output_manifest_v1.csv")))
    for r in figure_rows:
        if r["figure"] != "Fig1":
            protected.update(ROOT / x for x in r["existing_files"].split(";"))
    for r in supp:
        protected.update(ROOT / x for x in r["evidence_files"].split(";"))
    protected.update(ROOT / r["result_file"] for r in claims)
    for p in [
        REPORTS / "HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_controller_report_v2.md",
        REPORTS / "tasks/HUMAN-GSE253903-INPUT-CD8-FEASIBILITY-01_method_lock_v1.md",
        REPORTS / "tasks" / (B + "_PhaseCD_method_lock_v1.md"),
        REPORTS / (F + "_integrated_report_v1.md"),
        REPORTS / (M + "_integrated_report_v1.md"),
        REPORTS / (P + "_integrated_report_v1.md"),
        TABLES / (B + "_PhaseB_cluster_decisions_reviewed_v1.csv"),
    ]:
        protected.add(p)
    snapshot = []
    for p in sorted(protected):
        assert p.exists(), p
        digest = sha(p)
        prev = previous.get(str(Path(rel(p))))
        binding = "CURRENT_DIRECT_SOURCE"
        if prev and p.name != "PROJECT_CURRENT.md":
            assert digest == prev["sha256"], f"Source drift: {p}"
            binding = "PRIOR_ACCEPTED_SNAPSHOT_MATCH"
        snapshot.append({"path": rel(p), "bytes": p.stat().st_size, "sha256": digest, "binding": binding,
                         "role": "ADMIN_CURRENT" if p.name == "PROJECT_CURRENT.md" else "PROTECTED"})
    writecsv(TABLES / (TASK + "_input_snapshot_v1.csv"), snapshot)
    before = RUN / "PROJECT_CURRENT.before.md"
    if not before.exists():
        shutil.copy2(ROOT / "PROJECT_CURRENT.md", before)
    (RUN / "authorization_v1.json").write_text(json.dumps({
        "task": TASK, "timestamp": now(), "authority": "current explicit user authorization",
        "scope": "Methods, Results, accepted figures; Markdown plus HTML review preview",
        "scientific_computation": False, "server_connection": False,
        "taskbook_sha256": sha(tb), "old_taskbook_status_preserved": True,
        "word_pdf": "NOT GENERATED; taskbook requires separate format authorization",
        "workers": "single writer; local document rendering only; no scientific workers"
    }, ensure_ascii=False, indent=2), encoding="utf-8")

    # Frozen numerical architecture. No new biological edges or derived statistics.
    architecture = '''<svg xmlns="http://www.w3.org/2000/svg" width="1320" height="870" viewBox="0 0 1320 870" role="img" aria-labelledby="title desc">
<title id="title">Three human evidence layers</title><desc id="desc">Three separate data roles; no candidate transfer or pooled patient total. Coronary 127 is not carotid A90 plus B222.</desc>
<style>text{font-family:Arial,sans-serif;fill:#172b36} .h{font-size:25px;font-weight:700}.t{font-size:21px}.s{font-size:18px}.k{font-size:17px;letter-spacing:1px;fill:#416375}.rule{stroke:#c6d2d9;stroke-width:1.5}</style>
<rect width="1320" height="870" fill="white"/>
<text x="40" y="54" class="h">Three data layers, three distinct evidence roles</text>
<text x="40" y="90" class="t">No pooled patient denominator · no transfer of candidate membership</text>
<rect x="40" y="126" width="392" height="580" rx="8" fill="#f3f7f9" stroke="#aabdc8"/>
<rect x="464" y="126" width="392" height="580" rx="8" fill="#f3f7f9" stroke="#aabdc8"/>
<rect x="888" y="126" width="392" height="580" rx="8" fill="#f3f7f9" stroke="#aabdc8"/>
<text x="62" y="166" class="k">A · CORONARY DISCOVERY</text>
<text x="62" y="211" class="h">Retained working atlas</text>
<text x="62" y="260" class="t">262,773 whole-tissue cells</text>
<text x="62" y="300" class="t">49,783 unified T cells*</text>
<text x="62" y="340" class="t">16,323 CD8 · 11 NN clusters</text>
<line x1="62" y1="370" x2="410" y2="370" class="rule"/>
<text x="62" y="412" class="t">127 operational candidates</text>
<text x="62" y="452" class="t">473 supporting unresolved</text>
<text x="62" y="511" class="s">Formal NN partition retained.</text>
<text x="62" y="545" class="s">SNN shadow: sensitivity only.</text>
<text x="62" y="608" class="s">Discovery context, not pooled</text>
<text x="62" y="638" class="s">disease or identity confirmation.</text>
<text x="486" y="166" class="k">B · GSE253903 CAROTID</text>
<text x="486" y="211" class="h">Patient comparisons</text>
<text x="486" y="260" class="t">12 patients · 27 technical runs</text>
<text x="486" y="300" class="t">2,698 core CD8 · 7 SNN states</text>
<text x="486" y="340" class="t">A90 + B222 RNA-pattern cells</text>
<line x1="486" y1="370" x2="834" y2="370" class="rule"/>
<text x="486" y="412" class="t">C1: 7 paired patients</text>
<text x="486" y="452" class="t">143 candidates / 467 references</text>
<text x="486" y="492" class="t">853 tested / 19 reported genes</text>
<text x="486" y="550" class="s">Symptoms: 6 versus 6 patients;</text>
<text x="486" y="582" class="s">no clear association detected.</text>
<text x="486" y="638" class="s">Selection-conditioned evidence.</text>
<text x="910" y="166" class="k">C · GSE246315 CAROTID</text>
<text x="910" y="211" class="h">Module context</text>
<text x="910" y="260" class="t">12 newly generated patients</text>
<text x="910" y="300" class="t">11 eligible paired comparisons</text>
<text x="910" y="340" class="t">Fixed 19-gene signed module</text>
<line x1="910" y1="370" x2="1258" y2="370" class="rule"/>
<text x="910" y="412" class="t">Author naive / GZMK EM</text>
<text x="910" y="452" class="t">2,685 / 2,168 cells</text>
<text x="910" y="511" class="s">11/11 effects in one direction;</text>
<text x="910" y="545" class="s">depth influence not excluded.</text>
<text x="910" y="608" class="s">Not A/B or C1 replication;</text>
<text x="910" y="638" class="s">not Tpex identity validation.</text>
<text x="40" y="752" class="s">* Unified T includes the separately admitted GSE184073 clean-singlet T subset.</text>
<text x="40" y="790" class="s">Coronary 127/473 and carotid A/B are different definitions, not successive gates.</text>
<text x="40" y="830" class="s">Architecture only · frozen counts transcribed · writing/layout v1 · 22 September 2026</text>
</svg>'''
    (RUN / "architecture_v1.svg").write_text(architecture, encoding="utf-8")

    captions = {
      "Fig1": ("Data architecture and evidence roles", "Three separate layers are shown, without a transfer of candidate membership or a pooled patient total. The coronary discovery framework retains 262,773 whole-tissue, 49,783 unified T and 16,323 CD8 cells; the T layer includes the separately admitted GSE184073 subset. Its 127 operational candidates and 473 supporting cells are not the GSE253903 A/B sets. GSE253903 contributes 12 patients, seven carotid working states and a seven-patient C1 paired comparison (143/467 cells). GSE246315 contributes 12 new patients, of whom 11 qualify for an author-state module contrast. This newly laid-out schematic transcribes frozen counts; it is not a new analysis or a validation funnel."),
      "Fig2": ("Carotid CD8 working states and frozen RNA-pattern candidates", "(a) Existing UMAP of 2,698 GSE253903 core cells from 12 patients, coloured by the seven-state working SNN partition. Embedding distances do not establish independent replication. (b) Existing broad-state marker DotPlot; dot size and colour follow the original detection/average-expression legends. (c) Existing source-relative candidate-layer display (A90/B222), shown as a definition-level visualization, not an independent identity test. C1 is a mixed memory/Tcm-featured background with activation; C6 remains mixed CD8/mural RNA unresolved (20 cells), retained in the core but not assigned candidate status. Source concentration and lineage boundaries are shown in Supplementary Figs. 1–2; the candidate rules do not establish confirmed stem-like or Tpex identity."),
      "Fig3": ("Within-patient transcript differences and uncertain symptom association", "(a) Existing mean-expression/effect plot for the paired C1 model: 143 candidates and 467 same-patient, same-state references from seven patients, forming 14 pseudobulk libraries. Each point is one of 853 non-definition features; blue marks the 19 genes meeting BH FDR < 0.05 and |log2FC| ≥ 0.5, and grey shows other tested features. The y-axis is candidate-minus-reference log2 fold change; the x-axis is average log2 CPM. Eleven of the predefined 25 markers passed expression filtering and were removed from the 864-feature testing set. (b) Existing top-ten heatmaps show patient-specific paired logCPM differences and leave-one-patient-out model effects; each omission fit contains six pairs. The top ten follow the frozen FDR/effect/ID ordering. The two heatmaps have different colour scales, with exact values printed; colour is not a P value. All 19 reported genes retain direction in seven omission runs and in S1, but not all remain significant. (c) Patient-level A+B/core fractions for six symptomatic and six asymptomatic plaque patients. Points are patients, not independent cells. The primary analysis retains the 2/21 low-denominator observation. Equally weighted mean difference: −3.65 percentage points; approximate 95% Welch CI [−13.00, 5.69]; two-sided studentized permutation P = 342/924 = 0.3701. These are source-relative RNA-rule fractions, not absolute Tpex abundance."),
      "Fig4": ("Restricted Hallmark enrichment and directional sensitivity", "(a) Existing dotplot for the fixed 853-gene ranking, sign(logFC) × sqrt(QLF), from the seven-patient C1 model. Hallmark is the primary testing family; colours and point sizes retain their original encodings. Four Hallmark sets meet within-family BH FDR < 0.05. (b) NES in the primary run, the depth-support run and seven leave-one-patient-out runs. Asterisks denote BH FDR < 0.05 within that run's Hallmark family; their absence is not a zero effect. All four primary sets retain direction; only MYC TARGETS V1 remains FDR-significant after depth restriction. The three negative sets have depth-sensitivity FDR 0.0870 and overlapping leading-edge genes. MYC-named enrichment largely reflects ribosomal/translation-associated transcripts, while COMPLEMENT has six leading-edge genes. Gene-set names are not measurements of pathway activity or evidence of Tpex identity. MSigDB 2025.1.Hs; original pathway v1 figures unchanged."),
      "Fig5": ("External directional module context in author-defined CD8 states", "(a) Existing paired patient medians of the fixed four-up-minus-15-down module in author-defined naive and GZMK effector-memory CD8 backgrounds. Lines connect states from the same patient. (b) Within-patient median differences, naive minus GZMK effector-memory. Eleven of 12 new patients have ≥20 cells per arm (2,685 naive and 2,168 effector-memory cells in total). CEA2, with eight naive cells, is hollow/descriptive and excluded from the main summary. The equally weighted mean difference is 1.863 standardized module units (approximate 95% t CI [1.763, 1.963]); the two-sided patient sign-flip test gives P = 2/2,048. All 11 main differences are positive. This is support along an external author-defined RNA state axis, not replication of A/B, C1, individual-gene significance, a specific pathway or Tpex identity. Depth effects remain unresolved (Supplementary Fig. 6)."),
      "SuppFig1": ("Operational entry and competing-lineage boundaries", "Existing Phase A γδ and lineage-competition displays for the 4,179 provisional keys and 526 outside-boundary keys. The accepted 2,698-cell core and extended set (4,088 including core) are distinct from the 617-cell boundary set. Boundary flags are evidence for review, not proof that every flagged cell is γδ, NK or a doublet. These displays predate downstream candidate scoring and remain unchanged. The separate coronary NN/SNN semantics are documented in Methods, not inferred from these carotid figures."),
      "SuppFig2": ("Source composition and mixed-RNA interpretation", "Existing source-composition display (corrected plotting version v2) and lineage DotPlot for seven frozen carotid states. Twelve GSMs correspond to 12 accepted study patient units; technical runs add no biological replicates. The largest sources account for 346/404 C2, 200/303 C3 and 179/241 C4 cells. C6 comprises 20 cells with mixed CD8/mural RNA and remains unresolved, not a confirmed vascular-derived T population. Presence across sources alone does not establish state replication, and source concentration does not justify deleting a cluster."),
      "SuppFig3": ("Definition programs, contextual display and nested extended-set sensitivity", "Existing program-score violins, Tpex-context display and core/extended sensitivity. Scores use the frozen core mean/sample-SD baseline, not a newly optimized scale. The named programs and A/B patterns are operational RNA descriptions. The TCF7/PDCD1/TOX/memory rank-based context display has no final identity cutoff; zero counts can still have positive tied ranks. Core (2,698) is contained within extended (4,088), so the two are not independent groups; common-cell score agreement is a computational consistency check. No candidate membership was redefined. Full output, including unresolved and C6 cells, is retained."),
      "SuppFig4": ("Paired-library QC and depth-support limits", "Existing QC for the 14 pseudobulk libraries from seven paired C1 patients. Raw count totals range from 18,604 to 577,958, and TMM factors from 0.832 to 1.091. Library normalization is not proof that depth or selection effects have been removed. Prespecified S1 restricts candidates to both same-patient reference marginal ranges for log-depth and detected features (131 candidates/467 references); it is not full covariate matching. The displayed data and axes are unchanged."),
      "SuppFig5": ("Prespecified symptom-association sensitivities", "Existing patient-level checks for the A+B/core endpoint. The main analysis has 12 patients (six/six); the ≥50-core sensitivity omits carotid_14, giving five symptomatic and six asymptomatic patients. Other checks omit each patient or remove C6 only from denominators, without changing A/B membership. Patient-removal effect estimates are dependent sensitivity results, not independent replications. Negative point estimates do not establish protection or equivalence, and both symptom groups have plaques."),
      "SuppFig6": ("External depth association as an interpretation limit", "Existing depth-context summaries for the 12 new GSE246315 patients; 11 enter the primary module endpoint. Author-naive cells have higher UMI depth in all 12, with median UMI ratios of 1.462–2.286. Module–UMI correlations range from 0.198 to 0.597, and module–detected-feature correlations from 0.041 to 0.233. These are descriptive within-source associations, without cell-level P values. No favourable normalization was selected after inspection, and residual depth influence remains a limit on the module interpretation.")
    }
    # Flatten the accepted order, assigning external panel labels only.
    groups = {}
    for r in figure_rows:
        key = r["figure"]
        if key not in groups:
            groups[key] = []
        if key != "Fig1":
            groups[key].extend(ROOT / x for x in r["existing_files"].split(";"))
    groups["Fig1"] = [RUN / "architecture_v1.svg"]
    inventory, panels, figure_md = [], [], ["# Main and supplementary figures · v1\n",
       "22 September 2026. Original scientific images are linked without editing, cropping or rescaling their data. Panel letters below are layout annotations outside the images. Open an original for full resolution. The architecture schematic alone is newly laid out from frozen counts.\n"]
    for key, paths in groups.items():
        title, cap = captions[key]
        if key in {"Fig2", "SuppFig1", "SuppFig2", "SuppFig3"}:
            cap += " Historical image footers such as 'proposed', 'not verified patient' or 'not donor' record the original drawing stage. They do not supersede the later accepted seven-state partition and 12 study-declared patient mapping used in this manuscript; they also do not imply recovery of private clinical identifiers."
        label = key.replace("SuppFig", "Supplementary Fig. ").replace("Fig", "Fig. ") if not key.startswith("Supp") else "Supplementary Fig. " + key[7:]
        figure_md.append(f"## {label} | {title}\n\n{cap}\n")
        for i, p in enumerate(paths):
            panel = chr(97+i) if len(paths) > 1 else ""
            pid = key + ("-"+panel if panel else "")
            link = "../" + rel(p)
            figure_md.append(f"### {label}{panel} · original panel\n\n![{escape(title)} — {panel or 'whole figure'}]({link})\n\n[Open original at full resolution]({link})\n")
            if p.suffix.lower() == ".png":
                with Image.open(p) as im:
                    width, height = im.size
            else:
                width, height = 1320, 870
            inventory.append({"figure": key, "panel": panel or "whole", "source": rel(p), "bytes": p.stat().st_size,
                "sha256": sha(p), "width_px": width, "height_px": height,
                "treatment": "NEW_SCHEMATIC_FROZEN_COUNTS" if key == "Fig1" else "UNCHANGED_ORIGINAL",
                "caption_scope": cap})
            panels.append({"id": pid, "group": key, "label": label + panel, "title": title, "caption": cap, "source": str(p),
                           "historical_note": key in {"Fig2", "SuppFig1", "SuppFig2", "SuppFig3"},
                           "width": width, "height": height, "placement": "supplement" if key.startswith("Supp") else "main"})
    (REPORTS / (TASK + "_figures_v1.md")).write_text("\n".join(figure_md), encoding="utf-8")
    writecsv(TABLES / (TASK + "_figure_registry_v1.csv"), inventory)
    index = ["# Source tables and reproducibility index · v1\n",
        "These links retain the accepted original files, including complete/nonsignificant results. They are not reanalyses. Numbered supplementary tables may comprise multiple source files.\n"]
    for r in supp:
        index.append(f"## {r['order']} · {r['scope']}\n")
        for x in r["evidence_files"].split(";"):
            index.append(f"- [{Path(x).name}](../{x})\n")
    index.append("## Exact program / entry / parameter records\n")
    extra = [
        "reports/tasks/" + B + "_PhaseCD_method_lock_v1.md",
        "reports/" + B + "_entry_rules_reviewed_v1.md",
        "reports/tasks/" + F + "_executor_task_v1.md",
        "reports/" + P + "_integrated_report_v1.md",
        "reports/" + M + "_integrated_report_v1.md",
        "reports/HUMAN-CD8-METHOD-EXPLANATION-CORRECTION-01/manuscript_methods_results_corrected_v1.md"
    ]
    for x in extra:
        assert (ROOT / x).exists(), x
        index.append(f"- [{Path(x).name}](../{x})\n")
    (REPORTS / (TASK + "_source_index_v1.md")).write_text("\n".join(index), encoding="utf-8")

    manuscript = (REPORTS / (TASK + "_manuscript_v1.md")).read_text(encoding="utf-8")
    checks = []
    def check(name, ok, evidence):
        checks.append({"check": name, "result": "PASS" if ok else "FAIL", "evidence": evidence})
    for c in claims:
        check("claim_anchor_" + c["claim_id"], c["claim_id"] in manuscript, c["result_file"])
    gene = rows(TABLES / (A + "_report19_verified_values_v1.csv"))
    check("report_gene_rows_19", len(gene)==19, A + "_report19_verified_values_v1.csv")
    for g in gene:
        check("reported_symbol_"+g["submitted_symbol"], g["submitted_symbol"] in manuscript, "Accepted report19 row; no effects recomputed")
    check("report_directions_4_15", sum(float(g["logFC"])>0 for g in gene)==4 and sum(float(g["logFC"])<0 for g in gene)==15,
          "Arithmetic transcription check only")
    terms = rows(TABLES / (A + "_pathway_claim_values_v1.csv"))
    for t in terms:
        if t["database"] == "Hallmark" and float(t["BH_FDR"]) < .05:
            n = float(t["NES"])
            token = f"{n:.3f}".replace("-", "−")
            check("primary_NES_"+t["term"], token in manuscript, f"accepted NES={n}; no enrichment run")
    for token in ["262,773", "49,783", "16,323", "2,698", "4,088", "617", "143", "467", "853", "19", "342/924", "0.3701", "1.863", "2/2,048", "0.0870"]:
        check("numeric_token_"+token, token in manuscript, "Accepted storyline/claim records; token presence is not sole validation")
    check("five_results_sections", manuscript.split("## Methods")[0].count("### ")==5, "Frozen five-part Results structure")
    check("no_unrequested_sections", not any(x in manuscript for x in ["## Introduction", "## Discussion", "## Abstract"]), "Only Methods/Results/table/editorial scope")
    check("clinical_negative_retained", "no clear evidence of symptom association" in manuscript, "CL05; not equivalence")
    check("state_and_selection_limits", "same-RNA selection effects" in manuscript and "does not replicate the original A/B rule" in manuscript, "CL03/CL08 scope retained; exact manuscript wording")
    writecsv(TABLES / (TASK + "_numerical_claim_QA_v1.csv"), checks)
    assert all(c["result"]=="PASS" for c in checks), "Writing source check failed"
    writecsv(TABLES / (TASK + "_claim_sources_v1.csv"), [{**c, "manuscript_anchor": c["claim_id"], "writing_action": "EXPANDED_FROM_ACCEPTED_STORYLINE_NO_NEW_CLAIM"} for c in claims])
    writecsv(TABLES / (TASK + "_document_diff_v1.csv"), [
        {"component": "Methods", "before": A + "_Methods_Results_figures_outline_v1.md", "after": TASK + "_manuscript_v1.md", "change": "Expanded actual parameters, patient unit and scoring details; no scientific change"},
        {"component": "Results", "before": A + "_Results_storyline_v1.md", "after": TASK + "_manuscript_v1.md", "change": "Five English subsections, CL01–09 retained; negative and sensitivity results explicit"},
        {"component": "Figures", "before": A + "_figure_order_v1.csv", "after": TASK + "_figures_v1.md", "change": "Existing PNG unchanged; panel labels, full captions and new frozen-count architecture only"},
        {"component": "Tables", "before": A + "_supplement_table_order_v1.csv", "after": TASK + "_source_index_v1.md", "change": "Original CSV links, not recalculated or abridged scientific data"},
        {"component": "Status", "before": "PROJECT_CURRENT.md historical not-started entry", "after": "versioned closeout navigation", "change": "Current explicit authorization and writing completion only; original taskbook and STATUS preserved"}
    ])
    docs = [{"id": "manuscript", "title": "Methods & Results", "source": str(REPORTS / (TASK + "_manuscript_v1.md"))},
            {"id": "terminology", "title": "Terminology ledger", "source": str(REPORTS / (TASK + "_terminology_ledger_v1.md"))},
            {"id": "source-index", "title": "Source tables", "source": str(REPORTS / (TASK + "_source_index_v1.md"))}]
    (RUN / "render_input_v1.json").write_text(json.dumps({"task": TASK, "root": str(ROOT), "run": str(RUN), "docs": docs, "panels": panels}, ensure_ascii=False, indent=2), encoding="utf-8")
    log(f"PREVIEW_READY prior_manifest={len(pre)} protected_sources={len(snapshot)} numeric_claim_checks={len(checks)} figure_panels={len(panels)}; no scientific figures redrawn")
    print(json.dumps({"prior_manifest_pass": len(pre), "protected_sources": len(snapshot), "checks": len(checks), "panels": len(panels)}, ensure_ascii=False))

if __name__ == "__main__":
    main()
