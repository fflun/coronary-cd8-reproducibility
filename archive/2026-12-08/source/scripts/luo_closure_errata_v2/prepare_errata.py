"""Initialize LUO_CLOSURE_ERRATA_v2/run01, snapshot administrative_before,
freeze local inputs & official resources, and verify SHA-256 manifest."""
from pathlib import Path
import json
import hashlib
import shutil

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_CLOSURE_ERRATA_v2/run01"
RES = R / "resources"
R.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

before_dir = R / "administrative_before"
if not before_dir.exists():
    before_dir.mkdir(parents=True)
    for nm in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
        shutil.copy2(ROOT / nm, before_dir / nm)

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

# Copy frozen staged inputs & official resources from prior runs (never altering originals)
prev_cl = ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01"
for fn in ["m1_pure_15973_cells.csv.gz", "m2_coronary4_3029_cells.csv.gz", "clinical_g314_26_merged.csv"]:
    shutil.copy2(prev_cl / fn, R / fn)

for fn in [
    "CellChatDB.human.rda",
    "CellChat_v2_official_modeling.R",
    "dorothea_ABC_human_official.csv.gz",
    "decoupler-1.8.0-py3-none-any.whl",
    "decoupler-1.9.2-py3-none-any.whl",
]:
    shutil.copy2(prev_cl / "resources" / fn, RES / fn)

config = {
    "task": "LUO_CLOSURE_ERRATA_v2",
    "run": "run01",
    "authorization": "User authorized executing Remediation Items 1+2 from the 2026-11-24 independent audit to fix all 4 confirmed issues from 独立验收报告.md (2026-11-20) while preserving prior sealed runs untouched: (1) Fix GSE222318 T_marker_detected integer 0-3 parsing bug -> rebuild Tier 1 (737) TCR clonal sharing, remove false 64.1% dropout & hardcoded <1e-20; (2) Fix ISG+ CD8+ T (188 cells) label mapping -> close all 150,339 whole-coronary cells across 26/26 samples & populate ISG in R1 TF regulons; (3) Upgrade adapted CellChatDB.human communication inference to nboot=1,000 with Phipson-Smyth (exceed+1)/(nboot+1) empirical P-values, BH-FDR, within-donor stratified permutation, per-artery ligand-receptor co-expression support, and transparent method/sampling documentation; (4) Tighten all figure/report claims across S1-S5, R1-R3, and write GPT handoff brief.",
    "seed": 20261124,
    "remote_inputs": {
        "g314_full_150k_rds": "/home/data/t130627/coronary_Tcell/GSE314596_integrated_annotated.rds",
        "g314_full_150k_bytes": 7075428023,
        "g314_full_150k_sha256": "f7803eb404cbed5eb8941a06d068da58f084a104db80a17e6ec3e8df2465ff89",
        "luo_cd8ab_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_PURE_ENTRY_v1/run01/LUO_CD8AB_result.rds",
        "luo_cd8ab_sha256": "284f4ddaee02a56ebe385901a9b5c824f50715d7e255fa93dd771f73a8e8eb17",
        "g131778_whole_plaque_rds": "/home/data/t130627/coronary_Tcell/GSE131778_merged_raw.rds",
        "g131778_whole_plaque_bytes": 45489809,
        "scanpy_python": "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python"
    },
    "cellchat_adapted_params": {
        "database": "Official jinworks/CellChat CellChatDB.human.rda (3,233 interactions)",
        "db_sha256": sha256_file(RES / "CellChatDB.human.rda"),
        "implementation": "Project-adapted R implementation of CellChat v2 Hill mass-action & complex/cofactor equations (from jinworks/CellChat R/modeling.R); NOT compiled CellChat R package",
        "type": "truncatedMean",
        "trim": 0.05,
        "Kh": 0.5,
        "n": 1,
        "population_size": False,
        "nboot_global": 1000,
        "nboot_donor_stratified": 1000,
        "pvalue_formula": "Phipson & Smyth (2010): (exceed + 1) / (nboot + 1); min empirical p = 1/1001 = 0.000999",
        "max_sketch_per_large_group": 1500,
        "min_pct": 0.03
    }
}
(R / "config.json").write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")

tracked = [
    ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/IDENTITY_STATE_TCR_JOIN.csv",
    ROOT / "results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/remote_export/IDENTITY_LOCAL_FINAL_COLLECTION_01/tables/MARKER_COUNTS.csv",
    ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/TCR_ALL_RNA_BRIDGE.csv",
    ROOT / "results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_DOWNSTREAM_01_v1/tables/T_SUBSET_UMAP.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_surface_panel_LODO_summary.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M2_coronary_condition_state_and_program_summary.csv",
    ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1/R2_Coronary4_3029_TF_regulon_summary.csv",
    ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1/R3_GSE253902_Carotid_TF_regulon_paired_patients.csv",
    ROOT / "results/tables/LUO_NICHE_REGULON_CLOSURE_v1/R3_GSE253902_Carotid_Surface_predicts_TF_regulon.csv",
]
manifest = [{"path": str(p.relative_to(ROOT)).replace("\\", "/"), "bytes": p.stat().st_size, "sha256": sha256_file(p)} for p in tracked]
(R / "input_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({"status": "ERRATA_PREPARED", "tracked_inputs": len(manifest)}, indent=2))
