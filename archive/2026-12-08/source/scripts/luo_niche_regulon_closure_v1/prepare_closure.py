"""Prepare staged inputs, official CellChat v2 & DoRothEA/decoupler resources,
and SHA256 input manifest for LUO_NICHE_REGULON_CLOSURE_v1/run01."""
from pathlib import Path
import json
import hashlib
import shutil
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_NICHE_REGULON_CLOSURE_v1/run01"
RES = R / "resources"
R.mkdir(parents=True, exist_ok=True)
RES.mkdir(parents=True, exist_ok=True)

# Ensure administrative_before exists
before_dir = R / "administrative_before"
if not before_dir.exists():
    before_dir.mkdir(parents=True)
    for nm in ["AGENTS.md", "PROJECT_CURRENT.md", "STATUS.md"]:
        shutil.copy2(ROOT / nm, before_dir / nm)

def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

# Stage purified CD8 6-state cell annotations from LUO_DISCOVERY_REFINEMENT_v1/run01
src_m1_cells = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz"
src_m2_cells = ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M2_coronary4_3029_cells_3methods_and_programs.csv.gz"
src_clin26 = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01/clinical_g314_26_rich.csv"
src_author_meta26 = ROOT / "results/tables/GSE314596_sample_metadata_summary.csv"

shutil.copy2(src_m1_cells, R / "m1_pure_15973_cells.csv.gz")
shutil.copy2(src_m2_cells, R / "m2_coronary4_3029_cells.csv.gz")

# Merge author_Disease (coronary artery atherosclerosis 0/1) & Race into clinical_g314_26_merged.csv
c26 = pd.read_csv(src_clin26)
am26 = pd.read_csv(src_author_meta26).rename(columns={
    "Disease": "Coronary_Artery_Lesion_Disease01",
    "Stent": "author_object_Stent",
    "HF": "author_object_HF_initial",
    "n": "total_coronary_cells_150k"
})
c26["sampleID_short"] = c26["sample_batch"].str.replace("^GSE314596_", "", regex=True)
c26_merged = c26.merge(
    am26[["sampleID", "total_coronary_cells_150k", "Coronary_Artery_Lesion_Disease01", "Race", "author_object_HF_initial"]],
    left_on="sampleID_short", right_on="sampleID", how="left", validate="one_to_one"
)
assert c26_merged["total_coronary_cells_150k"].sum() == 150339, "Total cells across 26 samples must equal 150,339"
c26_merged.to_csv(R / "clinical_g314_26_merged.csv", index=False)

config = {
    "task": "LUO_NICHE_REGULON_CLOSURE_v1",
    "run": "run01",
    "authorization": "User authorized completing the final two top-tier bioinformatics pillars (1: Whole-Coronary 150,339-cell ecosystem panorama + C2b Tr-Stem <-> cDC1/Endothelium/Macrophage/ModSMC niche cell-cell communication; 2: Upstream TF Regulon network activity via DoRothEA + decoupler ULM/AUCell across multi-cohort vascular CD8+ T cells) AND sealing all 5 reviewer-grade statistical rigor & sensitivity refinements.",
    "seed": 20261118,
    "remote_inputs": {
        "g314_full_150k_rds": "/home/data/t130627/coronary_Tcell/GSE314596_integrated_annotated.rds",
        "g314_full_150k_bytes": 7075428023,
        "g314_full_150k_sha256": "f7803eb404cbed5eb8941a06d068da58f084a104db80a17e6ec3e8df2465ff89",
        "luo_cd8ab_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_PURE_ENTRY_v1/run01/LUO_CD8AB_result.rds",
        "luo_cd8ab_sha256": "284f4ddaee02a56ebe385901a9b5c824f50715d7e255fa93dd771f73a8e8eb17",
        "coronary4_3029_rds": "/home/data/t130627/coronary_Tcell/atlas/results/LUO_DISCOVERY_REFINEMENT_v1/run01/CORONARY4_PURE_CD8AB_3029.rds",
        "coronary4_3029_sha256": "1259450a2501d988c0d18216f826fd092a31a13c69786b9e53dfa19a2ee06c9b",
        "g131778_whole_plaque_rds": "/home/data/t130627/coronary_Tcell/GSE131778_merged_raw.rds",
        "g131778_whole_plaque_bytes": 45489809,
        "scanpy_python": "/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python"
    },
    "official_methods_and_resources": {
        "CellChat_v2": {
            "source_repo": "https://github.com/jinworks/CellChat (main)",
            "db_file": "resources/CellChatDB.human.rda",
            "db_sha256": sha256_file(RES / "CellChatDB.human.rda"),
            "modeling_file": "resources/CellChat_v2_official_modeling.R",
            "modeling_sha256": sha256_file(RES / "CellChat_v2_official_modeling.R"),
            "parameters": {
                "type": "truncatedMean",
                "trim": 0.05,
                "Kh": 0.5,
                "n": 1,
                "population.size": False,
                "nboot": 200,
                "max_sketch_per_large_group": 1500
            },
            "adaptation_note": "Directly invokes official jinworks/CellChat computeExpr_LR, computeExpr_complex, computeExpr_coreceptor, computeExpr_agonist, computeExpr_antagonist, and Hill mass-action + label-permutation loop on Seurat log-normalized RNA matrix without requiring C++ package compilation; rare populations (<1,500 cells including C2b, cDC1, pDC, Lymphatic) are kept at 100% without downsampling."
        },
        "DoRothEA_and_decoupler": {
            "regulon_repo": "https://github.com/saezlab/dorothea (master/data/dorothea_hs.rda, levels A,B,C)",
            "regulon_file": "resources/dorothea_ABC_human_official.csv.gz",
            "regulon_sha256": sha256_file(RES / "dorothea_ABC_human_official.csv.gz"),
            "decoupler_wheels": {
                "1.8.0": sha256_file(RES / "decoupler-1.8.0-py3-none-any.whl"),
                "1.9.2": sha256_file(RES / "decoupler-1.9.2-py3-none-any.whl")
            },
            "methods": ["decoupler.run_ulm (Univariate Linear Model t-statistics)", "decoupler.run_aucell (Rank-based AUCell enrichment)"],
            "min_n_targets": 5
        }
    }
}
(R / "config.json").write_text(json.dumps(config, ensure_ascii=False, indent=2), encoding="utf-8")

tracked_inputs = [
    src_m1_cells,
    src_m2_cells,
    src_clin26,
    src_author_meta26,
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_donor26_C2a_C2b_clinical_multimodal.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_surface_panel_LODO_summary.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/L1_GSE253902_coronary_frozen_weights_zeroshot_transfer.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/M2_coronary_condition_state_and_program_summary.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/L2_GSE222318_TCR_clonal_sharing_across_tiers.csv",
    ROOT / "results/tables/LUO_DISCOVERY_REFINEMENT_v1/L2_GSE222318_expanded_and_bridging_TCR_clones_CDR3.csv",
]
manifest = []
for fp in tracked_inputs:
    manifest.append({
        "path": str(fp.relative_to(ROOT)).replace("\\", "/"),
        "bytes": fp.stat().st_size,
        "sha256": sha256_file(fp),
    })
(R / "input_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({"status": "PREPARED", "tracked_inputs": len(manifest), "total_150k_verified": int(c26_merged["total_coronary_cells_150k"].sum())}, indent=2))
