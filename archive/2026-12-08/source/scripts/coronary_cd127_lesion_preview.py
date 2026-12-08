"""Descriptive protein differences in frozen coronary states, without splitting C2."""
from pathlib import Path
import json
import platform
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
OUT = TABLES / "冠脉CD127病变对照预览_20261202_v1"
PROTEIN = "ADT_IL7R.1"
LESION = "Coronary_Artery_Lesion_Disease01"


def summarize(cells, clinical):
    early = cells.new_cluster.eq("LUO_V1_C2")
    neighbor = cells.refined_6state.str.startswith("GZMK")
    assert not (early & neighbor).any()
    selected = cells[early | neighbor].copy()
    selected["state"] = early[early | neighbor].map({True: "C2", False: "GZMK"})
    states = selected.groupby(["sample_batch", "state"])[PROTEIN].agg(["mean", "count"]).unstack()
    states.columns = [f"{group}_{stat}" for stat, group in states.columns]
    result = clinical.merge(states.reset_index(), on="sample_batch", how="left", validate="one_to_one")
    result["C2_minus_GZMK_CLR"] = result.C2_mean - result.GZMK_mean
    return result


if __name__ == "__main__":
    fake = pd.DataFrame({"sample_batch": ["s"]*3, "new_cluster": ["LUO_V1_C2","x","x"],
                         "refined_6state": ["early","GZMK","GZMK"], PROTEIN: [4,1,3]})
    assert summarize(fake, fake[["sample_batch"]].drop_duplicates()).C2_minus_GZMK_CLR.item() == 2
    OUT.mkdir(exist_ok=True, parents=True)
    environment = {"python": platform.python_version(), "pandas": pd.__version__, "workers": 1,
                   "synthetic_summary": "PASS"}
    receipt = OUT / "环境预检.json"
    if not receipt.exists():
        receipt.write_text(json.dumps(environment, indent=2), encoding="utf8")
    assert json.loads(receipt.read_text(encoding="utf8")) == environment
    if "--preflight" in sys.argv:
        print(environment)
        sys.exit(0)
    cells = pd.read_csv(TABLES / "LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz",
                        usecols=["barcode", "sample_batch", "new_cluster", "refined_6state", PROTEIN])
    clinical = pd.read_csv(TABLES / "LUO_CLOSURE_ERRATA_v2/N1_coronary_26sample_ecosystem_proportions_v2.csv",
                           usecols=["sample_batch", "HF_group", LESION])
    assert len(cells) == 15973 and cells.barcode.is_unique and cells[PROTEIN].notna().all()
    assert set(cells.sample_batch) == set(clinical.sample_batch)
    result = summarize(cells, clinical)
    assert len(result) == 26 and result.C2_count.sum() == 2153 and result.GZMK_count.min() > 0
    result.to_csv(OUT / "逐样本蛋白差值.csv", encoding="utf-8-sig", index=False, mode="x")
