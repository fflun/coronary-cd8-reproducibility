"""Read-only verification of calibrated strict heterotypic doublet rules against CITE-seq ADT ground truth."""
from pathlib import Path
import sys, json

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
sys.path.insert(0, str(ROOT / 'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN

REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UMAP_SEPARATION_v1/run01'

code = 'root=' + repr(REMOTE) + '\n' + r'''
import subprocess, json
from pathlib import Path

r = Path(root)
r_script = """
cfg <- jsonlite::fromJSON('config.json', simplifyVector = FALSE)
.libPaths(c(file.path(cfg$parent, 'task_library'), '/home/data/t130627/R_libs', .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(SeuratObject); library(Matrix); library(data.table); library(jsonlite)})
o <- readRDS(cfg$source)
cnt <- GetAssayData(o, assay = 'RNA', layer = 'counts')
cells <- fread('inputs/cells.csv', data.table = FALSE)
adt <- read.csv(gzfile('gse314596_cd8_adt_clr.csv.gz'), check.names = FALSE, stringsAsFactors = FALSE)
qc1 <- read.csv(gzfile('cd8_qc_flags.csv.gz'), check.names = FALSE, stringsAsFactors = FALSE)

# Strict core lineage genes ONLY (excluding ambient IG*, JCHAIN, MZB1, CST3, ACTA2, TAGLN, CD79B which appear as soup or endogenous T transcripts)
b_core <- intersect(c('CD19', 'MS4A1', 'CD79A', 'BANK1', 'CD22', 'PAX5', 'FCRL1'), rownames(cnt))
mye_core <- intersect(c('LYZ', 'S100A8', 'S100A9', 'CD14', 'C1QA', 'C1QB', 'C1QC', 'CD68', 'FCN1', 'CSF1R', 'MARCO'), rownames(cnt))
str_core <- intersect(c('COL1A1', 'COL1A2', 'COL3A1', 'DCN', 'LUM', 'MYH11', 'VWF', 'CDH5', 'CLDN5'), rownames(cnt))
rbc_core <- intersect(c('HBB', 'HBA1', 'HBA2'), rownames(cnt))
plt_core <- intersect(c('PPBP', 'PF4', 'GP9'), rownames(cnt))

eval_strict <- function(gs, min_g, min_u) {
  subm <- cnt[gs, , drop = FALSE]
  (Matrix::colSums(subm > 0) >= min_g) & (Matrix::colSums(subm) >= min_u)
}

# Option 1: Strict multi-gene core RNA (>=3 core genes & >=5 UMI for B/myeloid/stromal; >=2 genes & >=5 UMI for RBC/platelet)
# PLUS for GSE314596 with valid ADT_UMI>=50, B/myeloid doublets adjudicated by ADT or >=3 core RNA genes
f_mt <- qc1$rule_mt_exceed
f_scrub <- qc1$rule_scrublet_high
f_b_s <- eval_strict(b_core, 3, 5)
f_mye_s <- eval_strict(mye_core, 3, 6)
f_str_s <- eval_strict(str_core, 3, 6)
f_rbc_s <- eval_strict(rbc_core, 2, 5)
f_plt_s <- eval_strict(plt_core, 2, 4)

ix <- match(cells$barcode, adt$barcode)
ok_adt <- !is.na(ix) & (adt$ADT_UMI[ix] >= 50)
f_adt_cd4_15 <- rep(FALSE, nrow(cells))
f_adt_cd4_18 <- rep(FALSE, nrow(cells))
f_adt_b <- rep(FALSE, nrow(cells))
f_adt_mye <- rep(FALSE, nrow(cells))

f_adt_cd4_15[ok_adt] <- (adt[['CLR_CD4.1']][ix[ok_adt]] >= 1.5) & (adt[['CLR_CD8A.1']][ix[ok_adt]] < 1.0)
f_adt_cd4_18[ok_adt] <- (adt[['CLR_CD4.1']][ix[ok_adt]] >= 1.8) & (adt[['CLR_CD8A.1']][ix[ok_adt]] < 0.8)
f_adt_b[ok_adt] <- (adt[['CLR_CD19.1']][ix[ok_adt]] >= 1.2) & (adt[['CLR_MS4A1.1']][ix[ok_adt]] >= 1.2)
f_adt_mye[ok_adt] <- (adt[['CLR_CD14.1']][ix[ok_adt]] >= 1.5) & (adt[['CLR_ITGAM.1']][ix[ok_adt]] >= 1.5)

tot_optA <- f_mt | f_scrub | f_b_s | f_mye_s | f_str_s | f_rbc_s | f_plt_s | f_adt_cd4_15 | f_adt_b | f_adt_mye
tot_optB <- f_mt | f_scrub | f_b_s | f_mye_s | f_str_s | f_rbc_s | f_plt_s | f_adt_cd4_18 | f_adt_b | f_adt_mye

# Also check RNA CD4/CD8A/CD8B on the 642 f_adt_cd4_15 cells!
cd4_rna <- if ('CD4' %in% rownames(cnt)) Matrix::colSums(cnt['CD4', , drop=FALSE] > 0) else rep(0, ncol(cnt))
cd8a_rna <- Matrix::colSums(cnt[intersect(c('CD8A', 'CD8B'), rownames(cnt)), , drop=FALSE] > 0)

res <- list(
  counts = list(
    mt = sum(f_mt),
    scrublet = sum(f_scrub),
    het_rna_B_strict_3g5u = sum(f_b_s),
    het_rna_myeloid_strict_3g6u = sum(f_mye_s),
    het_rna_stromal_strict_3g6u = sum(f_str_s),
    het_rna_rbc_2g5u = sum(f_rbc_s),
    het_rna_plt_2g4u = sum(f_plt_s),
    adt_cd4_1p5_cd8_1p0 = sum(f_adt_cd4_15),
    adt_cd4_1p8_cd8_0p8 = sum(f_adt_cd4_18),
    adt_b_1p2 = sum(f_adt_b),
    adt_mye_1p5 = sum(f_adt_mye),
    total_optA = sum(tot_optA),
    frac_optA = mean(tot_optA),
    total_optB = sum(tot_optB),
    frac_optB = mean(tot_optB)
  ),
  cd4_adt_flagged_rna_check = list(
    n_flagged_1p5 = sum(f_adt_cd4_15),
    pct_CD4_rna_pos_in_flagged = mean(cd4_rna[f_adt_cd4_15] > 0),
    pct_CD4_rna_pos_in_rest = mean(cd4_rna[!f_adt_cd4_15] > 0),
    pct_CD8AB_rna_pos_in_flagged = mean(cd8a_rna[f_adt_cd4_15] > 0),
    pct_CD8AB_rna_pos_in_rest = mean(cd8a_rna[!f_adt_cd4_15] > 0)
  )
)
cat(toJSON(res, auto_unbox = TRUE))
"""
(r / 'tmp_qc_cal.R').write_text(r_script)
p = subprocess.run(['/usr/local/bin/Rscript', 'tmp_qc_cal.R'], cwd=r, capture_output=True, text=True)
(r / 'tmp_qc_cal.R').unlink(missing_ok=True)
if p.returncode != 0:
    raise RuntimeError(p.stderr)
print(p.stdout)
'''

try:
    raw = transport.request('check_qc_calibration03', code, timeout=90)
except RuntimeError:
    d = RUN / 'logs/check_qc_calibration03'
    rc = json.loads((d / '1_receipt.json').read_text())
    err = (d / '1_stderr.log').read_text(errors='replace')
    raw = (d / '1_stdout.log').read_bytes()
    assert rc['exit_code'] in (3221225477, 3221226356) and 'debug1: Exit status 0' in err
    json.loads(raw)

res = json.loads(raw)
(RUN / 'qc_calibration_verification.json').write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding='utf-8')
print(json.dumps(res, indent=2, ensure_ascii=False))
