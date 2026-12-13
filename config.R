# =============================================================================
# config.R  --  central configuration
# =============================================================================
# Edit the paths and parameters below ONCE to match your environment.
# Every analysis script begins with  source("config.R")  and inherits them.
# Run all scripts with the repository root as the working directory.
# =============================================================================

## ---- Project directories ----------------------------------------------------
PROJECT_DIR <- getwd()            # repository root (used by the LAVA script)
DATA_DIR    <- "data/gwas"        # GWAS summary statistics (NOT redistributed)
REF_DIR     <- "reference"        # LD panels, eQTL BESD files, annotations, etc.
RESULTS_DIR <- "results"          # all analysis output is written here

## ---- GWAS summary-statistic file convention ---------------------------------
# All GWAS-based steps read <TRAIT>.txt; expected columns are listed in COL.
#   <TRAIT>.txt    LDSC, LAVA, HDL, CPASSOC, PLACO and colocalization
#   ma/<TRAIT>.ma  SMR (.ma format: SNP A1 A2 freq b se p n)
# Summary statistics are not redistributed; download them from Table S1.

## ---- Trait definitions ------------------------------------------------------
MT_TRAITS <- c("FBG", "HDL-C", "Hypertension", "TG", "WC")
MI_TRAIT  <- c("Migraine")

## ---- Expected GWAS column names ---------------------------------------------
COL <- list(
  SNP = "SNP", CHR = "chr", BP = "pos",
  EA  = "effect_allele", OA = "other_allele",
  EAF = "eaf", BETA = "beta", SE = "se", P = "pval",
  N = "N", Z = "Z"
)

## ---- Reference-data directories ---------------------------------------------
G1000_DIR   <- file.path(REF_DIR, "g1000")             # LAVA (bed/bim/fam + locfile)
HDL_LD_PATH <- file.path(REF_DIR, "HDL", "UKB_imputed_SVD_eigen99_extraction")
EQTL_DIR    <- file.path(REF_DIR, "eQTL_besd_V8")      # SMR (GTEx v8 BESD files)
LD_BFILE    <- file.path(REF_DIR, "1000G_EUR", "EUR")  # SMR PLINK bfile

## ---- External command-line tools --------------------------------------------
# LDSC  -- https://github.com/bulik/ldsc  (Python 2.7 command-line tool)
LDSC_DIR <- "tools/ldsc"        # folder containing ldsc.py / munge_sumstats.py
LDSC_PY  <- "python2"           # interpreter used to run LDSC

# SMR   -- https://yanglab.westlake.edu.cn/software/smr/
SMR_BIN  <- "tools/smr/smr"     # path to the SMR executable

# PLINK 1.9 -- https://www.cog-genomics.org/plink/
PLINK_BIN <- "tools/plink"      # PLINK folder; script 04 appends the OS-specific name

# LCV -- https://github.com/lukejoconnor/LCV
LCV_DIR <- "tools/LCV"          # folder containing R/MomentFunctions.R and R/RunLCV.R

## ---- Create the results directory if missing --------------------------------
if (!dir.exists(RESULTS_DIR)) dir.create(RESULTS_DIR, recursive = TRUE)