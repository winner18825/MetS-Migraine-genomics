# =============================================================================
# 11 | Latent causal variable (LCV) analysis
# =============================================================================
# Estimates the genetic causality proportion (GCP) between each MetS-related
# trait and Migraine using the LCV model (O'Connor & Price, Nat Genet 2018).
# Positive GCP indicates partial genetic causality from the metabolic trait
# to migraine; negative GCP indicates the reverse direction.
#
# Inputs:
#   - results/ldsc/munged/<TRAIT>.sumstats.gz  (LDSC-munged files: SNP A1 A2 Z)
#   - reference/LCV/LDScores.rds               (SNP, L2 columns)
#   - tools/LCV/R/MomentFunctions.R and RunLCV.R
# =============================================================================

source("config.R")
library(data.table)

MUNGED_DIR <- file.path(RESULTS_DIR, "ldsc", "munged")
LD_FILE    <- file.path(REF_DIR, "LCV", "LDScores.rds")
LCV_DIR    <- "tools/LCV"
RESULT_DIR <- file.path(RESULTS_DIR, "LCV")
dir.create(RESULT_DIR, recursive = TRUE, showWarnings = FALSE)

source(file.path(LCV_DIR, "R", "MomentFunctions.R"))
source(file.path(LCV_DIR, "R", "RunLCV.R"))

## ---- Read and validate LD scores --------------------------------------------
d3 <- readRDS(LD_FILE)
if (!all(c("SNP", "L2") %in% names(d3))) {
  stop("LD score file must contain SNP and L2 columns.")
}
d3 <- unique(as.data.table(d3), by = "SNP")

## ---- Allele harmonisation ---------------------------------------------------
harmonise_lcv <- function(data) {
  data <- as.data.frame(data)
  a1x <- toupper(trimws(as.character(data$A1.x)))
  a2x <- toupper(trimws(as.character(data$A2.x)))
  a1y <- toupper(trimws(as.character(data$A1.y)))
  a2y <- toupper(trimws(as.character(data$A2.y)))
  same <- a1x == a1y & a2x == a2y
  swap <- a1x == a2y & a2x == a1y
  palindromic <- (a1x == "A" & a2x == "T") | (a1x == "T" & a2x == "A") |
    (a1x == "C" & a2x == "G") | (a1x == "G" & a2x == "C")
  valid <- !is.na(same) & !is.na(swap) & nzchar(a1y) & nzchar(a2y) &
    (same | swap) & !palindromic
  data <- data[valid, , drop = FALSE]
  swap <- swap[valid]
  data$Z.y[swap] <- -data$Z.y[swap]
  data
}

## ---- Run LCV for every MetS-related trait vs Migraine ------------------------
lcv_results <- list()

for (sd in MT_TRAITS) {
  for (mi in MI_TRAIT) {
    message("\nStarting LCV analysis: ", sd, " vs ", mi)

    tryCatch({
      d1 <- data.table::fread(file.path(MUNGED_DIR, paste0(sd, ".sumstats.gz")))
      d2 <- data.table::fread(file.path(MUNGED_DIR, paste0(mi, ".sumstats.gz")))

      if (!all(c("SNP", "A1", "A2", "Z") %in% names(d1))) {
        stop(sd, " GWAS is missing SNP, A1, A2 or Z columns.")
      }
      if (!all(c("SNP", "A1", "A2", "Z") %in% names(d2))) {
        stop(mi, " GWAS is missing SNP, A1, A2 or Z columns.")
      }

      d1 <- unique(d1, by = "SNP")
      d2 <- unique(d2, by = "SNP")

      data <- merge(d3, d1, by = "SNP")
      data <- merge(data, d2, by = "SNP", suffixes = c(".x", ".y"))
      if (nrow(data) == 0) stop("No SNPs shared between the three inputs.")

      data <- harmonise_lcv(data)
      data <- as.data.table(data)
      data <- data[is.finite(L2) & L2 > 0 & is.finite(Z.x) & is.finite(Z.y)]
      if (nrow(data) == 0) stop("No usable SNPs after allele harmonisation.")

      if (all(c("CHR", "BP") %in% names(data))) setorderv(data, c("CHR", "BP"))
      message("SNPs used for LCV: ", nrow(data))

      lcv <- RunLCV(data$L2, data$Z.x, data$Z.y)
      p_value <- as.numeric(lcv$pval.gcpzero.2tailed)

      result <- data.table(
        MetS = sd, Migraine = mi, N_SNP = nrow(data),
        GCP = as.numeric(lcv$gcp.pm), GCP_SE = as.numeric(lcv$gcp.pse),
        P_value = p_value,
        log10_P = log10(pmax(p_value, .Machine$double.xmin)),
        Rho = as.numeric(lcv$rho.est), Rho_SE = as.numeric(lcv$rho.err)
      )

      data.table::fwrite(result,
                         file.path(RESULT_DIR, paste0("LCV_", sd, "_", mi, ".csv")))

      key <- paste(sd, mi, sep = "__")
      lcv_results[[key]] <- result

      lcv_all <- data.table::rbindlist(lcv_results, use.names = TRUE, fill = TRUE)
      data.table::fwrite(lcv_all, file.path(RESULT_DIR, "LCV_all_results.csv"))

      message(sprintf("GCP = %.3f (%.3f), P = %.3e, Rho = %.3f (%.3f)",
                      result$GCP, result$GCP_SE, result$P_value,
                      result$Rho, result$Rho_SE))
      message(sd, " vs ", mi, " completed.")

    }, error = function(e) {
      message(sd, " vs ", mi, " failed: ", conditionMessage(e))
    })
  }
}

## ---- Write final summary ----------------------------------------------------
if (length(lcv_results) > 0) {
  lcv_all <- data.table::rbindlist(lcv_results, use.names = TRUE, fill = TRUE)
  data.table::fwrite(lcv_all, file.path(RESULT_DIR, "LCV_results.csv"))
  message("\nAll LCV analyses complete.")
  print(lcv_all)
} else {
  message("\nNo LCV analysis completed successfully; check the inputs.")
}

message("\nResults directory: ", RESULT_DIR)
