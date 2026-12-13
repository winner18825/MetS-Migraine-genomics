# Component-specific genetic overlap between metabolic syndrome-related traits and migraine

Analysis code for the study **"Component-specific genetic overlap between
metabolic syndrome-related traits and migraine: an integrative genomic
and transcriptomic dissection."**

This repository contains the scripts needed to reproduce the cross-trait
analyses reported in the paper, from publicly available GWAS summary
statistics.

---

## Overview

We compared migraine with each of five metabolic syndrome (MetS)-related
traits — fasting blood glucose (FBG), HDL cholesterol (HDL-C), hypertension,
triglycerides (TG), and waist circumference (WC) — under one analytical
framework, from genome-wide and local genetic correlation to colocalization,
gene mapping, transcriptomic integration, and latent causal variable (LCV)
analysis. All traits were analysed against the same migraine phenotype.

---

## Analysis pipeline

Each numbered script corresponds to one step and writes its output to
`results/`.

| Step | Script | Method | Tool used |
|------|--------|--------|-----------|
| 1 | `01_genetic_correlation_LDSC.R` | Genome-wide genetic correlation | LDSC |
| 2 | `02_genetic_correlation_HDL.R` | Genome-wide genetic correlation | HDL |
| 3 | `03_local genetic correlation_LAVA.R` | Local genetic correlation | LAVA |
| 4 | `04_cross_trait_CPASSOC.R` | Cross-trait pleiotropy (SHet) | CPASSOC |
| 5 | `05_cross_trait_PLACO.R` | Cross-trait pleiotropy | PLACO |
| 6 | `06_CPASSOC_PLACO_merge.R` | Intersection of pleiotropic SNPs | — |
| 7 | `07_colocalization.R` | Bayesian colocalization | coloc |
| 8 | `08_position_map_FUMA.R` | Positional gene mapping | GENCODE v19 (FUMA-style SNP2GENE) |
| 9 | `09_SMR_HEIDI.R` | Gene-level pleiotropy | SMR + HEIDI |
| 10 | `10_FUMA_SMR_merge.R` | FUMA–SMR convergent genes | — |
| 11 | `11_LCV.R` | Latent causal variable analysis | LCV |

Helper files:

- `config.R` — central paths, trait definitions, and column names.
- `CPASSOC_FunctionSet.R` — CPASSOC helper functions.
- `PLACO_v0.2.0.R` — PLACO implementation distributed with this repository.

Figure scripts (run after the analysis steps):

- `Figure_LAVA.R` — genome-wide local genetic correlation plot.
- `Figure_FUMA.R` — candidate pleiotropic genes by SNP count.
- `Figure_SMR_network.R` — trait–gene–tissue regulatory network.

---

## Reproducibility note

All analyses use publicly available R packages or open-source implementations
of the corresponding methods. The positional gene mapping in step 8 reimplements
the FUMA SNP2GENE proximity rules in R using GENCODE v19 (GRCh37/hg19) and
downloads the annotation automatically on first use.

The CPASSOC helper functions (`CPASSOC_FunctionSet.R`) and PLACO
(`PLACO_v0.2.0.R`) are provided in this repository. The LCV R functions
(`MomentFunctions.R` and `RunLCV.R`) must be downloaded separately from the
official LCV repository and placed under `tools/LCV/R/` (see `11_LCV.R`).

Users should verify the exact function argument names against the versions they
install and confirm that results are consistent before publication.

---

## Software requirements

**R (>= 4.1)** with packages:

```r
install.packages(c("data.table", "coloc", "LAVA", "parallel",
                   "ggplot2", "dplyr", "patchwork", "scales"))
remotes::install_github("zhenin/HDL/HDL")
```

**External command-line tools** (install once, then set the paths in
`config.R`):

| Tool | Purpose | Source |
|------|---------|--------|
| LDSC | Genetic correlation | https://github.com/bulik/ldsc |
| SMR | Gene-level pleiotropy | https://yanglab.westlake.edu.cn/software/smr/ |
| PLINK 1.9 | LD operations | https://www.cog-genomics.org/plink/ |
| LCV | Latent causal variable | https://github.com/lukejoconnor/LCV |

---

## Input data

GWAS summary statistics are **not redistributed** in this repository. Their
sources and access details are listed in **Supplementary Table S1** of the
paper.

Place the harmonised files under `data/gwas/` using these naming conventions:

- `data/gwas/<TRAIT>.txt` — used by LDSC, LAVA, CPASSOC, and colocalization.
  Expected columns: `SNP, chr, pos, effect_allele, other_allele, eaf, beta,
  se, pval, N, Z` (rename via the `COL` list in `config.R` if yours differ).
- `data/gwas/<TRAIT>_MTAG.txt` — used by HDL and PLACO; must include a
  Z-score column.
- `data/gwas/ma/<TRAIT>.ma` — used by SMR (SMR `.ma` format:
  `SNP A1 A2 freq b se p n`).

Trait names (`<TRAIT>`) are defined in `config.R`:

```r
MT_TRAITS <- c("FBG", "HDL-C", "Hypertension", "TG", "WC")
MI_TRAIT  <- c("Migraine")
```

Hypertension and Migraine are case–control phenotypes; the other four traits
are quantitative.

Reference files go under `reference/`:

- `reference/ldsc/w_hm3.snplist` and `reference/ldsc/eur_w_ld_chr/`
- `reference/g1000/` (1000 Genomes EUR `.bed/.bim/.fam` plus the LAVA locus file)
- `reference/eQTL_besd_V8/` (GTEx v8 cis-eQTL BESD files)
- `reference/1000G_EUR/EUR` (PLINK bfile for SMR)
- `reference/LCV/LDScores.rds`

See `config.R` and the individual script headers for the expected layout.

---

## How to run

1. Clone the repository and open it as your R working directory.
2. Edit `config.R` — set the data, reference, and tool paths for your machine.
3. Download the external tools and the LCV R functions.
4. Run the analysis scripts in order:

   ```r
   source("01_genetic_correlation_LDSC.R")
   source("02_genetic_correlation_HDL.R")
   source("03_local genetic correlation_LAVA.R")
   source("04_cross_trait_CPASSOC.R")
   source("05_cross_trait_PLACO.R")
   source("06_CPASSOC_PLACO_merge.R")
   source("07_colocalization.R")
   source("08_position_map_FUMA.R")
   source("09_SMR_HEIDI.R")
   source("10_FUMA_SMR_merge.R")
   source("11_LCV.R")
   ```

5. Generate the figures:

   ```r
   source("Figure_LAVA.R")
   source("Figure_FUMA.R")
   source("Figure_SMR_network.R")
   ```

All output is written to `results/`.

---

## Method references

- **LDSC** — Bulik-Sullivan et al. *Nat Genet* 2015.
- **HDL** — Ning, Pawitan & Shen. *Nat Genet* 2020.
- **LAVA** — Werme J et al. *Nat Genet* 2022.
- **CPASSOC** — Zhu X et al. *Am J Hum Genet* 2015.
- **PLACO** — Ray & Chatterjee. *PLoS Genet* 2020.
- **coloc** — Giambartolomei et al. *PLoS Genet* 2014.
- **FUMA** — Watanabe K et al. *Nat Commun* 2017.
- **SMR / HEIDI** — Zhu Z et al. *Nat Genet* 2016.
- **LCV** — O'Connor & Price. *Nat Genet* 2018.

## Citation

If you use this code, please cite the associated paper (citation to be added
upon publication).

## License

Released under the MIT License.
