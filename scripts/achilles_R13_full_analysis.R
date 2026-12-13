# ==============================================================================
#  ACHILLES TENDINOPATHY MR — FULL ANALYSIS ON FINNGEN R13 (primary analysis)
#  Exposures: BMI (ieu-a-2), CRP (ebi-a-GCST90029070), GlycA (met-d-GlycA)
#  Outcome:  FinnGen R13 M13_ACHILLESTEND (local file, 4,516 cases post-QC)
#  Instruments/orientation: reused from saved objects (exp_*.rds, mvmr_input.rds)
#  Run from the repository root. Harmonized objects are written to data/,
#  estimates and console logs to results/, all with an _r13 suffix.
# ==============================================================================
options(timeout = 3600)
library(data.table); library(TwoSampleMR); library(MVMR); library(MRPRESSO)

data_dir <- "data"
res_dir  <- "results"
## Full FinnGen R13 summary statistics for M13_ACHILLESTEND, downloaded from FinnGen
## (https://www.finngen.fi/en/access_results). Set this to the local path of that file.
dest     <- "summary_stats_finngen_R13_M13_ACHILLESTEND.gz"

## ---------- 1. Outcome: subset R13 to instrument SNPs ----------
fg <- fread(dest)
setnames(fg, "#chrom", "chrom", skip_absent = TRUE)
exp_bmi   <- readRDS(file.path(data_dir, "exp_bmi.rds"))
exp_crp   <- readRDS(file.path(data_dir, "exp_crp.rds"))
exp_glyca <- readRDS(file.path(data_dir, "exp_glyca.rds"))
all_snps  <- unique(c(exp_bmi$SNP, exp_crp$SNP, exp_glyca$SNP))
fg_sub <- fg[rsids %chin% all_snps]
cat("R13 coverage:", nrow(fg_sub), "of", length(all_snps), "candidate instrument SNPs\n")
fwrite(fg_sub, file.path(data_dir, "fg_r13_subset.csv"))
rm(fg); gc()

out <- read_outcome_data(file.path(data_dir, "fg_r13_subset.csv"), sep = ",",
         snp_col = "rsids", beta_col = "beta", se_col = "sebeta",
         effect_allele_col = "alt", other_allele_col = "ref",
         eaf_col = "af_alt", pval_col = "pval")
## Exclude multiallelic sites: rsIDs with multiple records in the outcome data
## are removed before harmonization (allele matching across duplicated records
## is ambiguous). In R13 this affects a single variant, rs1561748 (G/A and G/C
## records at 8:19875733), which fails allele harmonization in any case; the
## exclusion therefore does not alter any estimate.
dup_rsid <- out$SNP[duplicated(out$SNP)]
out <- out[!(out$SNP %in% dup_rsid), ]
out$outcome <- "Achilles tendinopathy || FinnGen R13"

## ---------- 2. Univariable MR x3: full panel ----------
sink(file.path(res_dir, "r13_univariable_full.txt"), split = TRUE)
for (nm in c("bmi", "crp", "glyca")) {
  ex  <- get(paste0("exp_", nm))
  dat <- harmonise_data(ex, out)
  saveRDS(dat, file.path(data_dir, paste0("dat_", nm, "_r13.rds")))
  cat("\n\n################", toupper(nm), ": n harmonised =", sum(dat$mr_keep), "################\n")

  res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                                 "mr_weighted_median", "mr_weighted_mode"))
  res_or <- generate_odds_ratios(res)
  print(res_or)
  fwrite(res_or, file.path(res_dir, paste0("res_", nm, "_r13.csv")))

  cat("\n-- Heterogeneity (Cochran Q):\n");  print(mr_heterogeneity(dat))
  cat("\n-- Egger intercept:\n");            print(mr_pleiotropy_test(dat))
  cat("\n-- Steiger directionality:\n")
  dat$samplesize.outcome <- 4516 + 347768   # FinnGen R13 manifest: 4,516 cases / 347,768 controls
  dat$samplesize.exposure <- c(bmi = 339224, crp = 575531, glyca = 115078)[[nm]]
  print(directionality_test(dat))
  cat("\n-- Leave-one-out range (IVW b):\n")
  loo <- mr_leaveoneout(dat)
  cat("   min b =", round(min(loo$b[loo$SNP != "All"]), 4),
      " max b =", round(max(loo$b[loo$SNP != "All"]), 4), "\n")
  fwrite(loo, file.path(res_dir, paste0("loo_", nm, "_r13.csv")))

  cat("\n-- MR-PRESSO (this is the slow step):\n")
  set.seed(42)
  pr <- mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                  SdOutcome = "se.outcome", SdExposure = "se.exposure",
                  OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                  data = dat[dat$mr_keep, ], NbDistribution = 3000, SignifThreshold = 0.05)
  print(pr$`Main MR results`)
  cat("   Global test P:", pr$`MR-PRESSO results`$`Global Test`$Pvalue, "\n")
  outl <- pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
  cat("   Outliers:", if (is.null(outl)) "none" else paste(outl, collapse = ","), "\n")
}
sink()

## ---------- 3. MVMR: 3-exposure and both 2-exposure models ----------
sink(file.path(res_dir, "r13_mvmr_full.txt"), split = TRUE)
mv <- readRDS(file.path(data_dir, "mvmr_input.rds"))     # X1=CRP, X2=BMI, X3=GlycA
dat_crp_o   <- readRDS(file.path(data_dir, "dat_crp.rds"))
dat_bmi_o   <- readRDS(file.path(data_dir, "dat_bmi.rds"))
dat_glyca_o <- readRDS(file.path(data_dir, "dat_glyca.rds"))
alle <- rbind(dat_crp_o[,  c("SNP","effect_allele.exposure","other_allele.exposure")],
              dat_bmi_o[,  c("SNP","effect_allele.exposure","other_allele.exposure")],
              dat_glyca_o[,c("SNP","effect_allele.exposure","other_allele.exposure")])
alle <- alle[!duplicated(alle$SNP), ]
exp_ref <- merge(data.frame(SNP = mv$SNP), alle, by = "SNP")
exp_ref$beta.exposure <- 0.1; exp_ref$se.exposure <- 0.01
exp_ref$pval.exposure <- 1e-8; exp_ref$id.exposure <- "ref"; exp_ref$exposure <- "ref"
exp_ref$eaf.exposure <- NA_real_
dat_ref <- harmonise_data(exp_ref, out)
dat_ref <- dat_ref[dat_ref$mr_keep, c("SNP","beta.outcome","se.outcome")]
m <- merge(mv, dat_ref, by = "SNP")
cat("MVMR matrix: matched", nrow(m), "of 202 SNPs | cor(R5 YG, R13 YG) =",
    round(cor(m$betaYG, m$beta.outcome), 3), "\n")
saveRDS(m, file.path(data_dir, "mvmr_input_r13.rds"))

run_mvmr <- function(dd, xs, label) {
  cat("\n=====", label, "(", nrow(dd), "SNPs ) =====\n")
  Fm <- format_mvmr(BXGs = dd[, paste0("betaX", xs)], BYG = dd$beta.outcome,
                    seBXGs = dd[, paste0("sebetaX", xs)], seBYG = dd$se.outcome, RSID = dd$SNP)
  fit <- ivw_mvmr(Fm); print(fit)
  cat("ORs:\n")
  print(round(exp(cbind(OR = fit[,"Estimate"],
                        lo = fit[,"Estimate"] - 1.96*fit[,"Std. Error"],
                        hi = fit[,"Estimate"] + 1.96*fit[,"Std. Error"])), 3))
  cat("Conditional F (zero covariance):\n"); print(strength_mvmr(Fm, gencov = 0))
  cat("Modified Cochran Q:\n");              print(pleiotropy_mvmr(Fm, gencov = 0))
  invisible(fit)
}
f3 <- run_mvmr(m, 1:3, "Three-exposure MVMR (X1=CRP, X2=BMI, X3=GlycA)")
u2c <- m[m$SNP %in% c(exp_bmi$SNP, exp_crp$SNP), ]
f2c <- run_mvmr(u2c, 1:2, "Two-exposure MVMR (X1=CRP, X2=BMI)")
u2g <- m[m$SNP %in% c(exp_bmi$SNP, exp_glyca$SNP), ]
f2g <- run_mvmr(u2g, 2:3, "Two-exposure MVMR (X2=BMI, X3=GlycA)")

## ---------- 4. Mediation (Step 1 unchanged: BMI -> CRP, no outcome involved) ----------
b1 <- 0.2974; se1 <- 0.02243
b2 <- f2c[1, "Estimate"]; se2 <- f2c[1, "Std. Error"]
b_ind <- b1*b2; se_ind <- sqrt(b1^2*se2^2 + b2^2*se1^2)
dat_b <- readRDS(file.path(data_dir, "dat_bmi_r13.rds"))
tot <- mr(dat_b, method_list = "mr_ivw"); b_tot <- tot$b; se_tot <- tot$se
prop <- b_ind/b_tot
se_prop <- abs(prop)*sqrt((se_ind/b_ind)^2 + (se_tot/b_tot)^2)
cat("\n===== MEDIATION (R13) =====\n")
cat("Step2 CRP conditional beta:", round(b2,4), "SE", round(se2,4), "\n")
cat("Indirect OR:", round(exp(b_ind),3), "(", round(exp(b_ind-1.96*se_ind),3), "-",
    round(exp(b_ind+1.96*se_ind),3), ")\n")
cat("Total BMI beta (R13):", round(b_tot,4), "\n")
cat("Proportion mediated:", round(100*prop,1), "% (", round(100*(prop-1.96*se_prop),1),
    "% -", round(100*(prop+1.96*se_prop),1), "% )\n")

## ---------- 5. IL6R cis-check update (for response letter) ----------
dat_c <- readRDS(file.path(data_dir, "dat_crp_r13.rds"))
cis <- subset(dat_c, SNP %in% c("rs12730935", "rs34065906") & mr_keep)
cat("\n===== IL6R cis-check (R13):", nrow(cis), "SNPs =====\n")
print(generate_odds_ratios(mr(cis, method_list = c("mr_ivw"))))
sink()
cat("\nDONE. Written to data/: dat_*_r13.rds, mvmr_input_r13.rds, fg_r13_subset.csv.\n",
    "Written to results/: res_*_r13.csv, loo_*_r13.csv, r13_univariable_full.txt, r13_mvmr_full.txt\n")
