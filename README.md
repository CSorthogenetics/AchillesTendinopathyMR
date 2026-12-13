# Genetically Predicted Systemic Inflammation, BMI, and Achilles Tendinopathy — Analysis Deposit

Code and data to reproduce all analyses in *Genetically Predicted Systemic Inflammation, Body Mass Index, and Risk of Achilles Tendinopathy: A Multivariable Mendelian Randomization Study* (Orthopaedic Journal of Sports Medicine).

## Data sources

| Role | Trait | Source |
|---|---|---|
| Exposure | Body mass index | IEU OpenGWAS `ieu-a-2` (GIANT; Locke et al. 2015; n = 339,224) |
| Exposure | C-reactive protein | IEU OpenGWAS `ebi-a-GCST90029070` (n = 575,531) |
| Exposure | Glycoprotein acetyls | IEU OpenGWAS `met-d-GlycA` (UK Biobank Nightingale NMR; n = 115,078) |
| Outcome | Achilles tendinopathy | FinnGen data freeze R13, endpoint `M13_ACHILLESTEND` — 4,516 cases / 347,768 controls (public release June 2, 2026), summary statistics downloaded directly from FinnGen |

## Contents

- `scripts/achilles_R13_full_analysis.R` — the complete analysis pipeline: univariable IVW (multiplicative random effects) with MR-Egger, weighted median, weighted mode, MR-PRESSO, Steiger filtering, and leave-one-out; multivariable MR (three-exposure and two-exposure models) with conditional F-statistics and modified Cochran Q; and two-step mediation (product of coefficients, delta-method SE).
- `scripts/make_figures_r13.py` — generates the manuscript figures from `results/` (MVMR P values are taken from the R output rather than recomputed).
- `data/exp_*.rds` — exposure instrument sets after LD clumping (r² < 0.001, 10,000 kb).
- `data/fg_r13_subset.csv` — FinnGen R13 outcome summary statistics subset to the instrument SNPs.
- Multiallelic sites (rsIDs with more than one record in the outcome data) are excluded before harmonization; in R13 this affects only rs1561748, which fails allele harmonization in any case, so no estimate is altered.
- `data/dat_{bmi,crp,glyca}.rds`, `data/mvmr_input.rds` — harmonized objects from an earlier FinnGen build; the script uses these only for allele orientation and the exposure-side MVMR matrix, and re-harmonizes all outcome effects against R13.
- `data/dat_*_r13.rds`, `data/mvmr_input_r13.rds` — the R13-harmonized objects written by the script, included so results can be verified without re-running harmonization.
- `data/snp_annotation.csv` — SNP annotation underlying Supplementary Table S1.
- `results/` — the outputs reported in the manuscript: `res_*_r13.csv` (univariable estimates), `loo_*_r13.csv` (leave-one-out), `mvmr_results_r13.csv` (the MVMR estimates tabulated from the console log `r13_mvmr_full.txt`), and complete console logs (`r13_univariable_full.txt`, `r13_mvmr_full.txt`).
- `session_info.txt` — R session information from the analysis run.

## Reproducing the analysis

1. R (≥ 4.2) with `TwoSampleMR` 0.7.3, `MVMR` 0.4.2, `MRPRESSO`, and `ieugwasr`. The shipped `exp_*.rds` objects allow the pipeline to run without an OpenGWAS token; re-extracting instruments from OpenGWAS requires a free token.
2. Download the FinnGen R13 summary statistics for `M13_ACHILLESTEND` from https://www.finngen.fi/en/access_results and set `dest` at the top of `scripts/achilles_R13_full_analysis.R` to its location. The script starts by subsetting that file to the instrument SNPs; the resulting subset is included as `data/fg_r13_subset.csv`.
3. From the repository root:

```
Rscript scripts/achilles_R13_full_analysis.R
python3 scripts/make_figures_r13.py
```

## Acknowledgment

We want to acknowledge the participants and investigators of the FinnGen study.
