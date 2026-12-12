#!/usr/bin/env Rscript
# Usage: Rscript gam_age.r <cell_type>
# For a single cell type: m0 (~1) vs spline s(age) tests the age effect;
# m1 (linear age) vs spline tests nonlinearity

suppressPackageStartupMessages({
  library(mgcv)
})

args <- commandArgs(trailingOnly = TRUE)
ct <- args[1]
cat("cell type:", ct, "\n")

in_dir  <- "../result/1_preprocess/discovery_cohort_adjusted/"
out_dir <- "../result/2_age_associated_genes/gam_age/"
sum_dir <- "../result/2_age_associated_genes/gam_age/summary/"
dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Expression matrix
df  <- read.csv(file.path(in_dir, paste0(ct, ".csv")), row.names = 1, check.names = FALSE)
mat <- as.matrix(df)
storage.mode(mat) <- "numeric"

# 2. Clinical info, align sample order
cli <- read.csv("../data/discovery_sample_cli_info.csv", row.names = 1)
common_samples <- intersect(colnames(mat), rownames(cli))
mat <- mat[, common_samples, drop = FALSE]
cli <- cli[common_samples, , drop = FALSE]
stopifnot(identical(colnames(mat), rownames(cli)))

age_c <- cli$age - mean(cli$age, na.rm = TRUE)

# 3. Per-gene model comparison
test_gene <- function(y, age_c) {
  valid <- is.finite(y) & is.finite(age_c)
  dat <- data.frame(expression = y[valid], age_c = age_c[valid])

  m0 <- gam(expression ~ 1, data = dat, method = "ML")
  m1 <- gam(expression ~ age_c, data = dat, method = "ML")
  m2 <- gam(expression ~ s(age_c, k = 10), data = dat, method = "ML")

  c(
    p_age       = anova(m0, m2)$`Pr(>F)`[2],
    p_nonlinear = anova(m1, m2)$`Pr(>F)`[2]
  )
}

start_time <- Sys.time()
res <- t(vapply(
  seq_len(nrow(mat)),
  function(i) test_gene(mat[i, ], age_c),
  FUN.VALUE = c(p_age = 0, p_nonlinear = 0)
))
res <- as.data.frame(res)
rownames(res) <- rownames(mat)

# 4. Multiple-testing correction and classification
res$FDR_age              <- p.adjust(res$p_age, method = "BH")
res$FDR_nonlinear        <- p.adjust(res$p_nonlinear, method = "BH")
res$age_effect           <- res$FDR_age < 0.05
res$nonlinear_effect     <- res$FDR_nonlinear < 0.05
res$nonlinear_among_age  <- res$age_effect & res$nonlinear_effect

write.csv(res, file.path(out_dir, paste0(ct, ".csv")))

# 5. Summary row for this cell type (write one file per cell type, merge later
#    to avoid concurrent writes to the same file)
n_all <- sum(!is.na(res$p_age))
n_age <- sum(res$age_effect, na.rm = TRUE)
n_nl  <- sum(res$nonlinear_among_age, na.rm = TRUE)

summary_row <- data.frame(
  cell_type                = ct,
  n_genes                  = n_all,
  age_effect               = n_age,
  nonlinear_among_age      = n_nl,
  age_minus_nonlinear      = n_age - n_nl,
  prop_age_effect          = round(n_age / n_all, 4),
  prop_nonlinear_among_age = round(n_nl / n_all, 4)
)
write.csv(summary_row, file.path(sum_dir, paste0(ct, ".csv")), row.names = FALSE)

cat(
  "genes:", n_all,
  "| age effect:", n_age,
  "| nonlinear among age:", n_nl,
  "| diff:", n_age - n_nl,
  "| elapsed:", round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 2), "min\n"
)
