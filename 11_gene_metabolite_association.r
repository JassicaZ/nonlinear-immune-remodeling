
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

## Global parameters
COR_CUT <- 0.2
P_CUT   <- 0.05
MIN_N   <- 15

## Expression residuals adjusted for sex and source (discovery cohort)
ct_list_path <- '../result/1_preprocess/discovery_cohort_adjusted/'
ct_data_path <- '../result/1_preprocess/discovery_cohort_adjusted/'

save_dir    <- '../result/5_DESWAN_for_metabolites_and_lipids/association/'
file_prefix <- 'metabolite'

dir.create(save_dir, recursive = TRUE, showWarnings = FALSE)

## 1. Input data

sig_gene_df <- read.csv('../result/4_DESWAN_for_gene_expression/sig_genes_in_each_age.csv', row.names = 1)
sig_meta_df <- read.csv('../result/5_DESWAN_for_metabolites_and_lipids/sig_df/metabolite_age6_sig_with_info.csv', row.names = 1)
sig6        <- sig_gene_df[sig_gene_df$age == 'X6', , drop = FALSE]

cli_df <- read.csv('../data/all_sample_cli_info.csv', row.names = 1)

## Sex is the only clinical covariate adjusted here (values: Male / Female)
sex <- factor(cli_df$sex, levels = c('Female', 'Male'))
if (anyNA(sex)) {
  stop('Unrecognized values in sex: ',
       paste(unique(cli_df$sex[is.na(sex)]), collapse = ', '))
}
print(table(sex))

## - 2. Assemble the expression residual matrix -

cts <- sub(
  '.*/(.*)\\.csv$',
  '\\1',
  list.files(ct_list_path, pattern = '\\.csv$', full.names = TRUE)
)

all_df <- data.frame()
gene2ct <- character(0)
ct_gene_list <- list()

for (ct in cts) {

  df <- as.data.frame(fread(paste0(ct_data_path, ct, '.csv')))
  rownames(df) <- paste0(ct, '_', df[[1]])
  df <- df[, -1, drop = FALSE]

  common_cols <- intersect(colnames(df), cli_df$RNA_id)
  df2 <- df[, common_cols, drop = FALSE]

  missing_cols <- setdiff(cli_df$RNA_id, common_cols)

  if (length(missing_cols) > 0) {
    df2[, missing_cols] <- NA
  }

  df2 <- df2[, cli_df$RNA_id, drop = FALSE]

  keep <- intersect(sig6$pair, rownames(df2))
  if (length(keep) == 0) next

  df2 <- df2[keep, , drop = FALSE]

  gene2ct[rownames(df2)] <- ct
  ct_gene_list[[ct]] <- rownames(df2)

  all_df <- rbind(all_df, df2)
}

all_df <- all_df[, cli_df$RNA_id, drop = FALSE]

meta_df <- read.csv('../data/bulk_serum/metabonomics_serum.csv', row.names = 1)
meta_df <- meta_df[sig_meta_df$variable, cli_df$GBI_serum_id]

colnames(meta_df) <- cli_df$RNA_id

M <- log10(meta_df + 1)

genes <- rownames(all_df)
metabolites <- rownames(M)

cat(
  'cell types =', length(unique(gene2ct)),
  '| gene rows =', length(genes),
  '| metabolites =', length(metabolites), '\n'
)

## 3. Adjust for sex

get_residuals <- function(mat, sex, min_n = MIN_N) {

  res <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = ncol(mat),
    dimnames = dimnames(mat)
  )

  for (j in seq_len(nrow(mat))) {

    dat <- data.frame(
      value = as.numeric(mat[j, ]),
      Sex = sex
    )

    valid <- complete.cases(dat)
    if (sum(valid) < min_n) next

    fit <- lm(value ~ Sex, data = dat[valid, , drop = FALSE])

    res[j, valid] <- residuals(fit)
  }

  res
}

## - 4. Adjustment -

## Expression: use the upstream residuals already adjusted for sex and source
gene_res <- as.matrix(all_df)

## Metabolites: adjust for sex only
meta_res <- get_residuals(M, sex = sex)

##  5. Spearman correlation analysis -

df_r_adj <- matrix(
  NA_real_,
  nrow = length(genes),
  ncol = length(metabolites),
  dimnames = list(genes, metabolites)
)

df_p_adj <- df_r_adj
df_n_adj <- df_r_adj

chunk_size <- 500

for (i in seq(1, length(genes), by = chunk_size)) {

  idx <- i:min(i + chunk_size - 1, length(genes))
  chunk_genes <- genes[idx]

  gene_mat <- gene_res[chunk_genes, , drop = FALSE]

  for (g in seq_along(chunk_genes)) {

    gene <- chunk_genes[g]
    x_all <- gene_mat[g, ]

    for (m in seq_along(metabolites)) {

      meta <- metabolites[m]
      y_all <- meta_res[m, ]

      valid <- complete.cases(x_all, y_all)
      n <- sum(valid)

      if (n < MIN_N) next

      x <- x_all[valid]
      y <- y_all[valid]

      if (length(unique(x)) == 1 || length(unique(y)) == 1) next

      test <- cor.test(x, y, method = 'spearman', exact = FALSE)

      df_r_adj[gene, meta] <- unname(test$estimate)
      df_p_adj[gene, meta] <- test$p.value
      df_n_adj[gene, meta] <- n
    }
  }

  message('Finished: ', max(idx), '/', length(genes))
}

## - 6. BH multiple testing (within each cell type) -

df_fdr_adj <- df_p_adj

for (ct in names(ct_gene_list)) {

  g_ct <- ct_gene_list[[ct]]

  pv <- as.vector(df_p_adj[g_ct, , drop = FALSE])
  valid <- !is.na(pv)

  df_fdr_adj[g_ct, ] <- matrix(
    p.adjust(pv[valid], method = 'BH'),
    nrow = length(g_ct),
    ncol = length(metabolites)
  )

  cat(
    '  FDR correction: ', ct,
    ' | tests = ', sum(valid), '\n',
    sep = ''
  )
}

## - 7. Save matrices -

write.csv(
  df_r_adj,
  file.path(save_dir, paste0(file_prefix, '_correlation_r.csv'))
)

write.csv(
  df_p_adj,
  file.path(save_dir, paste0(file_prefix, '_correlation_p.csv'))
)

write.csv(
  df_fdr_adj,
  file.path(save_dir, paste0(file_prefix, '_correlation_FDR.csv'))
)

write.csv(
  df_n_adj,
  file.path(save_dir, paste0(file_prefix, '_correlation_n.csv'))
)

## - 8. Merge into a long table -

df_p_r <- expand.grid(
  gene = genes,
  metabolite = metabolites,
  stringsAsFactors = FALSE
) %>%
  mutate(
    celltype = unname(gene2ct[gene]),
    cor = as.vector(df_r_adj),
    p = as.vector(df_p_adj),
    p_adj = as.vector(df_fdr_adj),
    n = as.vector(df_n_adj)
  ) %>%
  select(celltype, gene, metabolite, cor, p, p_adj, n) %>%
  arrange(celltype, gene, metabolite)

write.csv(
  df_p_r,
  file.path(save_dir, paste0(file_prefix, '_correlation_all.csv')),
  row.names = FALSE
)

## - 9. Significant association subsets -

## (a) p_adj < 0.05
df_p_r_sig_p <- df_p_r %>%
  filter(!is.na(p_adj), p_adj < P_CUT)

write.csv(
  df_p_r_sig_p,
  file.path(
    save_dir,
    paste0(file_prefix, '_correlation_filter_p', P_CUT, '.csv')
  ),
  row.names = FALSE
)

## (b) p_adj < 0.05 and |cor| > 0.2
df_p_r_sig <- df_p_r_sig_p %>%
  filter(abs(cor) > COR_CUT)

write.csv(
  df_p_r_sig,
  file.path(
    save_dir,
    paste0(file_prefix, '_correlation_filter_p', P_CUT,
           '_cor', COR_CUT, '.csv')
  ),
  row.names = FALSE
)

## - 10. Summary -
cat('Total associations   :', nrow(df_p_r), '\n')
cat('p_adj < 0.05         :', nrow(df_p_r_sig_p), '\n')
cat('p_adj < 0.05 & |cor|>', COR_CUT, ': ',
    nrow(df_p_r_sig), '\n', sep = '')

cat('  Positive :', sum(df_p_r_sig$cor > 0), '\n')
cat('  Negative :', sum(df_p_r_sig$cor < 0), '\n')

cat('\nSignificant pairs per cell type (p_adj < 0.05 & |cor| >',
    COR_CUT, '):\n')

print(as.data.frame(table(df_p_r_sig$celltype)))

cat('\nResults saved in:', normalizePath(save_dir), '\n')
