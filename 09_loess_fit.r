library(stats)
library(dplyr)
library(tidyr)
library(data.table)
library(RColorBrewer)
library(ggplot2)


args <- commandArgs(trailingOnly = TRUE)
ct <- args[1]

# Define a function to select the optimal span for LOESS using cross-validation
cv_loess_fast <- function(x, y, spans = seq(0.2, 0.6, 0.1), k = 5) {
  n <- length(y)
  folds <- sample(rep(1:k, length.out = n))  # Create k-folds for cross-validation
  
  # Compute RMSE for each span
  cv_rmse <- sapply(spans, function(span) {
    errs <- numeric(k)
    for (i in 1:k) {
      test_idx <- which(folds == i)
      fit <- loess(y ~ x, data = data.frame(x, y), subset = setdiff(1:n, test_idx), span = span)
      pred <- predict(fit, newdata = data.frame(x = x[test_idx]))
      errs[i] <- mean((y[test_idx] - pred)^2, na.rm = TRUE)
    }
    sqrt(mean(errs))  # Return RMSE for the current span
  })
  
  # Select the span with the minimum RMSE
  best_span <- spans[which.min(cv_rmse)]
  return(best_span)
}

# Read input data
df <- read.csv(paste0("../result/1_preprocess/discovery_cohort_adjusted/", ct, ".csv"), row.names = 1)
mat <- as.matrix(df)

cli <- read.csv('../data/discovery_sample_cli_info.csv', row.names = 1)
cli <- cli[colnames(mat), ]

# Initialize variables
gene_n <- dim(mat)[1]
all_df <- data.frame()

# Perform LOESS fitting for each gene
for (i in 1:gene_n) {
  y <- mat[i, ]
  x <- cli$age
  
  span <- cv_loess_fast(x, y, spans = seq(0.2, 1, 0.1), k = 5)
  
  # Fit LOESS model and predict values
  fit <- loess(y ~ x, span = span)
  pred <- predict(fit, newdata = data.frame(x = seq(min(x), max(x), length.out = 100)))
  
  pred_df <- t(data.frame(pred))
  rownames(pred_df) <- rownames(mat)[i]
  all_df <- rbind(all_df, pred_df)
  
  print(paste0('Calculating ', i, ' of ', gene_n))
}

# Save the results
output_path <- paste0("../result/3_trajectory/loess/", ct, ".csv")
write.csv(all_df, output_path)

print('LOESS fitting completed.')


all_mean_df <- data.frame()
for (ct in cts) {
if (file.exists(paste0("../result/3_trajectory/loess/",ct,".csv"))){
df = data.frame(fread(paste0("../result/3_trajectory/loess/",ct,".csv")))
colnames(df)[1] <- 'gene'
df <- df[,-1]
mat <- as.matrix(t(scale(t(df))))
mean_df <- t(colMeans(mat, na.rm = TRUE))
rownames(mean_df) <- ct  
all_mean_df= rbind(all_mean_df,mean_df)} } 

colnames(all_mean_df)<- 1:100

pred_df <- all_mean_df %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell_type") %>%
  pivot_longer(
    cols = -cell_type,
    names_to = "Age",
    values_to = "pred"
  )

pred_df$Age <- as.numeric(pred_df$Age)

ct_order <- c(
  "memory_B_IGHMlo",
  "gdT_GZMKhi",
  "atypical_B",
  "CD8+_T_GZMKhi",
  "CD8+_T_GZMBhi",
  "CD56+_NK",
  "CD4+_T_cyt",
  "CD16+_NK",
  "ILC",
  "CD4+_T_naive",
  "Treg",
  "CD4+_T_cm",
  "CD16+_Monocyte",
  "cDC2",
  "CD4+_T_em",
  "CD14+_Monocyte",
  "gdT_GZMBhi",
  "cDC1",
  "CD8+_T_naive",
  "MAIT",
  "Plasma_Cell",
  "DC_SIGLEC6hi",
  "pDC",
  "naive_B",
  "memory_B_IGHMhi",
  "dnT"
)

pred_df$cell_type <- factor(pred_df$cell_type, levels = rev(ct_order))

ggplot(pred_df, aes(x = Age, y = cell_type, fill = z)) +
  geom_tile(height = 0.9) +
  scale_fill_gradientn(
    colours = rev(colorRampPalette(brewer.pal(11, "Spectral"))(256)),
    limits = c(-2, 2),
    oob = scales::squish,
    name = "z-score"
  ) +
  labs(x = "Age (years)", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank())

