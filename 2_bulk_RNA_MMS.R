# load libraries

library(dplyr)
library(ggplot2)
library(ggrepel)
library(tidyverse)
library(ggpubr)
library(patchwork)
library(grid)
library(data.table)

# load data and annotation files

expr_mat <- readRDS("~/Projects/DDHM/data/processed/RNA_bulk_MMS.rds")
ddhm_vals <- readRDS("~/Projects/DDHM/data/processed/DDHM_vals_MMS.rds")

ery_mk_genes <- c(
  "TC2N", "ARHGAP6", "TNIK", "TAL1", "SLC14A1",
  "XK", "PPBP", "GP1BA", "PARVB", "C2orf88",
  "THBS1", "KALRN", "ITGB3", "RAB27B"
  )
ery_mk_genes_mat <- intersect(ery_mk_genes, rownames(expr_mat))

sig_scores <- colMeans(
  expr_mat[ery_mk_genes_mat, , drop = FALSE],
  na.rm = TRUE
  )

ddhm5 <- as.numeric(ddhm_vals["DDHM5", ])
names(ddhm5) <- colnames(ddhm_vals)

plot_df <- data.frame(
  signature = as.numeric(sig_scores),
  ddhm5 = as.numeric(ddhm5)
  )

plot_df$group <- ifelse(
  plot_df$ddhm5 < median(plot_df$ddhm5, na.rm = TRUE),
  "DDHM5_low",
  "DDHM5_high"
  )

table(plot_df$group)
wilcox.test(signature ~ group, data = plot_df)

boxplot <- ggplot(plot_df, aes(group, signature)) +
  geom_boxplot() +
  geom_jitter(width = 0.1, size = 1) +
  stat_compare_means(
    comparisons = list(c("DDHM5_low", "DDHM5_high")),
    method = "wilcox.test",
    label = "p.format",
    bracket.size = 0.5,
    tip.length = 0.01,
    size = 4
  ) +
  theme_classic() +
  labs(
    title = "MMS signature in DDHM5",
    y = "Signature score",
    x = ""
    )


# Permutation test of the gene signature in DDHM5 low/high patients

set.seed(123)

all_genes <- rownames(expr_mat)
ngenes <- length(ery_mk_genes)

nperm <- 10000
null_stats <- numeric(nperm)

for(i in 1:nperm) {
  
  random_genes <- sample(all_genes, ngenes)
  
  random_score <- colMeans(
    expr_mat[random_genes, , drop = FALSE],
    na.rm = TRUE
  )
  
  random_score <- random_score[plot_df$patient]
  
  low_vals <- random_score[plot_df$group == "DDHM5_low"]
  high_vals <- random_score[plot_df$group == "DDHM5_high"]
  
  null_stats[i] <- mean(low_vals, na.rm = TRUE) -
    mean(high_vals, na.rm = TRUE)
}

null_stats <- null_stats[!is.na(null_stats)]

observed_stat <- mean(
  plot_df$signature[plot_df$group == "DDHM5_low"],
  na.rm = TRUE
) -
  mean(
    plot_df$signature[plot_df$group == "DDHM5_high"],
    na.rm = TRUE
  )

empirical_p <- mean(abs(null_stats) >= abs(observed_stat))

perm_df <- data.frame(null_stats = null_stats)
ggplot(perm_df, aes(null_stats)) +
  geom_histogram(bins = 50) +
  geom_vline(
    xintercept = observed_stat,
    color = "red",
    linewidth = 1
  ) +
  annotate(
    "text",
    x = observed_stat,
    y = Inf,
    label = paste0("Observed\nEmpirical p = <0.0001"),
    vjust = 2,
    hjust = -0.1,
    color = "red"
  ) +
  theme_classic() +
  labs(
    title = "Permutation test",
    x = "Difference in signature score",
    y = "Count"
  ) +
  xlim(-0.5,2.5)


# Spearman correlation with gene signature and all DDHMs

all_corrs <- apply(ddhm_vals, 1, function(x) {
  cor(x[plot_df$patient],
      plot_df$signature,
      method = "spearman",
      use = "complete.obs")
})

all_corrs

all_pvals <- apply(ddhm_vals, 1, function(x) {
  cor.test(
    x[plot_df$patient],
    plot_df$signature,
    method = "spearman"
  )$p.value
})

all_pvals

corr_df <- data.frame(
  DDHM = names(all_corrs),
  rho = as.numeric(all_corrs)
)
corr_df$highlight <- ifelse(corr_df$DDHM == "DDHM5", "DDHM5", "Other")

spearman_plot <- ggplot(corr_df, aes(x = reorder(DDHM, rho), y = rho, fill = highlight)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("DDHM5" = "red", "Other" = "grey70")) +
  theme_classic() +
  labs(
    x = "",
    y = "Spearman correlation (MMS signature)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none"
    )
