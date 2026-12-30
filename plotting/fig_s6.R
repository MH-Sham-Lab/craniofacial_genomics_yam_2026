library(tidyverse)
library(data.table)
library(viridis)
library(hrbrthemes)


best <- fread("outputs/ldproxy_best-model_index-only.txt")
best$group <- "best"

base <- fread("outputs/ldproxy_base-model_index-only.txt")
base$group <- "base"

# keep one row per SNP (LDproxy also lists nearby SNPs from the same set)
best <- best[RS_Number == index_snp]
base <- base[RS_Number == index_snp]


dir.create("revision", showWarnings = FALSE)

# Cliff's delta (effect size) with 95% CI
# positive = higher values in x than in y
cliffs_delta <- function(x, y) {
  x <- x[!is.na(x)]
  y <- y[!is.na(y)]
  d <- sign(outer(x, y, "-"))
  delta <- mean(d)
  se <- sqrt(var(rowMeans(d)) / length(x) + var(colMeans(d)) / length(y))
  c(delta = delta, ci_low = delta - 1.96 * se, ci_high = delta + 1.96 * se)
}

# number of SNPs tested (expected 137 each)
nrow(best)
nrow(base)

forge_test <- wilcox.test(best$FORGEdb, base$FORGEdb, exact = FALSE)
forge_test
forge_delta <- cliffs_delta(best$FORGEdb, base$FORGEdb)
forge_delta

forge_data <- rbind(best[,c("FORGEdb", "group")], base[,c("FORGEdb", "group")])

forge_data %>%
  ggplot( aes(x=group, y=FORGEdb, fill=group, alpha = 0.6)) +
  geom_boxplot(width = 0.5) +
  scale_fill_manual(values = c("#17BECF","#AA40FC")) +
  geom_jitter(color="grey40", width = 0.25, size=0.3, alpha=0.4) +
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=12)
  ) +
  ggtitle(paste0("FORGEdb Score (p=", signif(forge_test$p.value, 4), ")"),
          subtitle = sprintf("Cliff's delta = %.2f (95%% CI %.2f to %.2f)",
                             forge_delta["delta"], forge_delta["ci_low"], forge_delta["ci_high"])) +
  xlab("")

ggsave("revision/FORGEdb_boxplot_wilcoxon.svg", width = 4, height = 4)


best$RegulomeDB[best$RegulomeDB %in% c("1a", "1b", "1c", "1d", "1e", "1f")] <- 1
best$RegulomeDB[best$RegulomeDB %in% c("2a", "2b", "2c")] <- 2
best$RegulomeDB[best$RegulomeDB %in% c("3a", "3b")] <- 3
best$RegulomeDB[best$RegulomeDB %in% c(".")] <- 7
best$RegulomeDB <- as.double(best$RegulomeDB)

base$RegulomeDB[base$RegulomeDB %in% c("1a", "1b", "1c", "1d", "1e", "1f")] <- 1
base$RegulomeDB[base$RegulomeDB %in% c("2a", "2b", "2c")] <- 2
base$RegulomeDB[base$RegulomeDB %in% c("3a", "3b")] <- 3
base$RegulomeDB[base$RegulomeDB %in% c(".")] <- 7
base$RegulomeDB <- as.double(base$RegulomeDB)

regulome_test <- wilcox.test(best$RegulomeDB, base$RegulomeDB, exact = FALSE)
regulome_test
# base first, because a lower RegulomeDB rank means stronger evidence
# (positive = stronger evidence in best)
regulome_delta <- cliffs_delta(base$RegulomeDB, best$RegulomeDB)
regulome_delta


regulome_data <- rbind(best[,c("RegulomeDB", "group")], base[,c("RegulomeDB", "group")])

regulome_data %>%
  ggplot( aes(x=group, y=RegulomeDB, fill=group, alpha = 0.6)) +
  geom_boxplot(width = 0.5) +
  scale_fill_manual(values = c("#17BECF","#AA40FC")) +
  geom_jitter(color="grey40", width = 0.25, size=0.3, alpha=0.4) +
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=12)
  ) +
  ggtitle(paste0("RegulomeDB Score (p=", signif(regulome_test$p.value, 4), ")"),
          subtitle = sprintf("Cliff's delta = %.2f (95%% CI %.2f to %.2f)",
                             regulome_delta["delta"], regulome_delta["ci_low"], regulome_delta["ci_high"])) +
  xlab("") + scale_y_reverse()

ggsave("revision/RegulomeDB_boxplot_wilcoxon.svg", width = 4, height = 4)

