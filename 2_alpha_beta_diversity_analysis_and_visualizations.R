# =================== Alpha Diversity Analysis ===================
library(mia)

# Calculate alpha diversity indices (Shannon and Simpson) for the genus-level data
tse_genus <- mia::addAlpha(
  tse_genus,
  assay.type = "relative_abundance",
  index = c("shannon", "simpson")
)

# Extract alpha diversity metrics and sample metadata into a data frame
alpha_df <- as.data.frame(colData(tse_genus)) %>%
  dplyr::mutate(sample_id = rownames(.)) %>%
  dplyr::select(sample_id, analysis_group, shannon, simpson)

# =================== Beta Diversity Analysis ===================
# Install and load vegan package for ecological diversity analysis
if (!requireNamespace("vegan", quietly = TRUE)) install.packages("vegan")
library(vegan)

# Ensure abundance matrix is in correct orientation (samples x taxa)
if (ncol(abund) != nrow(alpha_df)) {
  abund <- t(abund)
}

# Calculate Bray-Curtis dissimilarity matrix
bray <- vegdist(abund, method = "bray")
beta_df <- as.data.frame(as.matrix(bray))
beta_df$sample_id <- rownames(beta_df)

# Convert beta diversity matrix to long format for plotting
library(reshape2)
beta_long <- melt(beta_df, 
                 id.vars = "sample_id", 
                 variable.name = "sample_id2", 
                 value.name = "bray_curtis")

# Add group information for both samples in each comparison
beta_long <- beta_long %>%
  dplyr::left_join(alpha_df %>% dplyr::select(sample_id, analysis_group), 
                   by = "sample_id") %>%
  dplyr::left_join(alpha_df %>% dplyr::select(sample_id, analysis_group), 
                   by = c("sample_id2" = "sample_id"), 
                   suffix = c("_1", "_2")) %>%
  dplyr::filter(sample_id < sample_id2)  # Remove duplicate comparisons

# =================== Visualization ===================
library(ggplot2)

# 1. Shannon Diversity Boxplot
p_shannon <- ggplot(alpha_df, aes(x = analysis_group, y = shannon)) +
  geom_boxplot(outlier.shape = NA, fill = "skyblue") +
  geom_jitter(width = 0.15, alpha = 0.6) +
  theme_bw() +
  labs(x = NULL, 
       y = "Shannon Diversity", 
       title = "Shannon Diversity (Pre vs Post/Going through)")
ggsave("figures/shannon_diversity_boxplot.png", p_shannon, width = 5, height = 4, dpi = 300)

# 2. Simpson Diversity Boxplot
p_simpson <- ggplot(alpha_df, aes(x = analysis_group, y = simpson)) +
  geom_boxplot(outlier.shape = NA, fill = "lightgreen") +
  geom_jitter(width = 0.15, alpha = 0.6) +
  theme_bw() +
  labs(x = NULL, 
       y = "Simpson Diversity", 
       title = "Simpson Diversity (Pre vs Post/Going through)")
ggsave("figures/simpson_diversity_boxplot.png", p_simpson, width = 5, height = 4, dpi = 300)

# 3. Beta Diversity Boxplot
p_beta <- ggplot(beta_long, 
                 aes(x = interaction(analysis_group_1, analysis_group_2), 
                     y = bray_curtis)) +
  geom_boxplot(outlier.shape = NA, fill = "orange") +
  theme_bw() +
  labs(x = "Group Pair", 
       y = "Bray-Curtis Distance", 
       title = "Beta Diversity (Bray-Curtis) Between Groups")
ggsave("figures/beta_diversity_boxplot.png", p_beta, width = 6, height = 4, dpi = 300)

# =================== Anaerobutyricum Analysis ===================
# Prepare data for Anaerobutyricum analysis
anaero_col <- "Anaerobutyricum"

# Combine Anaerobutyricum abundance with alpha diversity data
anaero_df <- alpha_df %>%
  dplyr::left_join(
    data.frame(
      sample_id = rownames(abund_t),
      Anaerobutyricum = abund_t[, anaero_col]
    ),
    by = "sample_id"
  )

# 4. Shannon vs Anaerobutyricum Plot
p_shannon_anaero <- ggplot(anaero_df, 
                          aes(x = shannon, y = Anaerobutyricum, 
                              color = analysis_group)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  theme_bw() +
  labs(x = "Shannon Diversity",
       y = "Anaerobutyricum Abundance",
       color = "Group",
       title = "Anaerobutyricum Abundance vs. Shannon Diversity")
ggsave("figures/Anaerobutyricum_vs_Shannon.png", p_shannon_anaero, 
       width = 6, height = 4, dpi = 300)

# 5. Simpson vs Anaerobutyricum Plot
p_simpson_anaero <- ggplot(anaero_df, 
                          aes(x = simpson, y = Anaerobutyricum, 
                              color = analysis_group)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  theme_bw() +
  labs(x = "Simpson Diversity",
       y = "Anaerobutyricum Abundance",
       color = "Group",
       title = "Anaerobutyricum Abundance vs. Simpson Diversity")

# Save Simpson vs Anaerobutyricum plot
print(p_simpson_anaero)
ggsave("figures/Anaerobutyricum_vs_Simpson.png", p_simpson_anaero, 
       width = 6, height = 4, dpi = 300)

# Close all open graphics devices
dev.off()

# Statistical tests for correlations
# Correlation tests between Anaerobutyricum and diversity indices
shannon_cor <- cor.test(anaero_df$shannon, anaero_df$Anaerobutyricum, 
                       method = "spearman")
simpson_cor <- cor.test(anaero_df$simpson, anaero_df$Anaerobutyricum, 
                       method = "spearman")

# Print correlation results
cat("\nCorrelation Results:\n")
cat("\nShannon Diversity vs Anaerobutyricum:\n")
print(shannon_cor)
cat("\nSimpson Diversity vs Anaerobutyricum:\n")
print(simpson_cor)

# Group-wise correlations
# Split by analysis group and calculate correlations
by_group <- split(anaero_df, anaero_df$analysis_group)
group_correlations <- lapply(by_group, function(df) {
  list(
    shannon = cor.test(df$shannon, df$Anaerobutyricum, method = "spearman"),
    simpson = cor.test(df$simpson, df$Anaerobutyricum, method = "spearman")
  )
})

# Print group-wise correlation results
cat("\nGroup-wise Correlation Results:\n")
for(group in names(group_correlations)) {
  cat(sprintf("\n%s Group:\n", group))
  cat("Shannon correlation:\n")
  print(group_correlations[[group]]$shannon)
  cat("\nSimpson correlation:\n")
  print(group_correlations[[group]]$simpson)
}