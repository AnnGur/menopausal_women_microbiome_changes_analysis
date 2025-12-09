# =================== Load Required Libraries ===================
library(ggplot2)      # For plotting
library(dplyr)        # For data manipulation
library(tidyr)        # For data tidying
library(ggrepel)      # For non-overlapping text labels
library(factoextra)   # For PCA visualization

# =================== PCA Analysis ===================
# Prepare and perform PCA
pca_data <- abundance_matrix_all
pca_result <- prcomp(pca_data, scale. = TRUE)

# Calculate variance explained by each component
var_explained <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100

# Extract PCA coordinates and add group information
sample_coords <- as.data.frame(pca_result$x)
sample_coords$group <- dat_filt$analysis_group

# Get feature loadings
feature_loadings <- as.data.frame(pca_result$rotation)
feature_loadings$taxa <- rownames(feature_loadings)

# =================== Basic PCA Visualizations ===================
# Create main PCA plot
pca_plot <- ggplot(sample_coords, aes(x = PC1, y = PC2, color = group)) +
  geom_point(size = 3, alpha = 0.7) +
  stat_ellipse(level = 0.95, linetype = 2) +
  theme_bw() +
  labs(
    x = sprintf("PC1 (%.1f%%)", var_explained[1]),
    y = sprintf("PC2 (%.1f%%)", var_explained[2]),
    title = "PCA of Microbiome Samples",
    subtitle = "Grouped by Pre/Post menopausal status"
  )

# Create biplot with top contributing features
top_features <- 15
loading_strength <- sqrt(feature_loadings$PC1^2 + feature_loadings$PC2^2)
top_taxa <- feature_loadings$taxa[order(loading_strength, decreasing = TRUE)][1:top_features]

biplot <- ggplot() +
  # Plot samples
  geom_point(data = sample_coords, 
             aes(x = PC1, y = PC2, color = group),
             alpha = 0.7) +
  # Add feature loading arrows
  geom_segment(data = feature_loadings[feature_loadings$taxa %in% top_taxa,],
               aes(x = 0, y = 0, xend = PC1*5, yend = PC2*5),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "darkgrey") +
  # Add feature labels
  geom_text_repel(data = feature_loadings[feature_loadings$taxa %in% top_taxa,],
                  aes(x = PC1*5, y = PC2*5, label = taxa),
                  color = ifelse(feature_loadings$taxa[feature_loadings$taxa %in% top_taxa] == "Anaerobutyricum", 
                               "red", "black"),
                  size = 3)

# =================== Additional PCA Visualizations ===================
# Create scree plot
scree_plot <- fviz_eig(pca_result) +
  theme_bw() +
  labs(title = "Scree Plot of PCA Components")

# Create contribution plot
var_contrib <- fviz_contrib(pca_result, choice = "var", top = 15) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# =================== Anaerobutyricum-Specific Analysis ===================
# Prepare Anaerobutyricum analysis data
anaero_analysis <- data.frame(
  PC1 = sample_coords$PC1,
  PC2 = sample_coords$PC2,
  Abundance = pca_data[, "Anaerobutyricum"],
  Group = sample_coords$group
)

# Create Anaerobutyricum abundance vs PC1 plot
anaero_pc1_plot <- ggplot(anaero_analysis, 
                         aes(x = PC1, y = Abundance, color = Group)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE)

# =================== Correlation Analysis ===================
# Calculate and visualize correlations
cor_matrix <- cor(pca_data, method = "spearman")
anaero_correlations <- cor_matrix["Anaerobutyricum", ]
top_corr_taxa <- names(sort(abs(anaero_correlations), decreasing = TRUE))[1:20]

# Create correlation heatmap
heatmap_matrix <- cor_matrix[top_corr_taxa, top_corr_taxa]
pheatmap(
  heatmap_matrix,
  main = "Correlation Heatmap: Top 20 Taxa with Anaerobutyricum",
  color = colorRampPalette(c("blue", "white", "red"))(100),
  display_numbers = TRUE
)

# =================== Statistical Analysis ===================
# Add PCA quadrant information
anaero_analysis$Quadrant <- factor(
  paste0("Q", 
         ifelse(anaero_analysis$PC1 > 0, "2", "1"),
         ifelse(anaero_analysis$PC2 > 0, "A", "B"))
)

# Perform statistical tests
wilcox_test <- wilcox.test(Abundance ~ Group, data = anaero_analysis)
chisq_test <- chisq.test(table(anaero_analysis$Group, anaero_analysis$Quadrant))

# =================== Save Results ===================
# Save all plots
ggsave("figures/pca/pca_samples.png", pca_plot)
ggsave("figures/pca/pca_biplot.png", biplot)
ggsave("figures/pca/pca_scree_plot.png", scree_plot)