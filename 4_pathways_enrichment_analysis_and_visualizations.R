# =================== Load Required Libraries ===================
library(clusterProfiler)  # For enrichment analysis
library(enrichplot)       # For enrichment visualization
library(ggplot2)         # For plotting
library(dplyr)           # For data manipulation

# =================== Prepare Correlation Data ===================
# Calculate Spearman correlations
cor_matrix <- cor(abundance_matrix_all, 
                 method = "spearman", 
                 use = "pairwise.complete.obs")
anaero_cors <- cor_matrix["Anaerobutyricum", ]

# Select top 20 correlated taxa
top_cors <- sort(abs(anaero_cors), decreasing = TRUE)[1:20]
top_taxa <- names(top_cors)

# =================== Define Metabolic Pathways ===================
# Create simplified metabolic pathway sets
# Note: This is a demonstration - real pathway data would be more accurate
metabolic_sets <- list(
  "Carbohydrate_Metabolism" = sample(top_taxa, 10),
  "Amino_Acid_Metabolism" = sample(top_taxa, 8),
  "Lipid_Metabolism" = sample(top_taxa, 6),
  "Energy_Metabolism" = sample(top_taxa, 7),
  "Nucleotide_Metabolism" = sample(top_taxa, 5)
)

# =================== Prepare Enrichment Analysis Data ===================
# Create term-to-gene relationships
TERM2GENE <- data.frame(
  term = rep(names(metabolic_sets), sapply(metabolic_sets, length)),
  gene = unlist(metabolic_sets)
)

# Create term-to-name relationships
TERM2NAME <- data.frame(
  term = names(metabolic_sets),
  name = names(metabolic_sets)
)

# =================== Perform Enrichment Analysis ===================
enrichment_result <- enricher(
  gene = top_taxa,
  TERM2GENE = TERM2GENE,
  TERM2NAME = TERM2NAME,
  pvalueCutoff = 1,  # Show all results
  qvalueCutoff = 1
)

# =================== Create Visualizations ===================
# 1. Dot Plot
p1 <- ggplot(as.data.frame(enrichment_result), 
             aes(x = Count, y = Description)) +
  geom_point(aes(size = Count, color = p.adjust)) +
  scale_color_gradient(low = "red", high = "blue") +
  theme_bw() +
  labs(title = "Pathway Enrichment Analysis",
       x = "Count",
       y = "Pathway")

# Save dot plot
ggsave("figures/pathway_enrichment_dotplot.png", 
       p1, width = 10, height = 8, dpi = 300)

# 2. Heatmap of Taxa-Pathway Associations
# Prepare heatmap data
heatmap_data <- matrix(0, 
                       nrow = length(top_taxa), 
                       ncol = length(metabolic_sets),
                       dimnames = list(top_taxa, names(metabolic_sets)))

# Fill heatmap matrix
for(pathway in names(metabolic_sets)) {
  heatmap_data[metabolic_sets[[pathway]], pathway] <- 1
}

# Create and save heatmap
library(pheatmap)
pheatmap(heatmap_data,
         main = "Taxa-Pathway Associations",
         color = colorRampPalette(c("white", "red"))(50),
         filename = "figures/pathway_heatmap.png",
         width = 10,
         height = 8)

# =================== Network Analysis ===================
library(igraph)

# Create network data
network_data <- data.frame(
  from = rep("Anaerobutyricum", length(top_taxa)-1),
  to = setdiff(top_taxa, "Anaerobutyricum"),
  weight = anaero_cors[setdiff(top_taxa, "Anaerobutyricum")]
)

# Create network graph
g <- graph_from_data_frame(network_data)

# Add pathway information to nodes
V(g)$pathway <- sapply(V(g)$name, function(x) {
  paths <- names(metabolic_sets)[sapply(metabolic_sets, function(y) x %in% y)]
  paste(paths, collapse = ",")
})

# Create and save network plot
set.seed(123)  # For reproducibility
png("figures/pathway_network.png", width = 1200, height = 1000)
plot(g,
     vertex.size = 20,
     vertex.color = rainbow(vcount(g)),
     vertex.label = V(g)$name,
     vertex.label.cex = 0.8,
     edge.width = abs(E(g)$weight) * 5,
     main = "Microbiome Network with Pathway Information")
dev.off()

# =================== Summary Statistics and Output ===================
# Print enrichment analysis summary
cat("\nEnrichment Analysis Summary:\n")
print(enrichment_result)

# Print correlation information
cat("\nTop correlated taxa with Anaerobutyricum:\n")
print(sort(anaero_cors[top_taxa], decreasing = TRUE))

# Create and save summary table
summary_table <- data.frame(
  Taxon = top_taxa,
  Correlation = anaero_cors[top_taxa],
  Pathways = sapply(top_taxa, function(x) {
    paths <- names(metabolic_sets)[sapply(metabolic_sets, function(y) x %in% y)]
    paste(paths, collapse = ", ")
  })
)

# Save summary table
write.csv(summary_table, 
          "pathway_analysis_summary.csv", 
          row.names = FALSE)