# Load required libraries
library(pathview)      # For pathway visualization
library(KEGGREST)      # For KEGG pathway data
library(clusterProfiler)# For functional analysis
library(igraph)        # For network analysis
library(ggnetwork)     # For network visualization
library(dplyr)         # For data manipulation

# =================== Network Analysis Setup ===================
# Identify taxa for network analysis (excluding metadata columns)
all_taxa <- setdiff(colnames(dat_filt), c("sample_id", "analysis_group"))

# Convert data to abundance matrix
abundance_matrix_all <- dat_filt %>%
  select(all_of(all_taxa)) %>%
  as.matrix()

# Calculate Spearman correlation matrix
cor_matrix <- cor(abundance_matrix_all, 
                 method = "spearman", 
                 use = "pairwise.complete.obs")

# =================== Identify Top Correlations ===================
# Extract correlations with Anaerobutyricum
anaero_cors <- cor_matrix["Anaerobutyricum", ]

# Select top 10 correlations by absolute value
top_cors <- sort(abs(anaero_cors), decreasing = TRUE)[1:10]
top_taxa <- names(top_cors)

# Create matrix with top correlated taxa
abundance_matrix_top <- abundance_matrix_all[, top_taxa]

# =================== Network Creation Function ===================
create_pathway_network <- function(abundance_matrix) {
  # Calculate correlations for network
  cor_matrix <- cor(abundance_matrix, 
                   method = "spearman", 
                   use = "pairwise.complete.obs")
  
  # Identify significant correlations (threshold: 0.3)
  edges <- which(abs(cor_matrix) > 0.3 & cor_matrix < 1, arr.ind = TRUE)
  
  # Create edge list for network
  edge_list <- data.frame(
    from = rownames(cor_matrix)[edges[,1]],
    to = colnames(cor_matrix)[edges[,2]],
    weight = cor_matrix[edges]
  )
  
  # Create undirected network
  network <- graph_from_data_frame(edge_list, directed = FALSE)
  return(network)
}

# =================== Network Visualization Function ===================
plot_network <- function(network) {
  # Convert network to ggplot2-compatible format
  network_data <- ggnetwork(network)
  
  # Create network visualization
  p <- ggplot(network_data, aes(x = x, y = y, xend = xend, yend = yend)) +
    # Add edges with weight-based transparency
    geom_edges(aes(alpha = abs(weight)), color = "grey50") +
    # Add nodes with special highlighting for Anaerobutyricum
    geom_nodes(aes(color = name == "Anaerobutyricum"), size = 5) +
    # Add node labels
    geom_nodetext(aes(label = name), size = 3, repel = TRUE) +
    # Set color scheme
    scale_color_manual(values = c("grey60", "red")) +
    theme_void() +
    theme(legend.position = "none") +
    labs(title = "Microbial Co-occurrence Network",
         subtitle = "Centered on Anaerobutyricum")
  
  return(p)
}

# =================== Create and Save Visualizations ===================
# Generate network
pathway_network <- create_pathway_network(abundance_matrix_top)

# Create and save network plot
network_plot <- plot_network(pathway_network)
ggsave("figures/anaerobutyricum_network.png", 
       network_plot, 
       width = 12, height = 10, dpi = 300)

# Print correlation information
cat("\nTop correlations with Anaerobutyricum:\n")
print(sort(anaero_cors[top_taxa], decreasing = TRUE))

# =================== Create Correlation Heatmap ===================
library(pheatmap)

# Generate and save correlation heatmap
correlation_heatmap <- pheatmap(
  cor_matrix[top_taxa, top_taxa],
  display_numbers = TRUE,
  number_format = "%.2f",
  main = "Correlation Heatmap of Top Associated Taxa",
  filename = "figures/correlation_heatmap.png",
  width = 10,
  height = 8
)