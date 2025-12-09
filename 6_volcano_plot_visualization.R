# =================== Load Required Libraries ===================
library(ggplot2)   # For creating plots
library(ggrepel)   # For non-overlapping text labels

# =================== Data Preparation ===================
# Prepare data for volcano plot
volcano_data <- res_w %>%
  mutate(
    # Calculate log2 fold change
    log2FoldChange = log2(mean_Post/mean_Pre),
    # Convert p-values to -log10 scale
    neg_log10_pval = -log10(p_adj),
    # Create significance categories
    significance = case_when(
      p_adj < 0.05 & log2FoldChange > 0 ~ "Up in Post",
      p_adj < 0.05 & log2FoldChange < 0 ~ "Up in Pre",
      TRUE ~ "Not significant"
    ),
    # Flag Anaerobutyricum
    is_anaero = taxon == "Anaerobutyricum",
    # Create labels for significant taxa
    label = if_else(p_adj < 0.05 | is_anaero, taxon, "")
  )

# =================== Basic Volcano Plot ===================
volcano_plot <- ggplot(volcano_data, 
                      aes(x = log2FoldChange, 
                          y = neg_log10_pval)) +
  # Add scatter points
  geom_point(aes(color = significance), 
             size = 3, 
             alpha = 0.6) +
  # Highlight Anaerobutyricum
  geom_point(data = subset(volcano_data, is_anaero),
             color = "green",
             size = 4,
             shape = 17) +
  # Add threshold lines
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed",
             color = "grey40") +
  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed",
             color = "grey40") +
  # Add labels
  geom_text_repel(aes(label = label),
                  max.overlaps = 15,
                  box.padding = 0.5,
                  segment.color = 'grey50') +
  # Customize colors and theme
  scale_color_manual(values = c(
    "Not significant" = "grey",
    "Up in Post" = "red",
    "Up in Pre" = "blue"
  )) +
  theme_bw()

# =================== Enhanced Volcano Plot ===================
volcano_plot_enhanced <- volcano_plot +
  # Add quadrant annotations
  annotate("text", x = 2, y = max(volcano_data$neg_log10_pval),
           label = "Increased in Post", 
           color = "red", 
           fontface = "italic") +
  annotate("text", x = -2, y = max(volcano_data$neg_log10_pval),
           label = "Increased in Pre", 
           color = "blue", 
           fontface = "italic") +
  # Add count annotation
  annotate("text", 
           x = max(volcano_data$log2FoldChange),
           y = 0,
           label = paste("Total:", nrow(volcano_data)),
           hjust = 1) +
  # Add Anaerobutyricum annotation
  annotate("text", 
           x = volcano_data$log2FoldChange[volcano_data$is_anaero],
           y = volcano_data$neg_log10_pval[volcano_data$is_anaero] + 0.5,
           label = "Anaerobutyricum",
           color = "green4",
           fontface = "bold")

# =================== Analysis of Top Changed Taxa ===================
# Identify top 10 most changed taxa
top_changed <- volcano_data %>%
  mutate(
    is_significant = p_adj < 0.05,
    abs_log2FC = abs(log2FoldChange)
  ) %>%
  arrange(p_adj, desc(abs_log2FC)) %>%
  head(10)

# Create barplot for top changed taxa
top_changed_plot <- ggplot(top_changed, 
                          aes(x = reorder(taxon, abs(log2FoldChange)), 
                              y = log2FoldChange)) +
  geom_bar(stat = "identity", 
           aes(fill = p_adj < 0.05)) +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "red", "FALSE" = "grey"),
    labels = c("TRUE" = "Significant", "FALSE" = "Not significant"),
    name = "Significance"
  ) +
  theme_bw()

# =================== Save Results ===================
# Save plots
ggsave("figures/manhattan/volcano_plot.png", volcano_plot)
ggsave("figures/manhattan/volcano_plot_enhanced.png", volcano_plot_enhanced)
ggsave("figures/manhattan/top_changed_taxa.png", top_changed_plot)

# Create and save summary statistics
volcano_summary <- data.frame(
  Metric = c(
    "Total taxa analyzed",
    "Significantly increased in Post",
    "Significantly increased in Pre",
    "Anaerobutyricum log2FC",
    "Anaerobutyricum adj p-value"
  ),
  Value = c(
    nrow(volcano_data),
    sum(volcano_data$significance == "Up in Post"),
    sum(volcano_data$significance == "Up in Pre"),
    volcano_data$log2FoldChange[volcano_data$is_anaero],
    volcano_data$p_adj[volcano_data$is_anaero]
  )
)

# Save summary statistics
write.csv(volcano_summary, 
          "figures/manhattan/volcano_analysis_summary.csv", 
          row.names = FALSE)
# =================== Interactive Visualization ===================
if(requireNamespace("plotly", quietly = TRUE)) {
  library(plotly)
  
  # Create interactive volcano plot
  interactive_volcano <- ggplotly(volcano_plot) %>%
    layout(
      hoverlabel = list(bgcolor = "white"),
      annotations = list(
        list(
          x = 1,
          y = -0.1,
          text = "Hover over points to see details",
          showarrow = FALSE,
          xref = 'paper',
          yref = 'paper',
          font = list(size = 12)
        )
      )
    )
  
  # Save interactive plot
  htmlwidgets::saveWidget(interactive_volcano, 
                         "figures/manhattan/interactive_volcano_plot.html")
}

# =================== Additional Analysis and Reporting ===================
# Print summary statistics
cat("\nVolcano Plot Analysis Summary:\n")
cat("============================\n")
print(volcano_summary)

# Print detailed statistics about significant changes
cat("\nDetailed Statistics:\n")
cat("Number of significant taxa (p.adj < 0.05):", 
    sum(volcano_data$p_adj < 0.05), "\n")
cat("Range of log2 fold changes:", 
    paste(range(volcano_data$log2FoldChange), collapse = " to "), "\n")
cat("Range of adjusted p-values:", 
    paste(format(range(volcano_data$p_adj), scientific = TRUE), collapse = " to "), "\n")

# Create summary table for top changed taxa
top_changed_summary <- top_changed %>%
  select(taxon, log2FoldChange, p_adj, significance) %>%
  arrange(p_adj)

# Print top changed taxa summary
cat("\nTop Changed Taxa Summary:\n")
print(top_changed_summary)

# =================== Final Report Generation ===================
# Create a comprehensive summary report
report <- c(
  "Volcano Plot Analysis Report",
  "========================",
  "",
  paste("Analysis Date:", Sys.Date()),
  "",
  "Summary Statistics:",
  paste("Total taxa analyzed:", nrow(volcano_data)),
  paste("Significantly increased in Post:", sum(volcano_data$significance == "Up in Post")),
  paste("Significantly increased in Pre:", sum(volcano_data$significance == "Up in Pre")),
  "",
  "Anaerobutyricum Statistics:",
  paste("Log2 Fold Change:", 
        round(volcano_data$log2FoldChange[volcano_data$is_anaero], 3)),
  paste("Adjusted p-value:", 
        format(volcano_data$p_adj[volcano_data$is_anaero], scientific = TRUE)),
  "",
  "Top Changed Taxa:",
  capture.output(print(top_changed_summary))
)

# Save comprehensive report
writeLines(report, "figures/manhattan/volcano_analysis_report.txt")

# =================== Clean Up ===================
# Close all open graphics devices
dev.off()

# Print completion message
cat("\nVolcano plot analysis completed successfully.\n")
cat("Results saved in 'figures/manhattan' directory.\n")
cat("Please check the following files:\n")
cat("1. volcano_plot.png\n")
cat("2. volcano_plot_enhanced.png\n")
cat("3. top_changed_taxa.png\n")
cat("4. volcano_analysis_summary.csv\n")
cat("5. volcano_analysis_report.txt\n")
if(requireNamespace("plotly", quietly = TRUE)) {
  cat("6. interactive_volcano_plot.html\n")
}
  library(plotly)
  interactive_volcano <- 