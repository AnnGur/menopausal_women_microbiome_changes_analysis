# Load required libraries
library(SummarizedExperiment)  # For handling genomic data
library(dplyr)                 # For data manipulation
library(mia)                   # For microbiome analysis
library(curatedMetagenomicData)# For accessing metagenomic datasets
library(ggplot2)              # For data visualization

# Load sample metadata
data("sampleMetadata")
study <- "XieH_2016"  # Specify the study of interest

# 1. Filter and prepare metadata for female Pre/Post menopausal participants
meta_meno <- sampleMetadata %>%
  # Apply multiple filters to select specific subset of data
  filter(
    study_name == study,
    body_site == "stool",
    study_condition == "control",
    disease == "healthy",
    age_category == "adult",
    gender == "female",
    antibiotics_current_use != "yes",
    !is.na(age)
  ) %>%
  # Create analysis groups based on menopausal status
  mutate(
    analysis_group = case_when(
      grepl("pre",  menopausal_status, ignore.case = TRUE) ~ "Pre",
      grepl("post|going_through", menopausal_status, ignore.case = TRUE) ~ "Post",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(analysis_group)) %>%
  mutate(analysis_group = factor(analysis_group, levels = c("Pre","Post")))

# Check distribution of samples across groups
table(meta_meno$analysis_group)

# Retrieve relative abundance data for selected samples
tse_meno <- meta_meno %>%
  returnSamples("relative_abundance", rownames = "short")

# Verify analysis groups are preserved
table(tse_meno$analysis_group, useNA = "ifany")

# Aggregate data to genus level
tse_genus <- agglomerateByRank(tse_meno, rank = "genus")
assayNames(tse_genus)

# Prepare data for analysis
# Convert abundance matrix to data frame
abund <- t(assay(tse_genus, "relative_abundance"))
abund_df <- as.data.frame(abund)
abund_df$sample_id <- rownames(abund_df)

# Extract metadata
meta_df <- as.data.frame(colData(tse_genus)) %>%
  mutate(sample_id = rownames(.)) %>%
  select(sample_id, analysis_group)

# Merge abundance data with metadata
dat <- abund_df %>%
  dplyr::left_join(meta_df, by = "sample_id")

# Filter taxa based on prevalence
taxa_cols <- setdiff(colnames(dat), c("sample_id", "analysis_group"))
prevalence <- sapply(dat[, taxa_cols], function(x) mean(x > 0))
keep_taxa  <- names(prevalence[prevalence >= 0.1])  # Keep taxa present in ≥10% of samples

# Create filtered dataset
dat_filt <- dat[, c("sample_id", "analysis_group", keep_taxa)]
taxa_cols_filt <- setdiff(colnames(dat_filt), c("sample_id", "analysis_group"))

# Perform Wilcoxon tests for each taxon
results_wilcox <- lapply(taxa_cols_filt, function(taxon) {
  y <- dat_filt[[taxon]]
  group <- dat_filt$analysis_group
  # Handle cases with no variation
  if (length(unique(y)) <= 1) {
    return(data.frame(
      taxon = taxon,
      p_value = NA,
      mean_Pre  = mean(y[group == "Pre"]),
      mean_Post = mean(y[group == "Post"])
    ))
  }
  # Perform Wilcoxon test
  pval <- tryCatch(
    wilcox.test(y ~ group)$p.value,
    error = function(e) NA
  )
  data.frame(
    taxon = taxon,
    p_value = pval,
    mean_Pre  = mean(y[group == "Pre"]),
    mean_Post = mean(y[group == "Post"])
  )
})

# Compile and process results
res_w <- bind_rows(results_wilcox) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),  # Adjust p-values for multiple testing
    direction = case_when(
      mean_Post > mean_Pre ~ "Higher_in_Post",
      mean_Post < mean_Pre ~ "Higher_in_Pre",
      TRUE ~ "No_change"
    )
  ) %>%
  arrange(p_adj)

# Create visualization for specific taxon
taxon_of_interest <- "Anaerobutyricum"

# Prepare data for plotting
plot_dat <- dat_filt %>%
  select(sample_id, analysis_group, all_of(taxon_of_interest)) %>%
  rename(rel_abundance = all_of(taxon_of_interest))

# Create and save boxplot
anaerobutyricum_exploration_boxplot <- ggplot(plot_dat, aes(x = analysis_group, y = rel_abundance)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Relative abundance",
    title = "Anaerobutyricum (Pre vs Post/Going through)"
  )

# Save the plot
ggsave("figures/anaerobutyricum_exploration_boxplot.png", 
       anaerobutyricum_exploration_boxplot, 
       width = 5, height = 4, dpi = 300)