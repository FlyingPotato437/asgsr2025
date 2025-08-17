#!/usr/bin/env Rscript
#
# Multi-criteria Drug Prioritization
# Integrates connectivity, target evidence, network centrality, and ADMET scores
#

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
  library(jsonlite)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(plotly)
  library(DT)
  library(corrplot)
  library(VennDiagram)
  library(UpSetR)
  library(stringr)
})

# Setup logging
log_info <- function(msg) {
  cat(paste("[", Sys.time(), "] INFO:", msg, "\n"), file = stderr())
}

log_error <- function(msg) {
  cat(paste("[", Sys.time(), "] ERROR:", msg, "\n"), file = stderr())
}

log_warning <- function(msg) {
  cat(paste("[", Sys.time(), "] WARNING:", msg, "\n"), file = stderr())
}

# Load configuration
load_config <- function(config_path = "workflow/config.yaml") {
  if (file.exists(config_path)) {
    config <- yaml::read_yaml(config_path)
    return(config)
  } else {
    log_error(paste("Config file not found:", config_path))
    return(list(
      prioritization = list(
        connectivity_weight = 0.4,
        target_evidence_weight = 0.25,
        network_centrality_weight = 0.15,
        admet_score_weight = 0.2,
        min_composite_score = 0.6
      )
    ))
  }
}

# Load connectivity results (iLINCS)
load_connectivity_results <- function(ilincs_path = "results/ilincs/ilincs_results.csv") {
  log_info("Loading connectivity mapping results")
  
  if (!file.exists(ilincs_path)) {
    log_warning("iLINCS results not found, creating mock data")
    return(create_mock_connectivity_results())
  }
  
  connectivity_results <- read_csv(ilincs_path, show_col_types = FALSE)
  log_info(paste("Loaded", nrow(connectivity_results), "connectivity results"))
  
  return(connectivity_results)
}

# Load target evidence (DrugBank)
load_target_evidence <- function(drugbank_path = "results/drugbank/drugbank_parsed.csv") {
  log_info("Loading drug target evidence")
  
  if (!file.exists(drugbank_path)) {
    log_warning("DrugBank results not found, creating mock data")
    return(create_mock_target_evidence())
  }
  
  target_evidence <- read_csv(drugbank_path, show_col_types = FALSE)
  log_info(paste("Loaded", nrow(target_evidence), "drug-target associations"))
  
  return(target_evidence)
}

# Load network centrality results
load_network_centrality <- function(centrality_path = "results/network/hub_genes.csv") {
  log_info("Loading network centrality results")
  
  if (!file.exists(centrality_path)) {
    log_warning("Network centrality results not found, creating mock data")
    return(create_mock_centrality_results())
  }
  
  centrality_results <- read_csv(centrality_path, show_col_types = FALSE)
  log_info(paste("Loaded centrality data for", nrow(centrality_results), "genes"))
  
  return(centrality_results)
}

# Load ADMET predictions
load_admet_results <- function(admet_path = "results/admet/admet_predictions.csv") {
  log_info("Loading ADMET prediction results")
  
  if (!file.exists(admet_path)) {
    log_warning("ADMET results not found, creating mock data")
    return(create_mock_admet_results())
  }
  
  admet_results <- read_csv(admet_path, show_col_types = FALSE)
  log_info(paste("Loaded ADMET data for", nrow(admet_results), "compounds"))
  
  return(admet_results)
}

# Create mock connectivity results
create_mock_connectivity_results <- function() {
  log_info("Creating mock connectivity results")
  
  # Known compounds with potential anti-spaceflight effects
  compounds <- c(
    "Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate",
    "Tadalafil", "Sildenafil", "Bisoprolol", "Lisinopril", "Vitamin D3",
    "Testosterone", "Growth Hormone", "IGF-1", "Zoledronic Acid", "Raloxifene",
    "Teriparatide", "Denosumab", "Ibandronate", "Calcitriol", "Paricalcitol",
    "Simvastatin", "Rosuvastatin", "Candesartan", "Valsartan", "Olmesartan",
    "Carvedilol", "Nebivolol", "Spironolactone", "Furosemide", "Hydrochlorothiazide"
  )
  
  set.seed(13)
  
  connectivity_results <- data.frame(
    compound_name = compounds,
    connectivity_score = runif(length(compounds), -0.9, -0.4),  # Negative = opposite effect
    p_value = runif(length(compounds), 0.001, 0.1),
    fdr = runif(length(compounds), 0.01, 0.15),
    cell_line = sample(c("VCAP", "PC3", "MCF7", "A549", "HT29"), length(compounds), replace = TRUE),
    perturbation_type = "compound",
    dose = sample(c("1 µM", "10 µM", "100 µM"), length(compounds), replace = TRUE),
    time = sample(c("6h", "24h"), length(compounds), replace = TRUE),
    stringsAsFactors = FALSE
  ) %>%
    arrange(connectivity_score)  # Most negative (best) first
  
  return(connectivity_results)
}

# Create mock target evidence
create_mock_target_evidence <- function() {
  log_info("Creating mock target evidence")
  
  compounds <- c(
    "Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate",
    "Tadalafil", "Sildenafil", "Bisoprolol", "Lisinopril", "Vitamin D3",
    "Testosterone", "Growth Hormone", "IGF-1", "Zoledronic Acid", "Raloxifene"
  )
  
  # Known targets for spaceflight-relevant pathways
  targets <- c(
    "NR3C1", "AMPK", "HMGCR", "AGTR1", "FDPS", "PDE5A", "ADRB1", "ACE",
    "VDR", "AR", "GHR", "IGF1R", "FDPS", "ESR1", "FDPS", "PTHR1"
  )
  
  set.seed(13)
  
  target_evidence <- data.frame(
    compound_name = rep(compounds, each = 2),
    target_gene = rep(targets, length.out = length(compounds) * 2),
    interaction_type = sample(c("inhibitor", "agonist", "antagonist", "activator"), 
                             length(compounds) * 2, replace = TRUE),
    evidence_strength = sample(c("strong", "moderate", "weak"), 
                              length(compounds) * 2, replace = TRUE, prob = c(0.4, 0.4, 0.2)),
    pathway = sample(c("Bone Development", "Muscle Atrophy", "Cardiovascular", 
                      "Immune Response", "Metabolic"), 
                    length(compounds) * 2, replace = TRUE),
    source = "DrugBank",
    stringsAsFactors = FALSE
  )
  
  return(target_evidence)
}

# Create mock centrality results
create_mock_centrality_results <- function() {
  log_info("Creating mock network centrality results")
  
  # Key genes from spaceflight studies
  genes <- c(
    "ACTA2", "MYH11", "TP53", "TGFB1", "IL1B", "TNF", "VEGFA", "HIF1A",
    "COL1A1", "COL2A1", "RUNX2", "SOX9", "BMP2", "SMAD3", "CTSK",
    "MYOD1", "IGF1", "MTOR", "FOXO1", "TRIM63", "SOD1", "CAT", "GPX1",
    "BRCA1", "ATM", "CHEK1", "BAX", "BCL2", "CASP3", "CCND1", "CDK2"
  )
  
  set.seed(13)
  
  centrality_results <- data.frame(
    gene_symbol = genes,
    fold_change = runif(length(genes), -2, 2),
    p_adj = runif(length(genes), 0.001, 0.1),
    degree_centrality = runif(length(genes), 0.1, 1.0),
    betweenness_centrality = runif(length(genes), 0.0, 1.0),
    eigenvector_centrality = runif(length(genes), 0.0, 1.0),
    pagerank_centrality = runif(length(genes), 0.0, 1.0),
    composite_centrality = runif(length(genes), 0.2, 0.9),
    is_hub = sample(c(TRUE, FALSE), length(genes), replace = TRUE, prob = c(0.3, 0.7)),
    stringsAsFactors = FALSE
  )
  
  return(centrality_results)
}

# Create mock ADMET results
create_mock_admet_results <- function() {
  log_info("Creating mock ADMET results")
  
  compounds <- c(
    "Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate",
    "Tadalafil", "Sildenafil", "Bisoprolol", "Lisinopril", "Vitamin D3",
    "Testosterone", "Growth Hormone", "IGF-1", "Zoledronic Acid", "Raloxifene"
  )
  
  set.seed(13)
  
  admet_results <- data.frame(
    compound_name = compounds,
    oral_bioavailability = runif(length(compounds), 0.2, 0.9),
    caco2_permeability = runif(length(compounds), -6, -3),
    bbb_permeability = runif(length(compounds), -2, 0.5),
    herg_liability = sample(c("low", "medium", "high"), length(compounds), 
                           replace = TRUE, prob = c(0.6, 0.3, 0.1)),
    hepatotoxicity_risk = sample(c("low", "medium", "high"), length(compounds), 
                                replace = TRUE, prob = c(0.7, 0.2, 0.1)),
    drug_likeness = runif(length(compounds), 0.3, 0.95),
    solubility = runif(length(compounds), -5, -1),
    clearance = runif(length(compounds), 0.1, 2.0),
    half_life = runif(length(compounds), 1, 24),
    stringsAsFactors = FALSE
  )
  
  return(admet_results)
}

# Normalize connectivity scores
normalize_connectivity_scores <- function(connectivity_results) {
  log_info("Normalizing connectivity scores")
  
  connectivity_normalized <- connectivity_results %>%
    mutate(
      # Convert connectivity score to positive scale (more negative = better)
      connectivity_score_norm = abs(connectivity_score),
      # Normalize to 0-1 scale
      connectivity_score_norm = (connectivity_score_norm - min(connectivity_score_norm, na.rm = TRUE)) / 
        (max(connectivity_score_norm, na.rm = TRUE) - min(connectivity_score_norm, na.rm = TRUE)),
      # Weight by significance
      connectivity_score_weighted = connectivity_score_norm * (1 - fdr)
    ) %>%
    # Take best score per compound if multiple entries
    group_by(compound_name) %>%
    slice_max(connectivity_score_weighted, n = 1) %>%
    ungroup()
  
  return(connectivity_normalized)
}

# Calculate target evidence scores
calculate_target_evidence_scores <- function(target_evidence, centrality_results) {
  log_info("Calculating target evidence scores")
  
  # Score evidence strength
  evidence_weights <- c("strong" = 1.0, "moderate" = 0.7, "weak" = 0.3)
  
  target_scores <- target_evidence %>%
    mutate(evidence_weight = evidence_weights[evidence_strength]) %>%
    # Join with centrality to weight by gene importance
    left_join(centrality_results %>% select(gene_symbol, composite_centrality, is_hub), 
             by = c("target_gene" = "gene_symbol")) %>%
    mutate(
      composite_centrality = ifelse(is.na(composite_centrality), 0.1, composite_centrality),
      is_hub = ifelse(is.na(is_hub), FALSE, is_hub),
      # Calculate weighted target score
      target_score = evidence_weight * composite_centrality * ifelse(is_hub, 1.5, 1.0)
    ) %>%
    # Aggregate by compound
    group_by(compound_name) %>%
    summarise(
      target_evidence_score = sum(target_score, na.rm = TRUE),
      n_targets = n(),
      n_hub_targets = sum(is_hub, na.rm = TRUE),
      pathways = paste(unique(pathway), collapse = "; "),
      .groups = "drop"
    ) %>%
    # Normalize to 0-1 scale
    mutate(
      target_evidence_score_norm = (target_evidence_score - min(target_evidence_score, na.rm = TRUE)) / 
        (max(target_evidence_score, na.rm = TRUE) - min(target_evidence_score, na.rm = TRUE))
    )
  
  return(target_scores)
}

# Calculate network centrality scores
calculate_network_scores <- function(target_evidence, centrality_results) {
  log_info("Calculating network centrality scores")
  
  # Calculate compound network scores based on target centrality
  network_scores <- target_evidence %>%
    left_join(centrality_results %>% select(gene_symbol, composite_centrality, is_hub), 
             by = c("target_gene" = "gene_symbol")) %>%
    group_by(compound_name) %>%
    summarise(
      network_centrality_score = mean(composite_centrality, na.rm = TRUE),
      max_centrality = max(composite_centrality, na.rm = TRUE),
      targets_in_network = sum(!is.na(composite_centrality)),
      .groups = "drop"
    ) %>%
    # Handle compounds with no network targets
    mutate(
      network_centrality_score = ifelse(is.na(network_centrality_score), 0, network_centrality_score),
      max_centrality = ifelse(is.na(max_centrality), 0, max_centrality)
    ) %>%
    # Normalize to 0-1 scale
    mutate(
      network_centrality_score_norm = ifelse(max(network_centrality_score, na.rm = TRUE) > 0,
        (network_centrality_score - min(network_centrality_score, na.rm = TRUE)) / 
        (max(network_centrality_score, na.rm = TRUE) - min(network_centrality_score, na.rm = TRUE)),
        0
      )
    )
  
  return(network_scores)
}

# Calculate ADMET scores
calculate_admet_scores <- function(admet_results) {
  log_info("Calculating ADMET scores")
  
  admet_scores <- admet_results %>%
    mutate(
      # Convert categorical to numeric
      herg_score = case_when(
        herg_liability == "low" ~ 1.0,
        herg_liability == "medium" ~ 0.5,
        herg_liability == "high" ~ 0.0,
        TRUE ~ 0.5
      ),
      hepatotox_score = case_when(
        hepatotoxicity_risk == "low" ~ 1.0,
        hepatotoxicity_risk == "medium" ~ 0.5,
        hepatotoxicity_risk == "high" ~ 0.0,
        TRUE ~ 0.5
      ),
      # Normalize numeric ADMET properties
      bioavailability_norm = pmax(0, pmin(1, oral_bioavailability)),
      permeability_norm = pmax(0, (caco2_permeability + 6) / 3),  # Scale -6 to -3 -> 0 to 1
      bbb_norm = 1 - pmax(0, pmin(1, (bbb_permeability + 2) / 2.5)),  # Lower BBB better for space
      solubility_norm = pmax(0, (solubility + 5) / 4),  # Scale -5 to -1 -> 0 to 1
      druglikeness_norm = pmax(0, pmin(1, drug_likeness)),
      # Calculate composite ADMET score
      admet_composite_score = (
        bioavailability_norm * 0.25 +
        permeability_norm * 0.15 +
        bbb_norm * 0.15 +
        herg_score * 0.15 +
        hepatotox_score * 0.15 +
        druglikeness_norm * 0.1 +
        solubility_norm * 0.05
      )
    ) %>%
    select(compound_name, admet_composite_score, bioavailability_norm, permeability_norm,
           bbb_norm, herg_score, hepatotox_score, druglikeness_norm, solubility_norm)
  
  return(admet_scores)
}

# Integrate all scores and prioritize
integrate_and_prioritize <- function(connectivity_norm, target_scores, network_scores, admet_scores, config) {
  log_info("Integrating scores and prioritizing compounds")
  
  weights <- config$prioritization
  
  # Start with connectivity results as base
  integrated_scores <- connectivity_norm %>%
    select(compound_name, connectivity_score_weighted) %>%
    # Join target evidence scores
    left_join(target_scores %>% select(compound_name, target_evidence_score_norm, n_targets, 
                                      n_hub_targets, pathways), 
             by = "compound_name") %>%
    # Join network scores
    left_join(network_scores %>% select(compound_name, network_centrality_score_norm, 
                                       targets_in_network), 
             by = "compound_name") %>%
    # Join ADMET scores
    left_join(admet_scores %>% select(compound_name, admet_composite_score), 
             by = "compound_name") %>%
    # Handle missing values
    mutate(
      connectivity_score_weighted = ifelse(is.na(connectivity_score_weighted), 0, connectivity_score_weighted),
      target_evidence_score_norm = ifelse(is.na(target_evidence_score_norm), 0, target_evidence_score_norm),
      network_centrality_score_norm = ifelse(is.na(network_centrality_score_norm), 0, network_centrality_score_norm),
      admet_composite_score = ifelse(is.na(admet_composite_score), 0.5, admet_composite_score),
      n_targets = ifelse(is.na(n_targets), 0, n_targets),
      n_hub_targets = ifelse(is.na(n_hub_targets), 0, n_hub_targets),
      targets_in_network = ifelse(is.na(targets_in_network), 0, targets_in_network),
      pathways = ifelse(is.na(pathways), "", pathways)
    ) %>%
    # Calculate composite prioritization score
    mutate(
      composite_score = (
        connectivity_score_weighted * weights$connectivity_weight +
        target_evidence_score_norm * weights$target_evidence_weight +
        network_centrality_score_norm * weights$network_centrality_weight +
        admet_composite_score * weights$admet_score_weight
      ),
      # Add rank
      rank = rank(desc(composite_score), ties.method = "min")
    ) %>%
    # Filter by minimum composite score
    filter(composite_score >= weights$min_composite_score) %>%
    # Sort by composite score
    arrange(desc(composite_score))
  
  log_info(paste("Prioritized", nrow(integrated_scores), "compounds above threshold"))
  
  return(integrated_scores)
}

# Create prioritization visualizations
create_prioritization_plots <- function(integrated_scores, config) {
  log_info("Creating prioritization visualizations")
  
  # Create output directory
  dir.create("results/prioritization", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Score distribution plot
  create_score_distribution_plot(integrated_scores)
  
  # 2. Score correlation plot
  create_score_correlation_plot(integrated_scores)
  
  # 3. Top compounds radar plot
  create_radar_plot(integrated_scores)
  
  # 4. Score heatmap
  create_score_heatmap(integrated_scores)
  
  # 5. Ranking comparison plot
  create_ranking_comparison_plot(integrated_scores)
}

# Create score distribution plot
create_score_distribution_plot <- function(integrated_scores) {
  log_info("Creating score distribution plot")
  
  # Reshape data for plotting
  score_cols <- c("connectivity_score_weighted", "target_evidence_score_norm", 
                 "network_centrality_score_norm", "admet_composite_score", "composite_score")
  
  score_long <- integrated_scores %>%
    select(compound_name, all_of(score_cols)) %>%
    tidyr::pivot_longer(cols = all_of(score_cols), names_to = "score_type", values_to = "score") %>%
    mutate(
      score_type = case_when(
        score_type == "connectivity_score_weighted" ~ "Connectivity",
        score_type == "target_evidence_score_norm" ~ "Target Evidence",
        score_type == "network_centrality_score_norm" ~ "Network Centrality",
        score_type == "admet_composite_score" ~ "ADMET",
        score_type == "composite_score" ~ "Composite",
        TRUE ~ score_type
      ),
      score_type = factor(score_type, levels = c("Connectivity", "Target Evidence", 
                                                "Network Centrality", "ADMET", "Composite"))
    )
  
  p <- ggplot(score_long, aes(x = score_type, y = score, fill = score_type)) +
    geom_boxplot(alpha = 0.7) +
    geom_jitter(width = 0.2, alpha = 0.5) +
    scale_fill_brewer(type = "qual", palette = "Set2") +
    labs(
      title = "Distribution of Prioritization Scores",
      x = "Score Type",
      y = "Normalized Score",
      fill = "Score Type"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none"
    )
  
  ggsave("results/prioritization/score_distribution.png", p, width = 10, height = 6, dpi = 300)
}

# Create score correlation plot
create_score_correlation_plot <- function(integrated_scores) {
  log_info("Creating score correlation plot")
  
  score_cols <- c("connectivity_score_weighted", "target_evidence_score_norm", 
                 "network_centrality_score_norm", "admet_composite_score")
  
  score_matrix <- as.matrix(integrated_scores[, score_cols])
  colnames(score_matrix) <- c("Connectivity", "Target Evidence", "Network Centrality", "ADMET")
  
  # Calculate correlation
  cor_matrix <- cor(score_matrix, use = "complete.obs")
  
  # Create correlation plot
  png("results/prioritization/score_correlations.png", width = 8, height = 8, units = "in", res = 300)
  corrplot(cor_matrix, 
           method = "color",
           type = "upper",
           order = "hclust",
           tl.cex = 1.2,
           tl.col = "black",
           addCoef.col = "black",
           number.cex = 1.0,
           title = "Score Correlations",
           mar = c(0, 0, 2, 0))
  dev.off()
}

# Create radar plot for top compounds
create_radar_plot <- function(integrated_scores) {
  log_info("Creating radar plot for top compounds")
  
  # Get top 5 compounds
  top_compounds <- integrated_scores %>%
    head(5)
  
  if (nrow(top_compounds) > 0) {
    # Prepare data for radar plot
    radar_data <- top_compounds %>%
      select(compound_name, connectivity_score_weighted, target_evidence_score_norm, 
             network_centrality_score_norm, admet_composite_score) %>%
      rename(
        Connectivity = connectivity_score_weighted,
        `Target Evidence` = target_evidence_score_norm,
        `Network Centrality` = network_centrality_score_norm,
        ADMET = admet_composite_score
      )
    
    # Create radar plot using ggplot2
    library(ggradar)
    
    tryCatch({
      p <- ggradar(radar_data,
                   values.radar = c("0", "0.5", "1"),
                   grid.min = 0,
                   grid.mid = 0.5,
                   grid.max = 1,
                   group.line.width = 1.5,
                   group.point.size = 3,
                   grid.label.size = 4,
                   axis.label.size = 4,
                   legend.text.size = 10) +
        labs(title = "Top 5 Compounds - Multi-criteria Scores") +
        theme(plot.title = element_text(size = 14, hjust = 0.5))
      
      ggsave("results/prioritization/top_compounds_radar.png", p, width = 10, height = 8, dpi = 300)
    }, error = function(e) {
      log_warning("ggradar not available, creating alternative visualization")
      create_alternative_radar_plot(radar_data)
    })
  }
}

# Create alternative radar plot
create_alternative_radar_plot <- function(radar_data) {
  # Convert to long format for polar plot
  radar_long <- radar_data %>%
    tidyr::pivot_longer(cols = -compound_name, names_to = "metric", values_to = "value") %>%
    mutate(
      angle = rep(seq(0, 2*pi - 2*pi/4, length.out = 4), nrow(radar_data)),
      x = value * cos(angle),
      y = value * sin(angle)
    )
  
  p <- ggplot(radar_long, aes(x = x, y = y, color = compound_name)) +
    geom_polygon(aes(fill = compound_name), alpha = 0.3) +
    geom_point(size = 3) +
    geom_text(aes(label = metric), 
              data = radar_long %>% filter(compound_name == radar_long$compound_name[1]),
              x = 1.1 * cos(unique(radar_long$angle)),
              y = 1.1 * sin(unique(radar_long$angle)),
              size = 3) +
    coord_fixed() +
    theme_void() +
    labs(title = "Top 5 Compounds - Multi-criteria Scores",
         color = "Compound",
         fill = "Compound")
  
  ggsave("results/prioritization/top_compounds_radar_alt.png", p, width = 10, height = 8, dpi = 300)
}

# Create score heatmap
create_score_heatmap <- function(integrated_scores) {
  log_info("Creating score heatmap")
  
  # Get top 20 compounds
  top_compounds <- integrated_scores %>%
    head(20)
  
  if (nrow(top_compounds) > 0) {
    # Prepare matrix for heatmap
    score_matrix <- as.matrix(top_compounds[, c("connectivity_score_weighted", 
                                               "target_evidence_score_norm",
                                               "network_centrality_score_norm", 
                                               "admet_composite_score")])
    rownames(score_matrix) <- top_compounds$compound_name
    colnames(score_matrix) <- c("Connectivity", "Target Evidence", "Network Centrality", "ADMET")
    
    # Create annotation
    annotation_row <- data.frame(
      Rank = top_compounds$rank,
      `Composite Score` = top_compounds$composite_score,
      row.names = top_compounds$compound_name,
      check.names = FALSE
    )
    
    # Create heatmap
    pheatmap(score_matrix,
             annotation_row = annotation_row,
             color = colorRampPalette(c("white", "red"))(100),
             cluster_rows = FALSE,
             cluster_cols = FALSE,
             show_rownames = TRUE,
             show_colnames = TRUE,
             main = "Top 20 Compounds - Prioritization Scores",
             filename = "results/prioritization/score_heatmap.png",
             width = 10, height = 12)
  }
}

# Create ranking comparison plot
create_ranking_comparison_plot <- function(integrated_scores) {
  log_info("Creating ranking comparison plot")
  
  # Get top 15 compounds
  top_compounds <- integrated_scores %>%
    head(15) %>%
    # Calculate individual rankings
    mutate(
      connectivity_rank = rank(desc(connectivity_score_weighted)),
      target_rank = rank(desc(target_evidence_score_norm)),
      network_rank = rank(desc(network_centrality_score_norm)),
      admet_rank = rank(desc(admet_composite_score))
    ) %>%
    select(compound_name, rank, connectivity_rank, target_rank, network_rank, admet_rank) %>%
    tidyr::pivot_longer(cols = ends_with("_rank"), names_to = "ranking_type", values_to = "rank_value") %>%
    mutate(
      ranking_type = case_when(
        ranking_type == "connectivity_rank" ~ "Connectivity",
        ranking_type == "target_rank" ~ "Target Evidence",
        ranking_type == "network_rank" ~ "Network Centrality",
        ranking_type == "admet_rank" ~ "ADMET",
        TRUE ~ ranking_type
      ),
      ranking_type = factor(ranking_type, levels = c("Connectivity", "Target Evidence", 
                                                    "Network Centrality", "ADMET"))
    )
  
  p <- ggplot(top_compounds, aes(x = ranking_type, y = rank_value, group = compound_name)) +
    geom_line(alpha = 0.6, color = "gray50") +
    geom_point(aes(color = compound_name), size = 3) +
    geom_text(aes(label = compound_name), 
              data = top_compounds %>% filter(ranking_type == "ADMET"),
              hjust = -0.1, size = 3) +
    scale_y_reverse() +
    scale_color_discrete(guide = "none") +
    labs(
      title = "Ranking Comparison Across Criteria",
      subtitle = "Top 15 compounds by composite score",
      x = "Ranking Criteria",
      y = "Rank (lower is better)"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(10, 100, 10, 10)
    )
  
  ggsave("results/prioritization/ranking_comparison.png", p, width = 12, height = 8, dpi = 300)
}

# Export prioritization results
export_prioritization_results <- function(integrated_scores, config) {
  log_info("Exporting prioritization results")
  
  # Create output directory
  dir.create("results/prioritization", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Export complete prioritization results
  write_csv(integrated_scores, "results/prioritization/drug_prioritization_complete.csv")
  
  # 2. Export top candidates
  top_candidates <- integrated_scores %>%
    head(20) %>%
    select(rank, compound_name, composite_score, connectivity_score_weighted,
           target_evidence_score_norm, network_centrality_score_norm, admet_composite_score,
           n_targets, n_hub_targets, targets_in_network, pathways)
  
  write_csv(top_candidates, "results/prioritization/top_drug_candidates.csv")
  
  # 3. Export prioritization summary
  summary_stats <- list(
    timestamp = Sys.time(),
    config = config$prioritization,
    total_compounds_evaluated = nrow(integrated_scores),
    compounds_above_threshold = nrow(integrated_scores),
    top_10_compounds = head(integrated_scores$compound_name, 10),
    score_statistics = list(
      mean_composite_score = mean(integrated_scores$composite_score, na.rm = TRUE),
      median_composite_score = median(integrated_scores$composite_score, na.rm = TRUE),
      max_composite_score = max(integrated_scores$composite_score, na.rm = TRUE),
      min_composite_score = min(integrated_scores$composite_score, na.rm = TRUE)
    ),
    criteria_contributions = list(
      connectivity_weight = config$prioritization$connectivity_weight,
      target_evidence_weight = config$prioritization$target_evidence_weight,
      network_centrality_weight = config$prioritization$network_centrality_weight,
      admet_score_weight = config$prioritization$admet_score_weight
    )
  )
  
  write_json(summary_stats, "results/prioritization/prioritization_summary.json", pretty = TRUE)
  
  # 4. Create drug candidate report
  create_candidate_report(top_candidates)
  
  log_info("Prioritization results exported to results/prioritization/")
  
  return(summary_stats)
}

# Create drug candidate report
create_candidate_report <- function(top_candidates) {
  log_info("Creating drug candidate report")
  
  # Create markdown report
  report_content <- c(
    "# Top Drug Candidates for Spaceflight Countermeasures",
    "",
    paste("Generated on:", Sys.Date()),
    "",
    "## Summary",
    "",
    paste("This report presents the top", nrow(top_candidates), 
          "drug candidates identified through multi-criteria prioritization for spaceflight countermeasures."),
    "",
    "## Methodology",
    "",
    "Compounds were prioritized based on four key criteria:",
    "- **Connectivity Score**: Reverse gene expression correlation with spaceflight signature",
    "- **Target Evidence**: Strength of evidence for targeting relevant pathways",
    "- **Network Centrality**: Targeting of hub genes in the interaction network",
    "- **ADMET Properties**: Drug-like properties and safety profile",
    "",
    "## Top Candidates",
    ""
  )
  
  # Add top candidates
  for (i in 1:min(10, nrow(top_candidates))) {
    candidate <- top_candidates[i, ]
    
    report_content <- c(report_content,
      paste("###", i, ".", candidate$compound_name),
      "",
      paste("- **Composite Score**:", round(candidate$composite_score, 3)),
      paste("- **Rank**:", candidate$rank),
      paste("- **Number of Targets**:", candidate$n_targets),
      paste("- **Hub Targets**:", candidate$n_hub_targets),
      paste("- **Pathways**:", str_trunc(candidate$pathways, 100)),
      ""
    )
  }
  
  # Write report
  writeLines(report_content, "results/prioritization/drug_candidate_report.md")
}

# Main execution function
main <- function() {
  log_info("Starting multi-criteria drug prioritization")
  
  # Load configuration
  config <- load_config()
  
  # Load all data sources
  connectivity_results <- load_connectivity_results()
  target_evidence <- load_target_evidence()
  centrality_results <- load_network_centrality()
  admet_results <- load_admet_results()
  
  # Process and normalize scores
  connectivity_normalized <- normalize_connectivity_scores(connectivity_results)
  target_scores <- calculate_target_evidence_scores(target_evidence, centrality_results)
  network_scores <- calculate_network_scores(target_evidence, centrality_results)
  admet_scores <- calculate_admet_scores(admet_results)
  
  # Integrate and prioritize
  integrated_scores <- integrate_and_prioritize(connectivity_normalized, target_scores, 
                                               network_scores, admet_scores, config)
  
  # Create visualizations
  if (nrow(integrated_scores) > 0) {
    create_prioritization_plots(integrated_scores, config)
  }
  
  # Export results
  summary_stats <- export_prioritization_results(integrated_scores, config)
  
  # Log summary
  log_info(paste("Drug prioritization complete:", summary_stats$total_compounds_evaluated, 
                "compounds evaluated"))
  log_info(paste("Top compound:", summary_stats$top_10_compounds[1]))
  log_info(paste("Mean composite score:", round(summary_stats$score_statistics$mean_composite_score, 3)))
}

# Run main function if script is executed directly
if (!interactive()) {
  main()
}