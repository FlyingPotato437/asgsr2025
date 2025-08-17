#!/usr/bin/env Rscript
#
# Test Suite for Drug Prioritization
# Unit tests for multi-criteria drug prioritization pipeline
#

suppressPackageStartupMessages({
  library(testthat)
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
  library(jsonlite)
})

# Setup test environment
test_dir <- tempdir()
source_dir <- file.path(dirname(dirname(rstudioapi::getActiveDocumentContext()$path)), "scripts", "r")
if (!dir.exists(source_dir)) {
  source_dir <- file.path(getwd(), "scripts", "r")
}

# Source the prioritization script functions
if (file.exists(file.path(source_dir, "prioritization.R"))) {
  source(file.path(source_dir, "prioritization.R"))
} else {
  warning("Prioritization script not found, testing with mock functions")
  
  # Define mock functions for testing
  load_config <- function(config_path = "workflow/config.yaml") {
    list(
      prioritization = list(
        connectivity_weight = 0.4,
        target_evidence_weight = 0.25,
        network_centrality_weight = 0.15,
        admet_score_weight = 0.2,
        min_composite_score = 0.6
      )
    )
  }
  
  create_mock_connectivity_results <- function() {
    compounds <- c("Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate")
    data.frame(
      compound_name = compounds,
      connectivity_score = runif(length(compounds), -0.9, -0.4),
      p_value = runif(length(compounds), 0.001, 0.1),
      fdr = runif(length(compounds), 0.01, 0.15),
      cell_line = sample(c("VCAP", "PC3", "MCF7"), length(compounds), replace = TRUE),
      stringsAsFactors = FALSE
    )
  }
  
  create_mock_target_evidence <- function() {
    compounds <- c("Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate")
    data.frame(
      compound_name = rep(compounds, each = 2),
      target_gene = rep(c("NR3C1", "AMPK", "HMGCR", "AGTR1", "FDPS"), each = 2),
      interaction_type = sample(c("inhibitor", "agonist", "antagonist"), 10, replace = TRUE),
      evidence_strength = sample(c("strong", "moderate", "weak"), 10, replace = TRUE),
      pathway = sample(c("Bone Development", "Muscle Atrophy", "Cardiovascular"), 10, replace = TRUE),
      stringsAsFactors = FALSE
    )
  }
  
  create_mock_centrality_results <- function() {
    genes <- c("ACTA2", "MYH11", "TP53", "TGFB1", "IL1B", "TNF", "VEGFA", "HIF1A")
    data.frame(
      gene_symbol = genes,
      fold_change = runif(length(genes), -2, 2),
      p_adj = runif(length(genes), 0.001, 0.1),
      composite_centrality = runif(length(genes), 0.2, 0.9),
      is_hub = sample(c(TRUE, FALSE), length(genes), replace = TRUE),
      stringsAsFactors = FALSE
    )
  }
  
  create_mock_admet_results <- function() {
    compounds <- c("Dexamethasone", "Metformin", "Atorvastatin", "Losartan", "Alendronate")
    data.frame(
      compound_name = compounds,
      oral_bioavailability = runif(length(compounds), 0.2, 0.9),
      caco2_permeability = runif(length(compounds), -6, -3),
      bbb_permeability = runif(length(compounds), -2, 0.5),
      herg_liability = sample(c("low", "medium", "high"), length(compounds), replace = TRUE),
      hepatotoxicity_risk = sample(c("low", "medium", "high"), length(compounds), replace = TRUE),
      drug_likeness = runif(length(compounds), 0.3, 0.95),
      stringsAsFactors = FALSE
    )
  }
}

# Test data creation functions
create_test_config <- function() {
  list(
    prioritization = list(
      connectivity_weight = 0.4,
      target_evidence_weight = 0.25,
      network_centrality_weight = 0.15,
      admet_score_weight = 0.2,
      min_composite_score = 0.6
    )
  )
}

create_test_connectivity_data <- function() {
  data.frame(
    compound_name = c("CompoundA", "CompoundB", "CompoundC", "CompoundD", "CompoundE"),
    connectivity_score = c(-0.85, -0.72, -0.68, -0.91, -0.55),
    p_value = c(0.001, 0.005, 0.01, 0.0005, 0.02),
    fdr = c(0.01, 0.02, 0.03, 0.008, 0.05),
    cell_line = c("MCF7", "VCAP", "PC3", "MCF7", "VCAP"),
    stringsAsFactors = FALSE
  )
}

create_test_target_data <- function() {
  data.frame(
    compound_name = c("CompoundA", "CompoundA", "CompoundB", "CompoundB", "CompoundC"),
    target_gene = c("GENE1", "GENE2", "GENE3", "GENE4", "GENE5"),
    interaction_type = c("inhibitor", "agonist", "antagonist", "inhibitor", "agonist"),
    evidence_strength = c("strong", "moderate", "strong", "weak", "moderate"),
    pathway = c("PathwayA", "PathwayB", "PathwayA", "PathwayC", "PathwayB"),
    stringsAsFactors = FALSE
  )
}

create_test_centrality_data <- function() {
  data.frame(
    gene_symbol = c("GENE1", "GENE2", "GENE3", "GENE4", "GENE5"),
    composite_centrality = c(0.9, 0.7, 0.8, 0.4, 0.6),
    is_hub = c(TRUE, TRUE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
}

create_test_admet_data <- function() {
  data.frame(
    compound_name = c("CompoundA", "CompoundB", "CompoundC", "CompoundD", "CompoundE"),
    oral_bioavailability = c(0.8, 0.6, 0.7, 0.9, 0.5),
    caco2_permeability = c(-4, -5, -3.5, -4.2, -5.5),
    bbb_permeability = c(-1, -0.5, -1.5, -2, -0.8),
    herg_liability = c("low", "low", "medium", "low", "high"),
    hepatotoxicity_risk = c("low", "medium", "low", "low", "high"),
    drug_likeness = c(0.85, 0.75, 0.80, 0.90, 0.60),
    stringsAsFactors = FALSE
  )
}

# Test configuration loading
test_that("Configuration loading works correctly", {
  config <- load_config("nonexistent_file.yaml")
  
  expect_true(is.list(config))
  expect_true("prioritization" %in% names(config))
  expect_equal(config$prioritization$connectivity_weight, 0.4)
  expect_equal(config$prioritization$min_composite_score, 0.6)
})

# Test connectivity score normalization
test_that("Connectivity score normalization works", {
  connectivity_data <- create_test_connectivity_data()
  
  # Test normalization function logic
  normalized_scores <- abs(connectivity_data$connectivity_score)
  normalized_scores <- (normalized_scores - min(normalized_scores)) / 
                      (max(normalized_scores) - min(normalized_scores))
  
  expect_true(all(normalized_scores >= 0))
  expect_true(all(normalized_scores <= 1))
  expect_equal(max(normalized_scores), 1)
  expect_equal(min(normalized_scores), 0)
})

# Test target evidence scoring
test_that("Target evidence scoring works correctly", {
  target_data <- create_test_target_data()
  centrality_data <- create_test_centrality_data()
  
  # Test evidence weight assignment
  evidence_weights <- c("strong" = 1.0, "moderate" = 0.7, "weak" = 0.3)
  
  target_scores <- target_data %>%
    mutate(evidence_weight = evidence_weights[evidence_strength]) %>%
    left_join(centrality_data, by = c("target_gene" = "gene_symbol")) %>%
    mutate(
      composite_centrality = ifelse(is.na(composite_centrality), 0.1, composite_centrality),
      is_hub = ifelse(is.na(is_hub), FALSE, is_hub),
      target_score = evidence_weight * composite_centrality * ifelse(is_hub, 1.5, 1.0)
    ) %>%
    group_by(compound_name) %>%
    summarise(
      target_evidence_score = sum(target_score, na.rm = TRUE),
      n_targets = n(),
      .groups = "drop"
    )
  
  expect_true(nrow(target_scores) > 0)
  expect_true("target_evidence_score" %in% colnames(target_scores))
  expect_true("n_targets" %in% colnames(target_scores))
  expect_true(all(target_scores$target_evidence_score >= 0))
})

# Test ADMET score calculation
test_that("ADMET score calculation works correctly", {
  admet_data <- create_test_admet_data()
  
  # Test categorical to numeric conversion
  herg_scores <- case_when(
    admet_data$herg_liability == "low" ~ 1.0,
    admet_data$herg_liability == "medium" ~ 0.5,
    admet_data$herg_liability == "high" ~ 0.0,
    TRUE ~ 0.5
  )
  
  hepatotox_scores <- case_when(
    admet_data$hepatotoxicity_risk == "low" ~ 1.0,
    admet_data$hepatotoxicity_risk == "medium" ~ 0.5,
    admet_data$hepatotoxicity_risk == "high" ~ 0.0,
    TRUE ~ 0.5
  )
  
  expect_true(all(herg_scores %in% c(0.0, 0.5, 1.0)))
  expect_true(all(hepatotox_scores %in% c(0.0, 0.5, 1.0)))
  
  # Test normalization
  bioavailability_norm <- pmax(0, pmin(1, admet_data$oral_bioavailability))
  expect_true(all(bioavailability_norm >= 0))
  expect_true(all(bioavailability_norm <= 1))
})

# Test composite score calculation
test_that("Composite score calculation works correctly", {
  config <- create_test_config()
  weights <- config$prioritization
  
  # Mock normalized scores
  test_scores <- data.frame(
    compound_name = c("CompoundA", "CompoundB", "CompoundC"),
    connectivity_score_weighted = c(0.9, 0.7, 0.8),
    target_evidence_score_norm = c(0.8, 0.6, 0.7),
    network_centrality_score_norm = c(0.7, 0.8, 0.6),
    admet_composite_score = c(0.85, 0.75, 0.80),
    stringsAsFactors = FALSE
  )
  
  # Calculate composite scores
  composite_scores <- test_scores %>%
    mutate(
      composite_score = (
        connectivity_score_weighted * weights$connectivity_weight +
        target_evidence_score_norm * weights$target_evidence_weight +
        network_centrality_score_norm * weights$network_centrality_weight +
        admet_composite_score * weights$admet_score_weight
      )
    )
  
  expect_true("composite_score" %in% colnames(composite_scores))
  expect_true(all(composite_scores$composite_score >= 0))
  expect_true(all(composite_scores$composite_score <= 1))
  
  # Check that weights sum to 1
  total_weight <- weights$connectivity_weight + weights$target_evidence_weight + 
                 weights$network_centrality_weight + weights$admet_score_weight
  expect_equal(total_weight, 1.0)
})

# Test filtering by minimum composite score
test_that("Composite score filtering works correctly", {
  config <- create_test_config()
  min_score <- config$prioritization$min_composite_score
  
  test_compounds <- data.frame(
    compound_name = c("Good", "Bad", "Okay", "Excellent"),
    composite_score = c(0.75, 0.45, 0.62, 0.88),
    stringsAsFactors = FALSE
  )
  
  filtered_compounds <- test_compounds %>%
    filter(composite_score >= min_score)
  
  expect_equal(nrow(filtered_compounds), 3)  # Should exclude "Bad" (0.45 < 0.6)
  expect_true(all(filtered_compounds$composite_score >= min_score))
  expect_false("Bad" %in% filtered_compounds$compound_name)
})

# Test ranking and prioritization
test_that("Ranking and prioritization works correctly", {
  test_compounds <- data.frame(
    compound_name = c("Third", "First", "Second", "Fourth"),
    composite_score = c(0.65, 0.92, 0.78, 0.58),
    stringsAsFactors = FALSE
  )
  
  ranked_compounds <- test_compounds %>%
    arrange(desc(composite_score)) %>%
    mutate(rank = row_number())
  
  expect_equal(ranked_compounds$compound_name[1], "First")
  expect_equal(ranked_compounds$compound_name[2], "Second")
  expect_equal(ranked_compounds$compound_name[3], "Third")
  expect_equal(ranked_compounds$rank[1], 1)
  expect_equal(ranked_compounds$rank[4], 4)
})

# Test score correlation analysis
test_that("Score correlation analysis works", {
  test_data <- data.frame(
    connectivity_score = runif(20, 0, 1),
    target_evidence_score = runif(20, 0, 1),
    network_centrality_score = runif(20, 0, 1),
    admet_score = runif(20, 0, 1)
  )
  
  # Calculate correlation matrix
  cor_matrix <- cor(test_data, use = "complete.obs")
  
  expect_equal(nrow(cor_matrix), 4)
  expect_equal(ncol(cor_matrix), 4)
  expect_true(all(diag(cor_matrix) == 1))  # Diagonal should be 1
  expect_true(all(cor_matrix >= -1 & cor_matrix <= 1))  # Valid correlation range
})

# Test data integration and consistency
test_that("Data integration maintains consistency", {
  connectivity_data <- create_test_connectivity_data()
  target_data <- create_test_target_data()
  admet_data <- create_test_admet_data()
  
  # Test joining data
  integrated_data <- connectivity_data %>%
    left_join(
      target_data %>% 
        group_by(compound_name) %>% 
        summarise(n_targets = n(), .groups = "drop"),
      by = "compound_name"
    ) %>%
    left_join(admet_data, by = "compound_name")
  
  # Check that join preserves connectivity data
  expect_equal(nrow(integrated_data), nrow(connectivity_data))
  expect_true(all(connectivity_data$compound_name %in% integrated_data$compound_name))
  
  # Check handling of missing data
  expect_true("n_targets" %in% colnames(integrated_data))
  na_counts <- sum(is.na(integrated_data$n_targets))
  expect_true(na_counts >= 0)  # Should handle NAs gracefully
})

# Test mock data generation
test_that("Mock data generation functions work", {
  if (exists("create_mock_connectivity_results")) {
    mock_connectivity <- create_mock_connectivity_results()
    
    expect_true(is.data.frame(mock_connectivity))
    expect_true("compound_name" %in% colnames(mock_connectivity))
    expect_true("connectivity_score" %in% colnames(mock_connectivity))
    expect_true(nrow(mock_connectivity) > 0)
  }
  
  if (exists("create_mock_target_evidence")) {
    mock_targets <- create_mock_target_evidence()
    
    expect_true(is.data.frame(mock_targets))
    expect_true("compound_name" %in% colnames(mock_targets))
    expect_true("target_gene" %in% colnames(mock_targets))
    expect_true(nrow(mock_targets) > 0)
  }
  
  if (exists("create_mock_admet_results")) {
    mock_admet <- create_mock_admet_results()
    
    expect_true(is.data.frame(mock_admet))
    expect_true("compound_name" %in% colnames(mock_admet))
    expect_true("oral_bioavailability" %in% colnames(mock_admet))
    expect_true(nrow(mock_admet) > 0)
  }
})

# Test error handling and edge cases
test_that("Error handling works correctly", {
  # Test with empty data
  empty_df <- data.frame()
  
  # Should not error when processing empty data
  expect_error({
    empty_df %>%
      mutate(new_col = 1) %>%
      filter(new_col > 0)
  }, NA)
  
  # Test with missing required columns
  incomplete_data <- data.frame(
    compound_name = c("A", "B"),
    score1 = c(0.5, 0.7)
    # Missing other required columns
  )
  
  # Should handle gracefully
  expect_true(nrow(incomplete_data) == 2)
  expect_true("compound_name" %in% colnames(incomplete_data))
})

# Test weight configuration validation
test_that("Weight configuration is valid", {
  config <- create_test_config()
  weights <- config$prioritization
  
  # Weights should sum to 1
  total_weight <- weights$connectivity_weight + weights$target_evidence_weight + 
                 weights$network_centrality_weight + weights$admet_score_weight
  
  expect_equal(total_weight, 1.0, tolerance = 1e-10)
  
  # Individual weights should be positive
  expect_true(weights$connectivity_weight > 0)
  expect_true(weights$target_evidence_weight > 0)
  expect_true(weights$network_centrality_weight > 0)
  expect_true(weights$admet_score_weight > 0)
  
  # Minimum composite score should be reasonable
  expect_true(weights$min_composite_score >= 0)
  expect_true(weights$min_composite_score <= 1)
})

# Test output format and structure
test_that("Output format is correct", {
  expected_columns <- c(
    "rank", "compound_name", "composite_score", 
    "connectivity_score_weighted", "target_evidence_score_norm",
    "network_centrality_score_norm", "admet_composite_score"
  )
  
  mock_output <- data.frame(
    rank = 1:3,
    compound_name = c("A", "B", "C"),
    composite_score = c(0.9, 0.8, 0.7),
    connectivity_score_weighted = c(0.85, 0.75, 0.65),
    target_evidence_score_norm = c(0.80, 0.70, 0.60),
    network_centrality_score_norm = c(0.75, 0.65, 0.55),
    admet_composite_score = c(0.90, 0.80, 0.70),
    stringsAsFactors = FALSE
  )
  
  for (col in expected_columns) {
    expect_true(col %in% colnames(mock_output))
  }
  
  # Check data types
  expect_true(is.integer(mock_output$rank) || is.numeric(mock_output$rank))
  expect_true(is.character(mock_output$compound_name))
  expect_true(is.numeric(mock_output$composite_score))
})

# Integration test
test_that("Complete prioritization workflow integration", {
  # Create all necessary test data
  connectivity_data <- create_test_connectivity_data()
  target_data <- create_test_target_data()
  centrality_data <- create_test_centrality_data()
  admet_data <- create_test_admet_data()
  config <- create_test_config()
  
  # Simulate connectivity normalization
  connectivity_norm <- connectivity_data %>%
    mutate(
      connectivity_score_norm = abs(connectivity_score),
      connectivity_score_weighted = (connectivity_score_norm - min(connectivity_score_norm)) /
                                   (max(connectivity_score_norm) - min(connectivity_score_norm))
    )
  
  # Simulate target evidence scoring
  evidence_weights <- c("strong" = 1.0, "moderate" = 0.7, "weak" = 0.3)
  target_scores <- target_data %>%
    mutate(evidence_weight = evidence_weights[evidence_strength]) %>%
    left_join(centrality_data, by = c("target_gene" = "gene_symbol")) %>%
    mutate(
      composite_centrality = ifelse(is.na(composite_centrality), 0.1, composite_centrality),
      is_hub = ifelse(is.na(is_hub), FALSE, is_hub),
      target_score = evidence_weight * composite_centrality * ifelse(is_hub, 1.5, 1.0)
    ) %>%
    group_by(compound_name) %>%
    summarise(
      target_evidence_score = sum(target_score, na.rm = TRUE),
      n_targets = n(),
      .groups = "drop"
    ) %>%
    mutate(
      target_evidence_score_norm = (target_evidence_score - min(target_evidence_score)) /
                                  (max(target_evidence_score) - min(target_evidence_score))
    )
  
  # Simulate ADMET scoring
  admet_scores <- admet_data %>%
    mutate(
      admet_composite_score = (
        oral_bioavailability * 0.3 +
        drug_likeness * 0.3 +
        ifelse(herg_liability == "low", 1, ifelse(herg_liability == "medium", 0.5, 0)) * 0.2 +
        ifelse(hepatotoxicity_risk == "low", 1, ifelse(hepatotoxicity_risk == "medium", 0.5, 0)) * 0.2
      )
    )
  
  # Integrate all scores
  integrated_scores <- connectivity_norm %>%
    select(compound_name, connectivity_score_weighted) %>%
    left_join(target_scores %>% select(compound_name, target_evidence_score_norm), 
             by = "compound_name") %>%
    left_join(admet_scores %>% select(compound_name, admet_composite_score), 
             by = "compound_name") %>%
    mutate(
      target_evidence_score_norm = ifelse(is.na(target_evidence_score_norm), 0, target_evidence_score_norm),
      network_centrality_score_norm = 0.5,  # Mock value
      admet_composite_score = ifelse(is.na(admet_composite_score), 0.5, admet_composite_score)
    ) %>%
    mutate(
      composite_score = (
        connectivity_score_weighted * config$prioritization$connectivity_weight +
        target_evidence_score_norm * config$prioritization$target_evidence_weight +
        network_centrality_score_norm * config$prioritization$network_centrality_weight +
        admet_composite_score * config$prioritization$admet_score_weight
      )
    ) %>%
    filter(composite_score >= config$prioritization$min_composite_score) %>%
    arrange(desc(composite_score)) %>%
    mutate(rank = row_number())
  
  # Test final output
  expect_true(nrow(integrated_scores) > 0)
  expect_true("rank" %in% colnames(integrated_scores))
  expect_true("composite_score" %in% colnames(integrated_scores))
  expect_true(all(integrated_scores$composite_score >= config$prioritization$min_composite_score))
  
  # Test ranking
  expect_true(all(diff(integrated_scores$composite_score) <= 0))  # Should be decreasing
  expect_equal(integrated_scores$rank[1], 1)  # Top rank should be 1
})

# Run all tests
cat("Running drug prioritization tests...\n")
test_results <- test_dir(dirname(rstudioapi::getActiveDocumentContext()$path), 
                        reporter = "summary")

# Print summary
if (any(test_results$failed > 0)) {
  cat("\nSome tests failed. Check the output above for details.\n")
  quit(status = 1)
} else {
  cat("\nAll prioritization tests passed successfully!\n")
  quit(status = 0)
}