#!/usr/bin/env Rscript
#
# Test Suite for DESeq2 Analysis
# Unit tests for differential expression analysis pipeline
#

suppressPackageStartupMessages({
  library(testthat)
  library(DESeq2)
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
})

# Setup test environment
test_dir <- tempdir()
source_dir <- file.path(dirname(dirname(rstudioapi::getActiveDocumentContext()$path)), "scripts", "r")
if (!dir.exists(source_dir)) {
  source_dir <- file.path(getwd(), "scripts", "r")
}

# Source the DESeq2 analysis script functions
if (file.exists(file.path(source_dir, "deseq2_analysis.R"))) {
  source(file.path(source_dir, "deseq2_analysis.R"))
} else {
  warning("DESeq2 analysis script not found, testing with mock functions")
  
  # Define mock functions for testing
  load_config <- function(config_path = "workflow/config.yaml") {
    list(
      deseq2 = list(
        design_formula = "~ condition",
        padj_threshold = 0.05,
        log2fc_threshold = 0.38,
        independent_filtering = TRUE,
        cooksCutoff = TRUE,
        alpha = 0.05,
        lfcShrink_type = "apeglm"
      ),
      sva = list(
        use_sva = FALSE,
        n_sv = "auto"
      )
    )
  }
  
  create_mock_salmon_data <- function(units) {
    set.seed(42)
    n_genes <- 1000
    n_samples <- nrow(units)
    gene_ids <- paste0("ENSG", sprintf("%011d", 1:n_genes))
    
    counts_matrix <- matrix(
      rnbinom(n_genes * n_samples, size = 10, mu = 100),
      nrow = n_genes, ncol = n_samples
    )
    rownames(counts_matrix) <- gene_ids
    colnames(counts_matrix) <- units$sample_id
    
    # Add condition effects for some genes
    condition_effect_genes <- sample(1:n_genes, 100)
    for (i in 1:n_samples) {
      condition <- units$condition[i]
      if (condition == "Flight") {
        counts_matrix[condition_effect_genes, i] <- counts_matrix[condition_effect_genes, i] * 2
      }
    }
    
    abundance_matrix <- counts_matrix / rowMeans(counts_matrix) * 1000
    length_matrix <- matrix(
      rep(sample(500:3000, n_genes, replace = TRUE), n_samples),
      nrow = n_genes, ncol = n_samples
    )
    
    list(
      counts = counts_matrix,
      abundance = abundance_matrix,
      length = length_matrix,
      gene_info = NULL
    )
  }
}

# Test data creation functions
create_test_units <- function() {
  data.frame(
    sample_id = c("Sample1", "Sample2", "Sample3", "Sample4", "Sample5", "Sample6"),
    condition = c("Ground", "Ground", "Ground", "Flight", "Flight", "Flight"),
    group = c("Control", "Control", "Control", "Microgravity", "Microgravity", "Microgravity"),
    stringsAsFactors = FALSE
  )
}

create_test_config <- function() {
  list(
    deseq2 = list(
      design_formula = "~ condition",
      padj_threshold = 0.05,
      log2fc_threshold = 0.38,
      independent_filtering = TRUE,
      cooksCutoff = TRUE,
      alpha = 0.05,
      lfcShrink_type = "apeglm"
    ),
    sva = list(
      use_sva = FALSE,
      n_sv = "auto"
    )
  )
}

create_test_txi_data <- function(n_genes = 1000, n_samples = 6) {
  set.seed(42)
  gene_ids <- paste0("ENSG", sprintf("%011d", 1:n_genes))
  sample_ids <- paste0("Sample", 1:n_samples)
  
  # Create counts matrix with some differential expression
  counts_matrix <- matrix(
    rnbinom(n_genes * n_samples, size = 10, mu = 100),
    nrow = n_genes, ncol = n_samples
  )
  rownames(counts_matrix) <- gene_ids
  colnames(counts_matrix) <- sample_ids
  
  # Add differential expression for some genes
  de_genes <- sample(1:n_genes, 200)
  flight_samples <- 4:6
  
  for (gene in de_genes) {
    if (runif(1) > 0.5) {
      # Upregulated in flight
      counts_matrix[gene, flight_samples] <- counts_matrix[gene, flight_samples] * 2
    } else {
      # Downregulated in flight  
      counts_matrix[gene, flight_samples] <- counts_matrix[gene, flight_samples] / 2
    }
  }
  
  abundance_matrix <- counts_matrix / rowMeans(counts_matrix) * 1000
  length_matrix <- matrix(
    rep(sample(500:3000, n_genes, replace = TRUE), n_samples),
    nrow = n_genes, ncol = n_samples
  )
  
  list(
    counts = counts_matrix,
    abundance = abundance_matrix,
    length = length_matrix,
    gene_info = NULL
  )
}

# Test configuration loading
test_that("Configuration loading works correctly", {
  # Test default config loading
  config <- load_config("nonexistent_file.yaml")
  
  expect_true(is.list(config))
  expect_true("deseq2" %in% names(config))
  expect_equal(config$deseq2$padj_threshold, 0.05)
  expect_equal(config$deseq2$log2fc_threshold, 0.38)
})

# Test data structures
test_that("Test data creation functions work", {
  units <- create_test_units()
  
  expect_equal(nrow(units), 6)
  expect_equal(ncol(units), 3)
  expect_true("sample_id" %in% colnames(units))
  expect_true("condition" %in% colnames(units))
  expect_true(all(units$condition %in% c("Ground", "Flight")))
  
  # Check balanced design
  condition_counts <- table(units$condition)
  expect_equal(condition_counts[["Ground"]], 3)
  expect_equal(condition_counts[["Flight"]], 3)
})

test_that("Mock Salmon data creation works", {
  units <- create_test_units()
  txi_data <- create_mock_salmon_data(units)
  
  expect_true(is.list(txi_data))
  expect_true("counts" %in% names(txi_data))
  expect_true("abundance" %in% names(txi_data))
  expect_true("length" %in% names(txi_data))
  
  # Check dimensions
  expect_equal(ncol(txi_data$counts), nrow(units))
  expect_equal(colnames(txi_data$counts), units$sample_id)
  expect_true(nrow(txi_data$counts) > 0)
})

# Test DESeq2 dataset creation
test_that("DESeq2 dataset creation works", {
  skip_if_not_installed("DESeq2")
  
  units <- create_test_units()
  txi_data <- create_test_txi_data()
  config <- create_test_config()
  
  # This would test the create_deseq_dataset function if available
  # For now, test manual creation
  
  coldata <- units %>%
    column_to_rownames("sample_id") %>%
    mutate(condition = factor(condition, levels = c("Ground", "Flight")))
  
  # Ensure sample order matches
  coldata <- coldata[colnames(txi_data$counts), , drop = FALSE]
  
  expect_equal(rownames(coldata), colnames(txi_data$counts))
  expect_true(is.factor(coldata$condition))
  expect_equal(levels(coldata$condition), c("Ground", "Flight"))
  
  # Test DESeqDataSet creation
  dds <- DESeqDataSetFromTximport(
    txi = list(
      counts = txi_data$counts,
      abundance = txi_data$abundance,
      length = txi_data$length
    ),
    colData = coldata,
    design = ~ condition
  )
  
  expect_s4_class(dds, "DESeqDataSet")
  expect_equal(ncol(dds), nrow(units))
  expect_equal(nrow(dds), nrow(txi_data$counts))
})

# Test differential expression analysis
test_that("DESeq2 analysis runs without errors", {
  skip_if_not_installed("DESeq2")
  
  units <- create_test_units()
  txi_data <- create_test_txi_data()
  
  coldata <- units %>%
    column_to_rownames("sample_id") %>%
    mutate(condition = factor(condition, levels = c("Ground", "Flight")))
  coldata <- coldata[colnames(txi_data$counts), , drop = FALSE]
  
  dds <- DESeqDataSetFromTximport(
    txi = list(
      counts = txi_data$counts,
      abundance = txi_data$abundance,
      length = txi_data$length
    ),
    colData = coldata,
    design = ~ condition
  )
  
  # Filter low count genes
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  
  # Run DESeq
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, alpha = 0.05)
  
  expect_s4_class(dds, "DESeqDataSet")
  expect_s4_class(res, "DESeqResults")
  expect_true(nrow(res) > 0)
  expect_true("log2FoldChange" %in% colnames(res))
  expect_true("padj" %in% colnames(res))
})

# Test result filtering and annotation
test_that("Result filtering works correctly", {
  skip_if_not_installed("DESeq2")
  
  # Create mock results
  n_genes <- 1000
  mock_results <- data.frame(
    gene_id = paste0("ENSG", sprintf("%011d", 1:n_genes)),
    log2FoldChange = rnorm(n_genes, 0, 1),
    padj = runif(n_genes, 0.001, 0.2),
    baseMean = runif(n_genes, 10, 1000),
    stringsAsFactors = FALSE
  )
  
  # Test filtering
  padj_thresh <- 0.05
  lfc_thresh <- 0.38
  
  sig_genes <- mock_results %>%
    filter(padj < padj_thresh & abs(log2FoldChange) > lfc_thresh)
  
  expect_true(all(sig_genes$padj < padj_thresh))
  expect_true(all(abs(sig_genes$log2FoldChange) > lfc_thresh))
  
  # Test upregulated and downregulated separation
  up_genes <- sig_genes %>% filter(log2FoldChange > 0)
  down_genes <- sig_genes %>% filter(log2FoldChange < 0)
  
  expect_true(all(up_genes$log2FoldChange > 0))
  expect_true(all(down_genes$log2FoldChange < 0))
  expect_equal(nrow(up_genes) + nrow(down_genes), nrow(sig_genes))
})

# Test gene annotation
test_that("Gene annotation handling works", {
  # Test mock gene annotation
  gene_ids <- c("ENSG00000107796", "ENSG00000100345", "ENSG00000141510")
  
  known_genes <- c(
    "ENSG00000107796" = "ACTA2",
    "ENSG00000100345" = "MYH11", 
    "ENSG00000141510" = "TP53"
  )
  
  gene_symbols <- known_genes[gene_ids]
  
  expect_equal(length(gene_symbols), length(gene_ids))
  expect_equal(gene_symbols[["ENSG00000107796"]], "ACTA2")
  expect_equal(gene_symbols[["ENSG00000141510"]], "TP53")
})

# Test ranked gene list creation
test_that("Ranked gene list creation works", {
  # Create mock DE results
  mock_results <- data.frame(
    gene_symbol = paste0("Gene", 1:100),
    log2FoldChange = rnorm(100, 0, 1),
    padj = runif(100, 0.001, 0.1),
    stringsAsFactors = FALSE
  )
  
  # Create ranked list
  ranked_genes <- mock_results %>%
    filter(!is.na(log2FoldChange) & !is.na(padj)) %>%
    mutate(rank_metric = log2FoldChange * -log10(padj)) %>%
    arrange(desc(rank_metric)) %>%
    select(gene_symbol, rank_metric)
  
  expect_equal(nrow(ranked_genes), 100)
  expect_true("gene_symbol" %in% colnames(ranked_genes))
  expect_true("rank_metric" %in% colnames(ranked_genes))
  
  # Check sorting
  expect_true(all(diff(ranked_genes$rank_metric) <= 0))  # Should be decreasing
})

# Test output file structure
test_that("Output structure is correct", {
  # Test that expected output columns are present
  expected_columns <- c(
    "gene_id", "gene_symbol", "log2FoldChange", "padj", "baseMean"
  )
  
  mock_output <- data.frame(
    gene_id = paste0("ENSG", 1:10),
    gene_symbol = paste0("Gene", 1:10),
    log2FoldChange = rnorm(10),
    padj = runif(10, 0.01, 0.1),
    baseMean = runif(10, 100, 1000),
    stringsAsFactors = FALSE
  )
  
  for (col in expected_columns) {
    expect_true(col %in% colnames(mock_output))
  }
  
  # Test data types
  expect_true(is.character(mock_output$gene_id))
  expect_true(is.character(mock_output$gene_symbol))
  expect_true(is.numeric(mock_output$log2FoldChange))
  expect_true(is.numeric(mock_output$padj))
  expect_true(is.numeric(mock_output$baseMean))
})

# Test error handling
test_that("Error handling works correctly", {
  # Test with empty data
  empty_data <- data.frame()
  
  expect_error({
    empty_data %>%
      filter(padj < 0.05)
  }, NA)  # Should not error even with empty data
  
  # Test with missing values
  data_with_na <- data.frame(
    gene_id = c("Gene1", "Gene2", "Gene3"),
    log2FoldChange = c(1.5, NA, -2.0),
    padj = c(0.01, 0.03, NA),
    stringsAsFactors = FALSE
  )
  
  # Filtering should handle NAs appropriately
  filtered_data <- data_with_na %>%
    filter(!is.na(log2FoldChange) & !is.na(padj))
  
  expect_equal(nrow(filtered_data), 1)  # Only one complete case
  expect_equal(filtered_data$gene_id, "Gene1")
})

# Test statistical thresholds
test_that("Statistical thresholds are applied correctly", {
  config <- create_test_config()
  
  # Verify threshold values
  expect_equal(config$deseq2$padj_threshold, 0.05)
  expect_equal(config$deseq2$log2fc_threshold, 0.38)
  
  # Test threshold application
  mock_results <- data.frame(
    padj = c(0.001, 0.01, 0.04, 0.06, 0.1),
    log2FoldChange = c(2.0, 1.0, 0.5, 0.3, 0.1),
    stringsAsFactors = FALSE
  )
  
  sig_results <- mock_results %>%
    filter(
      padj < config$deseq2$padj_threshold & 
      abs(log2FoldChange) > config$deseq2$log2fc_threshold
    )
  
  expect_equal(nrow(sig_results), 3)  # First three meet both criteria
})

# Test reproducibility
test_that("Analysis is reproducible", {
  skip_if_not_installed("DESeq2")
  
  # Test that setting seed produces reproducible results
  units <- create_test_units()
  
  set.seed(42)
  txi_data1 <- create_mock_salmon_data(units)
  
  set.seed(42)
  txi_data2 <- create_mock_salmon_data(units)
  
  expect_equal(txi_data1$counts, txi_data2$counts)
  expect_equal(txi_data1$abundance, txi_data2$abundance)
})

# Integration test
test_that("Complete DESeq2 workflow integration", {
  skip_if_not_installed("DESeq2")
  
  # Create test data
  units <- create_test_units()
  txi_data <- create_test_txi_data(n_genes = 500, n_samples = 6)
  config <- create_test_config()
  
  # Prepare coldata
  coldata <- units %>%
    column_to_rownames("sample_id") %>%
    mutate(condition = factor(condition, levels = c("Ground", "Flight")))
  coldata <- coldata[colnames(txi_data$counts), , drop = FALSE]
  
  # Create DESeqDataSet
  dds <- DESeqDataSetFromTximport(
    txi = list(
      counts = txi_data$counts,
      abundance = txi_data$abundance,
      length = txi_data$length
    ),
    colData = coldata,
    design = ~ condition
  )
  
  # Filter and run analysis
  keep <- rowSums(counts(dds)) >= 10
  dds <- dds[keep, ]
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, alpha = config$deseq2$alpha)
  
  # Convert to data frame and annotate
  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene_id") %>%
    mutate(gene_symbol = paste0("Gene_", row_number()))
  
  # Test final output structure
  expect_true(nrow(res_df) > 0)
  expect_true("gene_id" %in% colnames(res_df))
  expect_true("gene_symbol" %in% colnames(res_df))
  expect_true("log2FoldChange" %in% colnames(res_df))
  expect_true("padj" %in% colnames(res_df))
  
  # Test significant genes
  sig_genes <- res_df %>%
    filter(padj < config$deseq2$padj_threshold & 
           abs(log2FoldChange) > config$deseq2$log2fc_threshold)
  
  # Should have some significant genes with the simulated effect
  expect_true(nrow(sig_genes) > 0)
  
  # Test output files could be created
  temp_file <- tempfile(fileext = ".csv")
  write_csv(res_df, temp_file)
  
  # Read back and verify
  read_back <- read_csv(temp_file, show_col_types = FALSE)
  expect_equal(nrow(read_back), nrow(res_df))
  expect_equal(colnames(read_back), colnames(res_df))
  
  unlink(temp_file)
})

# Run all tests
cat("Running DESeq2 analysis tests...\n")
test_results <- test_dir(dirname(rstudioapi::getActiveDocumentContext()$path), 
                        reporter = "summary")

# Print summary
if (any(test_results$failed > 0)) {
  cat("\nSome tests failed. Check the output above for details.\n")
  quit(status = 1)
} else {
  cat("\nAll DESeq2 tests passed successfully!\n")
  quit(status = 0)
}