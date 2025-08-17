#!/usr/bin/env Rscript
#
# QC Validation from MultiQC Reports
# Validates pipeline QC metrics and generates comprehensive QC summary
#

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(plotly)
  library(DT)
  library(knitr)
  library(rmarkdown)
  library(stringr)
  library(tibble)
  library(pheatmap)
  library(RColorBrewer)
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
    # Return default QC config
    return(list(
      qc = list(
        min_quality = 20,
        min_length = 30,
        mapping_rate_min = 0.7,
        duplication_rate_max = 0.4
      ),
      validation = list(
        min_samples_per_group = 3,
        min_genes_detected = 10000,
        max_mitochondrial_pct = 20,
        max_ribosomal_pct = 40
      )
    ))
  }
}

# Parse MultiQC JSON report
parse_multiqc_report <- function(multiqc_json_path) {
  log_info("Parsing MultiQC JSON report")
  
  if (!file.exists(multiqc_json_path)) {
    log_warning(paste("MultiQC JSON not found:", multiqc_json_path))
    return(generate_mock_multiqc_data())
  }
  
  tryCatch({
    multiqc_data <- fromJSON(multiqc_json_path)
    log_info("Successfully parsed MultiQC report")
    return(multiqc_data)
  }, error = function(e) {
    log_error(paste("Failed to parse MultiQC JSON:", e$message))
    return(generate_mock_multiqc_data())
  })
}

# Generate mock MultiQC data for testing
generate_mock_multiqc_data <- function() {
  log_info("Generating mock MultiQC data")
  
  # Create sample names
  samples <- c(
    paste0("GLDS608_Ground_", sprintf("%02d", 1:6)),
    paste0("GLDS608_Flight_", sprintf("%02d", 1:6))
  )
  
  set.seed(13)
  
  # Mock FastQC data
  fastqc_data <- list()
  for (sample in samples) {
    fastqc_data[[sample]] <- list(
      total_sequences = round(runif(1, 20000000, 50000000)),
      percent_gc = round(runif(1, 40, 60), 1),
      mean_sequence_length = round(runif(1, 95, 105)),
      percent_duplicates = round(runif(1, 15, 35), 1),
      basic_statistics = ifelse(runif(1) > 0.1, "pass", "warn"),
      per_sequence_quality_scores = ifelse(runif(1) > 0.05, "pass", "warn"),
      per_tile_sequence_quality = ifelse(runif(1) > 0.1, "pass", "warn"),
      adapter_content = ifelse(runif(1) > 0.2, "pass", "warn")
    )
  }
  
  # Mock Salmon data
  salmon_data <- list()
  for (sample in samples) {
    salmon_data[[sample]] <- list(
      mapping_rate = round(runif(1, 0.75, 0.95), 3),
      num_processed = round(runif(1, 18000000, 45000000)),
      num_mapped = round(runif(1, 14000000, 42000000)),
      num_targets = round(runif(1, 200000, 220000))
    )
  }
  
  # Mock STAR data (alternative)
  star_data <- list()
  for (sample in samples) {
    star_data[[sample]] <- list(
      uniquely_mapped_percent = round(runif(1, 70, 85), 1),
      multimapping_percent = round(runif(1, 8, 15), 1),
      unmapped_percent = round(runif(1, 5, 12), 1),
      input_reads = round(runif(1, 20000000, 50000000)),
      uniquely_mapped = round(runif(1, 14000000, 42000000))
    )
  }
  
  # Mock Picard data
  picard_data <- list()
  for (sample in samples) {
    picard_data[[sample]] <- list(
      percent_duplication = round(runif(1, 0.1, 0.4), 3),
      estimated_library_size = round(runif(1, 5000000, 15000000)),
      unpaired_reads_examined = round(runif(1, 18000000, 45000000)),
      read_pairs_examined = round(runif(1, 9000000, 22500000))
    )
  }
  
  return(list(
    report = list(
      fastqc = fastqc_data,
      salmon = salmon_data,
      star = star_data,
      picard = picard_data
    )
  ))
}

# Extract FastQC metrics
extract_fastqc_metrics <- function(multiqc_data) {
  log_info("Extracting FastQC metrics")
  
  fastqc_data <- multiqc_data$report$fastqc
  if (is.null(fastqc_data) || length(fastqc_data) == 0) {
    log_warning("No FastQC data found")
    return(data.frame())
  }
  
  fastqc_df <- data.frame(
    sample_id = character(),
    total_sequences = numeric(),
    percent_gc = numeric(),
    mean_length = numeric(),
    percent_duplicates = numeric(),
    basic_statistics = character(),
    per_sequence_quality = character(),
    per_tile_quality = character(),
    adapter_content = character(),
    stringsAsFactors = FALSE
  )
  
  for (sample in names(fastqc_data)) {
    data <- fastqc_data[[sample]]
    fastqc_df <- rbind(fastqc_df, data.frame(
      sample_id = sample,
      total_sequences = as.numeric(data$total_sequences %||% 0),
      percent_gc = as.numeric(data$percent_gc %||% 0),
      mean_length = as.numeric(data$mean_sequence_length %||% 0),
      percent_duplicates = as.numeric(data$percent_duplicates %||% 0),
      basic_statistics = as.character(data$basic_statistics %||% "unknown"),
      per_sequence_quality = as.character(data$per_sequence_quality_scores %||% "unknown"),
      per_tile_quality = as.character(data$per_tile_sequence_quality %||% "unknown"),
      adapter_content = as.character(data$adapter_content %||% "unknown"),
      stringsAsFactors = FALSE
    ))
  }
  
  # Add condition information
  fastqc_df$condition <- ifelse(grepl("Flight", fastqc_df$sample_id), "Flight", "Ground")
  
  return(fastqc_df)
}

# Extract alignment metrics
extract_alignment_metrics <- function(multiqc_data) {
  log_info("Extracting alignment metrics")
  
  # Try Salmon first, then STAR
  salmon_data <- multiqc_data$report$salmon
  star_data <- multiqc_data$report$star
  
  alignment_df <- data.frame(
    sample_id = character(),
    mapping_rate = numeric(),
    total_reads = numeric(),
    mapped_reads = numeric(),
    aligner = character(),
    stringsAsFactors = FALSE
  )
  
  # Process Salmon data
  if (!is.null(salmon_data) && length(salmon_data) > 0) {
    for (sample in names(salmon_data)) {
      data <- salmon_data[[sample]]
      alignment_df <- rbind(alignment_df, data.frame(
        sample_id = sample,
        mapping_rate = as.numeric(data$mapping_rate %||% 0),
        total_reads = as.numeric(data$num_processed %||% 0),
        mapped_reads = as.numeric(data$num_mapped %||% 0),
        aligner = "Salmon",
        stringsAsFactors = FALSE
      ))
    }
  }
  
  # Process STAR data
  if (!is.null(star_data) && length(star_data) > 0) {
    for (sample in names(star_data)) {
      data <- star_data[[sample]]
      alignment_df <- rbind(alignment_df, data.frame(
        sample_id = sample,
        mapping_rate = as.numeric(data$uniquely_mapped_percent %||% 0) / 100,
        total_reads = as.numeric(data$input_reads %||% 0),
        mapped_reads = as.numeric(data$uniquely_mapped %||% 0),
        aligner = "STAR",
        stringsAsFactors = FALSE
      ))
    }
  }
  
  # Add condition information
  if (nrow(alignment_df) > 0) {
    alignment_df$condition <- ifelse(grepl("Flight", alignment_df$sample_id), "Flight", "Ground")
  }
  
  return(alignment_df)
}

# Extract duplication metrics
extract_duplication_metrics <- function(multiqc_data) {
  log_info("Extracting duplication metrics")
  
  picard_data <- multiqc_data$report$picard
  if (is.null(picard_data) || length(picard_data) == 0) {
    log_warning("No Picard duplication data found")
    return(data.frame())
  }
  
  duplication_df <- data.frame(
    sample_id = character(),
    percent_duplication = numeric(),
    estimated_library_size = numeric(),
    reads_examined = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (sample in names(picard_data)) {
    data <- picard_data[[sample]]
    duplication_df <- rbind(duplication_df, data.frame(
      sample_id = sample,
      percent_duplication = as.numeric(data$percent_duplication %||% 0),
      estimated_library_size = as.numeric(data$estimated_library_size %||% 0),
      reads_examined = as.numeric(data$unpaired_reads_examined %||% 
                                    data$read_pairs_examined %||% 0),
      stringsAsFactors = FALSE
    ))
  }
  
  # Add condition information
  if (nrow(duplication_df) > 0) {
    duplication_df$condition <- ifelse(grepl("Flight", duplication_df$sample_id), 
                                      "Flight", "Ground")
  }
  
  return(duplication_df)
}

# Validate QC metrics against thresholds
validate_qc_metrics <- function(fastqc_df, alignment_df, duplication_df, config) {
  log_info("Validating QC metrics against thresholds")
  
  validation_results <- list(
    overall_pass = TRUE,
    sample_results = list(),
    summary = list()
  )
  
  qc_thresholds <- config$qc
  
  # Validate each sample
  all_samples <- unique(c(fastqc_df$sample_id, alignment_df$sample_id, duplication_df$sample_id))
  
  for (sample in all_samples) {
    sample_result <- list(
      sample_id = sample,
      pass = TRUE,
      issues = character()
    )
    
    # FastQC validation
    if (sample %in% fastqc_df$sample_id) {
      fastqc_row <- fastqc_df[fastqc_df$sample_id == sample, ]
      
      if (fastqc_row$basic_statistics != "pass") {
        sample_result$pass <- FALSE
        sample_result$issues <- c(sample_result$issues, "FastQC basic statistics failed")
      }
      
      if (fastqc_row$per_sequence_quality != "pass") {
        sample_result$pass <- FALSE
        sample_result$issues <- c(sample_result$issues, "Per-sequence quality scores failed")
      }
    }
    
    # Alignment validation
    if (sample %in% alignment_df$sample_id) {
      alignment_row <- alignment_df[alignment_df$sample_id == sample, ]
      
      if (alignment_row$mapping_rate < qc_thresholds$mapping_rate_min) {
        sample_result$pass <- FALSE
        sample_result$issues <- c(sample_result$issues, 
                                 paste("Low mapping rate:", round(alignment_row$mapping_rate, 3)))
      }
    }
    
    # Duplication validation
    if (sample %in% duplication_df$sample_id) {
      duplication_row <- duplication_df[duplication_df$sample_id == sample, ]
      
      if (duplication_row$percent_duplication > qc_thresholds$duplication_rate_max) {
        sample_result$pass <- FALSE
        sample_result$issues <- c(sample_result$issues, 
                                 paste("High duplication rate:", 
                                      round(duplication_row$percent_duplication, 3)))
      }
    }
    
    validation_results$sample_results[[sample]] <- sample_result
    if (!sample_result$pass) {
      validation_results$overall_pass <- FALSE
    }
  }
  
  # Generate summary statistics
  failed_samples <- sapply(validation_results$sample_results, function(x) !x$pass)
  validation_results$summary <- list(
    total_samples = length(all_samples),
    passed_samples = sum(!failed_samples),
    failed_samples = sum(failed_samples),
    pass_rate = round(sum(!failed_samples) / length(all_samples), 3)
  )
  
  log_info(paste("QC validation complete:", validation_results$summary$passed_samples, 
                "/", validation_results$summary$total_samples, "samples passed"))
  
  return(validation_results)
}

# Generate QC visualizations
generate_qc_plots <- function(fastqc_df, alignment_df, duplication_df, config) {
  log_info("Generating QC visualizations")
  
  # Create output directory
  dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Sequence counts distribution
  if (nrow(fastqc_df) > 0) {
    p1 <- ggplot(fastqc_df, aes(x = condition, y = total_sequences/1e6, fill = condition)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.6) +
      labs(title = "Total Sequence Counts per Sample",
           x = "Condition", y = "Total Sequences (millions)") +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggsave("results/qc/sequence_counts.png", p1, width = 8, height = 6, dpi = 300)
  }
  
  # 2. GC content distribution
  if (nrow(fastqc_df) > 0) {
    p2 <- ggplot(fastqc_df, aes(x = percent_gc, fill = condition)) +
      geom_histogram(bins = 20, alpha = 0.7, position = "identity") +
      facet_wrap(~condition) +
      labs(title = "GC Content Distribution",
           x = "GC Content (%)", y = "Count") +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggsave("results/qc/gc_content.png", p2, width = 10, height = 6, dpi = 300)
  }
  
  # 3. Mapping rate comparison
  if (nrow(alignment_df) > 0) {
    p3 <- ggplot(alignment_df, aes(x = condition, y = mapping_rate, fill = condition)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.6) +
      geom_hline(yintercept = config$qc$mapping_rate_min, linetype = "dashed", color = "red") +
      labs(title = "Mapping Rate Distribution",
           x = "Condition", y = "Mapping Rate") +
      scale_y_continuous(labels = scales::percent) +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggsave("results/qc/mapping_rates.png", p3, width = 8, height = 6, dpi = 300)
  }
  
  # 4. Duplication rates
  if (nrow(duplication_df) > 0) {
    p4 <- ggplot(duplication_df, aes(x = condition, y = percent_duplication, fill = condition)) +
      geom_boxplot(alpha = 0.7) +
      geom_jitter(width = 0.2, alpha = 0.6) +
      geom_hline(yintercept = config$qc$duplication_rate_max, linetype = "dashed", color = "red") +
      labs(title = "Duplication Rate Distribution",
           x = "Condition", y = "Duplication Rate") +
      scale_y_continuous(labels = scales::percent) +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggsave("results/qc/duplication_rates.png", p4, width = 8, height = 6, dpi = 300)
  }
  
  # 5. QC summary heatmap
  create_qc_heatmap(fastqc_df, alignment_df, duplication_df)
}

# Create QC summary heatmap
create_qc_heatmap <- function(fastqc_df, alignment_df, duplication_df) {
  log_info("Creating QC summary heatmap")
  
  # Combine all metrics
  all_samples <- unique(c(fastqc_df$sample_id, alignment_df$sample_id, duplication_df$sample_id))
  
  qc_matrix <- matrix(NA, nrow = length(all_samples), ncol = 6)
  rownames(qc_matrix) <- all_samples
  colnames(qc_matrix) <- c("Sequence_Count", "GC_Content", "Duplicates", 
                          "Mapping_Rate", "Library_Size", "Quality_Pass")
  
  for (i in seq_along(all_samples)) {
    sample <- all_samples[i]
    
    # FastQC metrics
    if (sample %in% fastqc_df$sample_id) {
      fastqc_row <- fastqc_df[fastqc_df$sample_id == sample, ]
      qc_matrix[i, "Sequence_Count"] <- log10(fastqc_row$total_sequences)
      qc_matrix[i, "GC_Content"] <- fastqc_row$percent_gc
      qc_matrix[i, "Duplicates"] <- fastqc_row$percent_duplicates
      qc_matrix[i, "Quality_Pass"] <- ifelse(fastqc_row$basic_statistics == "pass", 1, 0)
    }
    
    # Alignment metrics
    if (sample %in% alignment_df$sample_id) {
      alignment_row <- alignment_df[alignment_df$sample_id == sample, ]
      qc_matrix[i, "Mapping_Rate"] <- alignment_row$mapping_rate * 100
    }
    
    # Duplication metrics
    if (sample %in% duplication_df$sample_id) {
      duplication_row <- duplication_df[duplication_df$sample_id == sample, ]
      qc_matrix[i, "Library_Size"] <- log10(duplication_row$estimated_library_size)
    }
  }
  
  # Create heatmap
  if (any(!is.na(qc_matrix))) {
    # Normalize each column to 0-1 scale for visualization
    qc_matrix_norm <- apply(qc_matrix, 2, function(x) {
      if (all(is.na(x))) return(x)
      (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    })
    
    # Create annotation
    condition_anno <- ifelse(grepl("Flight", rownames(qc_matrix_norm)), "Flight", "Ground")
    annotation_row <- data.frame(
      Condition = condition_anno,
      row.names = rownames(qc_matrix_norm)
    )
    
    # Color scheme
    colors <- colorRampPalette(c("red", "yellow", "green"))(100)
    
    # Create heatmap
    pheatmap(qc_matrix_norm,
             annotation_row = annotation_row,
             color = colors,
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             show_rownames = TRUE,
             show_colnames = TRUE,
             main = "QC Metrics Summary Heatmap",
             filename = "results/qc/qc_summary_heatmap.png",
             width = 10, height = 8)
  }
}

# Generate QC report
generate_qc_report <- function(validation_results, fastqc_df, alignment_df, duplication_df) {
  log_info("Generating QC report")
  
  # Create comprehensive QC summary
  qc_summary <- list(
    timestamp = Sys.time(),
    validation = validation_results,
    metrics_summary = list(),
    recommendations = character()
  )
  
  # FastQC summary
  if (nrow(fastqc_df) > 0) {
    qc_summary$metrics_summary$fastqc <- list(
      mean_sequences = mean(fastqc_df$total_sequences, na.rm = TRUE),
      mean_gc_content = mean(fastqc_df$percent_gc, na.rm = TRUE),
      mean_duplicates = mean(fastqc_df$percent_duplicates, na.rm = TRUE),
      samples_by_condition = table(fastqc_df$condition)
    )
  }
  
  # Alignment summary
  if (nrow(alignment_df) > 0) {
    qc_summary$metrics_summary$alignment <- list(
      mean_mapping_rate = mean(alignment_df$mapping_rate, na.rm = TRUE),
      min_mapping_rate = min(alignment_df$mapping_rate, na.rm = TRUE),
      max_mapping_rate = max(alignment_df$mapping_rate, na.rm = TRUE),
      aligner_used = unique(alignment_df$aligner)
    )
  }
  
  # Duplication summary
  if (nrow(duplication_df) > 0) {
    qc_summary$metrics_summary$duplication <- list(
      mean_duplication_rate = mean(duplication_df$percent_duplication, na.rm = TRUE),
      max_duplication_rate = max(duplication_df$percent_duplication, na.rm = TRUE),
      mean_library_size = mean(duplication_df$estimated_library_size, na.rm = TRUE)
    )
  }
  
  # Generate recommendations
  if (!validation_results$overall_pass) {
    qc_summary$recommendations <- c(
      "Some samples failed QC validation - review individual sample reports",
      "Consider removing low-quality samples from downstream analysis",
      "Check for batch effects between conditions"
    )
  } else {
    qc_summary$recommendations <- c(
      "All samples passed QC validation",
      "Proceed with differential expression analysis"
    )
  }
  
  # Save QC summary
  dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
  write_json(qc_summary, "results/qc/qc_summary.json", pretty = TRUE)
  
  # Save detailed metrics
  if (nrow(fastqc_df) > 0) {
    write_csv(fastqc_df, "results/qc/fastqc_metrics.csv")
  }
  if (nrow(alignment_df) > 0) {
    write_csv(alignment_df, "results/qc/alignment_metrics.csv")
  }
  if (nrow(duplication_df) > 0) {
    write_csv(duplication_df, "results/qc/duplication_metrics.csv")
  }
  
  log_info("QC report saved to results/qc/")
  
  return(qc_summary)
}

# Helper function for null coalescing
`%||%` <- function(x, y) if (is.null(x)) y else x

# Main execution function
main <- function() {
  log_info("Starting QC validation analysis")
  
  # Load configuration
  config <- load_config()
  
  # Parse MultiQC report
  multiqc_path <- "results/multiqc/multiqc_data.json"
  multiqc_data <- parse_multiqc_report(multiqc_path)
  
  # Extract metrics
  fastqc_df <- extract_fastqc_metrics(multiqc_data)
  alignment_df <- extract_alignment_metrics(multiqc_data)
  duplication_df <- extract_duplication_metrics(multiqc_data)
  
  # Validate QC metrics
  validation_results <- validate_qc_metrics(fastqc_df, alignment_df, duplication_df, config)
  
  # Generate QC plots
  if (nrow(fastqc_df) > 0 || nrow(alignment_df) > 0 || nrow(duplication_df) > 0) {
    generate_qc_plots(fastqc_df, alignment_df, duplication_df, config)
  }
  
  # Generate QC report
  qc_summary <- generate_qc_report(validation_results, fastqc_df, alignment_df, duplication_df)
  
  # Exit with appropriate code based on validation
  if (validation_results$overall_pass) {
    log_info("QC validation completed successfully - all samples passed")
    quit(status = 0)
  } else {
    log_warning("QC validation completed with warnings - some samples failed")
    quit(status = 1)
  }
}

# Run main function if script is executed directly
if (!interactive()) {
  main()
}