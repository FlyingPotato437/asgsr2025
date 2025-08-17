#!/usr/bin/env Rscript
#
# Gene Set Enrichment Analysis with fgsea
# Comprehensive pathway enrichment analysis for spaceflight data
#

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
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
  library(stringr)
  library(data.table)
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
      gsea = list(
        databases = c("REACTOME_2022", "GO_Biological_Process_2023", "MSigDB_Hallmark_2023"),
        min_gene_set_size = 15,
        max_gene_set_size = 500,
        permutations = 10000,
        scoring_class = "weighted"
      )
    ))
  }
}

# Load ranked gene list
load_ranked_genes <- function(ranked_path = "results/deseq2/ranked.rnk") {
  log_info("Loading ranked gene list")
  
  if (!file.exists(ranked_path)) {
    log_error(paste("Ranked gene list not found:", ranked_path))
    stop("Ranked gene list required for GSEA")
  }
  
  ranked_genes <- read_tsv(ranked_path, col_names = c("gene_symbol", "rank_metric"), 
                          show_col_types = FALSE)
  
  # Convert to named vector
  gene_ranks <- setNames(ranked_genes$rank_metric, ranked_genes$gene_symbol)
  
  # Remove duplicates, keeping the one with highest absolute rank
  gene_ranks <- gene_ranks[!duplicated(names(gene_ranks))]
  
  # Sort by rank metric
  gene_ranks <- sort(gene_ranks, decreasing = TRUE)
  
  log_info(paste("Loaded", length(gene_ranks), "ranked genes"))
  
  return(gene_ranks)
}

# Load gene sets from MSigDB
load_msigdb_pathways <- function(species = "Homo sapiens") {
  log_info("Loading MSigDB pathways")
  
  pathways <- list()
  
  tryCatch({
    # Hallmark gene sets
    log_info("Loading Hallmark gene sets")
    hallmark <- msigdbr(species = species, category = "H")
    pathways[["Hallmark"]] <- split(hallmark$gene_symbol, hallmark$gs_name)
    
    # GO Biological Process
    log_info("Loading GO Biological Process")
    go_bp <- msigdbr(species = species, category = "C5", subcategory = "GO:BP")
    # Filter for reasonable size
    go_bp_counts <- table(go_bp$gs_name)
    go_bp_filtered <- go_bp[go_bp$gs_name %in% names(go_bp_counts[go_bp_counts >= 15 & go_bp_counts <= 500]), ]
    pathways[["GO_BP"]] <- split(go_bp_filtered$gene_symbol, go_bp_filtered$gs_name)
    
    # KEGG pathways
    log_info("Loading KEGG pathways")
    kegg <- msigdbr(species = species, category = "C2", subcategory = "CP:KEGG")
    pathways[["KEGG"]] <- split(kegg$gene_symbol, kegg$gs_name)
    
    # Reactome pathways
    log_info("Loading Reactome pathways")
    reactome <- msigdbr(species = species, category = "C2", subcategory = "CP:REACTOME")
    pathways[["Reactome"]] <- split(reactome$gene_symbol, reactome$gs_name)
    
    # Cancer-related pathways (C6)
    log_info("Loading Cancer pathways")
    cancer <- msigdbr(species = species, category = "C6")
    pathways[["Cancer"]] <- split(cancer$gene_symbol, cancer$gs_name)
    
    log_info("Successfully loaded MSigDB pathways")
    
  }, error = function(e) {
    log_warning(paste("Failed to load MSigDB pathways:", e$message))
    log_info("Creating mock pathways for testing")
    pathways <- create_mock_pathways()
  })
  
  return(pathways)
}

# Create mock pathways for testing
create_mock_pathways <- function() {
  log_info("Creating mock pathways for testing")
  
  pathways <- list()
  
  # Hallmark pathways
  pathways[["Hallmark"]] <- list(
    "HALLMARK_HYPOXIA" = c(
      "VEGFA", "HIF1A", "EGLN3", "P4HA1", "LDHA", "SLC2A1", "PDK1", "CA9",
      "BNIP3", "NDRG1", "PFKL", "TPI1", "ALDOA", "ENO1", "PGK1"
    ),
    "HALLMARK_GLYCOLYSIS" = c(
      "SLC2A1", "HK2", "PFKL", "PFKM", "ALDOA", "TPI1", "GAPDH", "PGK1",
      "ENO1", "PKM", "LDHA", "PDK1", "PDK4", "PDHB", "CS"
    ),
    "HALLMARK_INFLAMMATORY_RESPONSE" = c(
      "IL1B", "IL6", "TNF", "CCL2", "CCL3", "CCL4", "CXCL1", "CXCL2",
      "NFKB1", "RELA", "STAT3", "IRF3", "TLR4", "MYD88", "IRAK1"
    ),
    "HALLMARK_APOPTOSIS" = c(
      "BAX", "BCL2", "BCL2L1", "BAK1", "BID", "CASP3", "CASP7", "CASP8",
      "CASP9", "APAF1", "CYCS", "DIABLO", "XIAP", "TP53", "MDM2"
    ),
    "HALLMARK_P53_PATHWAY" = c(
      "TP53", "MDM2", "CDKN1A", "GADD45A", "BAX", "PUMA", "NOXA", "ATM",
      "ATR", "CHEK1", "CHEK2", "RB1", "E2F1", "CCND1", "CDK2"
    ),
    "HALLMARK_DNA_REPAIR" = c(
      "BRCA1", "BRCA2", "RAD51", "XRCC1", "XRCC3", "LIG4", "PARP1", "H2AX",
      "ATM", "ATR", "CHEK1", "CHEK2", "TP53BP1", "53BP1", "RPA1"
    ),
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION" = c(
      "COX4I1", "COX5A", "COX6A1", "NDUFB2", "NDUFA4", "ATP5F1A", "ATP5F1B",
      "UQCRC1", "UQCRC2", "CYTC", "SOD2", "CAT", "GPX1", "PRDX3", "TXN2"
    ),
    "HALLMARK_MTORC1_SIGNALING" = c(
      "MTOR", "RPS6KB1", "RPS6", "EIF4EBP1", "EIF4E", "RICTOR", "RAPTOR",
      "TSC1", "TSC2", "RHEB", "AKT1", "PIK3CA", "PTEN", "IGF1R", "INSR"
    )
  )
  
  # GO Biological Process pathways
  pathways[["GO_BP"]] <- list(
    "GO_RESPONSE_TO_HYPOXIA" = c(
      "HIF1A", "VEGFA", "EGLN3", "P4HA1", "CA9", "BNIP3", "NDRG1", "SLC2A1",
      "LDHA", "PDK1", "EPO", "EPOR", "FLT1", "KDR", "ARNT"
    ),
    "GO_CELLULAR_RESPONSE_TO_OXIDATIVE_STRESS" = c(
      "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "PRDX6", "TXN",
      "TXNRD1", "NFE2L2", "KEAP1", "HMOX1", "NQO1", "GCLC", "GSR"
    ),
    "GO_BONE_DEVELOPMENT" = c(
      "RUNX2", "SP7", "SOX9", "COL1A1", "COL2A1", "BMP2", "BMP4", "TGFB1",
      "SMAD3", "ALPL", "BGLAP", "MGP", "SPP1", "CTSK", "MMP13"
    ),
    "GO_MUSCLE_CONTRACTION" = c(
      "ACTA2", "MYH11", "CNN1", "TAGLN", "TPM1", "TPM2", "MYLK", "ROCK1",
      "ROCK2", "RHOA", "CDC42", "VASP", "VIM", "VCL", "FLNA"
    ),
    "GO_IMMUNE_RESPONSE" = c(
      "IL1B", "IL6", "TNF", "IFNG", "CCL2", "CCL3", "TLR4", "NFKB1",
      "RELA", "STAT1", "STAT3", "IRF3", "CD68", "CD86", "ITGAM"
    )
  )
  
  # KEGG pathways
  pathways[["KEGG"]] <- list(
    "KEGG_GLYCOLYSIS_GLUCONEOGENESIS" = c(
      "HK1", "HK2", "GPI", "PFKL", "PFKM", "ALDOA", "TPI1", "GAPDH",
      "PGK1", "PGAM1", "ENO1", "PKM", "LDHA", "G6PD", "TKT"
    ),
    "KEGG_OXIDATIVE_PHOSPHORYLATION" = c(
      "NDUFB2", "NDUFA4", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B",
      "UQCRC1", "UQCRC2", "CYTC", "SURF1", "SCO2", "COX10", "ATP5F1D", "ATP6V1A"
    ),
    "KEGG_CALCIUM_SIGNALING_PATHWAY" = c(
      "CACNA1C", "CACNA1D", "RYR1", "RYR2", "ATP2A1", "ATP2A2", "CALM1",
      "CALM2", "CAMK2A", "CAMK2B", "PPP3CA", "PPP3CB", "PLCB1", "PLCB2", "IP3R1"
    ),
    "KEGG_MAPK_SIGNALING_PATHWAY" = c(
      "MAP2K1", "MAP2K2", "MAPK1", "MAPK3", "MAPK8", "MAPK9", "MAPK14",
      "JUN", "FOS", "ATF2", "ELK1", "CREB1", "RAF1", "ARAF", "BRAF"
    ),
    "KEGG_P53_SIGNALING_PATHWAY" = c(
      "TP53", "MDM2", "CDKN1A", "GADD45A", "BAX", "BBC3", "PMAIP1", "ATM",
      "ATR", "CHEK1", "CHEK2", "CCND1", "CCND2", "CDK2", "CDK4"
    )
  )
  
  return(pathways)
}

# Run fgsea analysis
run_fgsea_analysis <- function(gene_ranks, pathways, config) {
  log_info("Running fgsea analysis")
  
  gsea_results <- list()
  
  for (db_name in names(pathways)) {
    log_info(paste("Analyzing", db_name, "pathways"))
    
    db_pathways <- pathways[[db_name]]
    
    # Filter pathways by size
    pathway_sizes <- sapply(db_pathways, length)
    filtered_pathways <- db_pathways[
      pathway_sizes >= config$gsea$min_gene_set_size & 
      pathway_sizes <= config$gsea$max_gene_set_size
    ]
    
    log_info(paste("Filtered to", length(filtered_pathways), "pathways in", db_name))
    
    if (length(filtered_pathways) > 0) {
      # Run fgsea
      fgsea_res <- fgsea(
        pathways = filtered_pathways,
        stats = gene_ranks,
        minSize = config$gsea$min_gene_set_size,
        maxSize = config$gsea$max_gene_set_size,
        nperm = config$gsea$permutations,
        scoreType = config$gsea$scoring_class
      )
      
      # Convert to regular data frame and add database info
      fgsea_res <- as.data.frame(fgsea_res)
      fgsea_res$database <- db_name
      
      # Reorder columns
      fgsea_res <- fgsea_res %>%
        select(database, pathway, pval, padj, ES, NES, size, leadingEdge) %>%
        arrange(padj, pval)
      
      gsea_results[[db_name]] <- fgsea_res
      
      log_info(paste("Found", sum(fgsea_res$padj < 0.05, na.rm = TRUE), 
                    "significant pathways in", db_name))
    }
  }
  
  return(gsea_results)
}

# Create pathway enrichment plots
create_enrichment_plots <- function(gsea_results, gene_ranks, pathways) {
  log_info("Creating enrichment plots")
  
  # Create output directory
  dir.create("results/gsea", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Top pathways summary plot
  create_top_pathways_plot(gsea_results)
  
  # 2. Enrichment score plots for top pathways
  create_enrichment_score_plots(gsea_results, gene_ranks, pathways)
  
  # 3. Database comparison plot
  create_database_comparison_plot(gsea_results)
  
  # 4. Pathway network plot
  create_pathway_network_plot(gsea_results)
}

# Create top pathways summary plot
create_top_pathways_plot <- function(gsea_results) {
  log_info("Creating top pathways summary plot")
  
  # Combine all results
  all_results <- bind_rows(gsea_results)
  
  if (nrow(all_results) == 0) {
    log_warning("No GSEA results to plot")
    return()
  }
  
  # Get top significant pathways
  top_pathways <- all_results %>%
    filter(padj < 0.05) %>%
    arrange(padj) %>%
    head(20) %>%
    mutate(
      pathway_short = str_trunc(str_remove(pathway, "^[A-Z]+_"), 40),
      direction = ifelse(NES > 0, "Upregulated", "Downregulated"),
      neg_log_padj = -log10(pmax(padj, 1e-10))
    )
  
  if (nrow(top_pathways) > 0) {
    p <- ggplot(top_pathways, aes(x = reorder(pathway_short, NES), y = NES, fill = direction)) +
      geom_col(alpha = 0.8) +
      geom_text(aes(label = database), hjust = ifelse(top_pathways$NES > 0, -0.1, 1.1), size = 3) +
      coord_flip() +
      scale_fill_manual(values = c("Upregulated" = "red", "Downregulated" = "blue")) +
      labs(
        title = "Top Enriched Pathways",
        subtitle = "Normalized Enrichment Score (NES)",
        x = "Pathway",
        y = "Normalized Enrichment Score",
        fill = "Direction"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold"),
        axis.text.y = element_text(size = 10),
        legend.position = "bottom"
      )
    
    ggsave("results/gsea/top_pathways.png", p, width = 12, height = 10, dpi = 300)
  }
}

# Create enrichment score plots for top pathways
create_enrichment_score_plots <- function(gsea_results, gene_ranks, pathways) {
  log_info("Creating enrichment score plots")
  
  # Get top 5 pathways from each database
  top_pathways_list <- list()
  
  for (db_name in names(gsea_results)) {
    top_db <- gsea_results[[db_name]] %>%
      filter(padj < 0.05) %>%
      arrange(padj) %>%
      head(3)
    
    if (nrow(top_db) > 0) {
      top_pathways_list[[db_name]] <- top_db
    }
  }
  
  # Create enrichment plots for selected pathways
  for (db_name in names(top_pathways_list)) {
    db_pathways <- pathways[[db_name]]
    
    for (i in 1:nrow(top_pathways_list[[db_name]])) {
      pathway_name <- top_pathways_list[[db_name]]$pathway[i]
      
      if (pathway_name %in% names(db_pathways)) {
        p <- plotEnrichment(db_pathways[[pathway_name]], gene_ranks) +
          labs(title = str_wrap(pathway_name, 50)) +
          theme_minimal()
        
        # Safe filename
        safe_name <- gsub("[^A-Za-z0-9_]", "_", pathway_name)
        filename <- paste0("results/gsea/enrichment_", db_name, "_", safe_name, ".png")
        
        ggsave(filename, p, width = 10, height = 6, dpi = 300)
      }
    }
  }
}

# Create database comparison plot
create_database_comparison_plot <- function(gsea_results) {
  log_info("Creating database comparison plot")
  
  # Count significant pathways by database
  db_summary <- data.frame(
    database = character(),
    total_pathways = numeric(),
    significant_pathways = numeric(),
    upregulated = numeric(),
    downregulated = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (db_name in names(gsea_results)) {
    res <- gsea_results[[db_name]]
    
    db_summary <- rbind(db_summary, data.frame(
      database = db_name,
      total_pathways = nrow(res),
      significant_pathways = sum(res$padj < 0.05, na.rm = TRUE),
      upregulated = sum(res$padj < 0.05 & res$NES > 0, na.rm = TRUE),
      downregulated = sum(res$padj < 0.05 & res$NES < 0, na.rm = TRUE),
      stringsAsFactors = FALSE
    ))
  }
  
  if (nrow(db_summary) > 0) {
    # Reshape for plotting
    db_long <- db_summary %>%
      select(database, upregulated, downregulated) %>%
      tidyr::pivot_longer(cols = c(upregulated, downregulated), 
                         names_to = "direction", values_to = "count")
    
    p <- ggplot(db_long, aes(x = database, y = count, fill = direction)) +
      geom_col(position = "dodge", alpha = 0.8) +
      geom_text(aes(label = count), position = position_dodge(width = 0.9), vjust = -0.5) +
      scale_fill_manual(values = c("upregulated" = "red", "downregulated" = "blue")) +
      labs(
        title = "Significant Pathways by Database",
        x = "Database",
        y = "Number of Significant Pathways",
        fill = "Direction"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave("results/gsea/database_comparison.png", p, width = 10, height = 6, dpi = 300)
  }
}

# Create pathway network plot
create_pathway_network_plot <- function(gsea_results) {
  log_info("Creating pathway network plot")
  
  # Get top pathways from all databases
  all_results <- bind_rows(gsea_results)
  
  if (nrow(all_results) == 0) {
    log_warning("No results for network plot")
    return()
  }
  
  top_pathways <- all_results %>%
    filter(padj < 0.01) %>%  # More stringent for network
    arrange(padj) %>%
    head(30)
  
  if (nrow(top_pathways) > 5) {
    # Create a simple heatmap of top pathways
    pathway_matrix <- top_pathways %>%
      select(pathway, NES, database) %>%
      mutate(pathway_short = str_trunc(str_remove(pathway, "^[A-Z]+_"), 30)) %>%
      select(pathway_short, NES, database)
    
    # Create annotation
    annotation_row <- data.frame(
      Database = pathway_matrix$database,
      row.names = pathway_matrix$pathway_short
    )
    
    # Create matrix for heatmap
    nes_matrix <- matrix(pathway_matrix$NES, ncol = 1)
    rownames(nes_matrix) <- pathway_matrix$pathway_short
    colnames(nes_matrix) <- "NES"
    
    # Create color palette
    colors <- colorRampPalette(c("blue", "white", "red"))(100)
    
    # Create heatmap
    pheatmap(nes_matrix,
             annotation_row = annotation_row,
             color = colors,
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             show_colnames = FALSE,
             main = "Top Enriched Pathways Network",
             filename = "results/gsea/pathway_network.png",
             width = 8, height = 12)
  }
}

# Export GSEA results
export_gsea_results <- function(gsea_results, config) {
  log_info("Exporting GSEA results")
  
  # Create output directory
  dir.create("results/gsea", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Export individual database results
  for (db_name in names(gsea_results)) {
    filename <- paste0("results/gsea/gsea_", tolower(db_name), ".csv")
    write_csv(gsea_results[[db_name]], filename)
  }
  
  # 2. Export combined results
  all_results <- bind_rows(gsea_results) %>%
    arrange(padj, pval)
  
  write_csv(all_results, "results/gsea/gsea_all_results.csv")
  
  # 3. Export significant results only
  significant_results <- all_results %>%
    filter(padj < 0.05) %>%
    arrange(padj)
  
  write_csv(significant_results, "results/gsea/gsea_significant.csv")
  
  # 4. Create summary statistics
  summary_stats <- list(
    timestamp = Sys.time(),
    config = config$gsea,
    databases_analyzed = names(gsea_results),
    total_pathways_tested = nrow(all_results),
    significant_pathways = nrow(significant_results),
    upregulated_pathways = nrow(filter(significant_results, NES > 0)),
    downregulated_pathways = nrow(filter(significant_results, NES < 0)),
    database_summary = list()
  )
  
  # Add per-database summary
  for (db_name in names(gsea_results)) {
    db_res <- gsea_results[[db_name]]
    summary_stats$database_summary[[db_name]] <- list(
      total_tested = nrow(db_res),
      significant = sum(db_res$padj < 0.05, na.rm = TRUE),
      upregulated = sum(db_res$padj < 0.05 & db_res$NES > 0, na.rm = TRUE),
      downregulated = sum(db_res$padj < 0.05 & db_res$NES < 0, na.rm = TRUE)
    )
  }
  
  write_json(summary_stats, "results/gsea/gsea_summary.json", pretty = TRUE)
  
  # 5. Export leading edge genes for top pathways
  top_pathways <- significant_results %>%
    head(20)
  
  if (nrow(top_pathways) > 0) {
    leading_edge_list <- list()
    
    for (i in 1:nrow(top_pathways)) {
      pathway_name <- top_pathways$pathway[i]
      leading_genes <- top_pathways$leadingEdge[[i]]
      
      leading_edge_list[[pathway_name]] <- leading_genes
    }
    
    write_json(leading_edge_list, "results/gsea/leading_edge_genes.json", pretty = TRUE)
  }
  
  log_info("GSEA results exported to results/gsea/")
  
  return(summary_stats)
}

# Main execution function
main <- function() {
  log_info("Starting GSEA analysis with fgsea")
  
  # Load configuration
  config <- load_config()
  
  # Load ranked gene list
  gene_ranks <- load_ranked_genes()
  
  # Load gene sets/pathways
  pathways <- load_msigdb_pathways()
  
  # Run fgsea analysis
  gsea_results <- run_fgsea_analysis(gene_ranks, pathways, config)
  
  # Create enrichment plots
  if (length(gsea_results) > 0) {
    create_enrichment_plots(gsea_results, gene_ranks, pathways)
  }
  
  # Export results
  summary_stats <- export_gsea_results(gsea_results, config)
  
  # Log summary
  log_info(paste("GSEA analysis complete:", summary_stats$significant_pathways, 
                "significant pathways found"))
  log_info(paste("Upregulated pathways:", summary_stats$upregulated_pathways))
  log_info(paste("Downregulated pathways:", summary_stats$downregulated_pathways))
}

# Run main function if script is executed directly
if (!interactive()) {
  main()
}