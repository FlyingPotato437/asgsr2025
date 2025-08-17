#!/usr/bin/env Rscript
#
# Build Gene Signatures for Drug Repurposing
# Creates ranked gene lists and signatures optimized for connectivity mapping
#

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
  library(jsonlite)
  library(biomaRt)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(WGCNA)
  library(igraph)
  library(limma)
  library(qvalue)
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
      deseq2 = list(
        padj_threshold = 0.05,
        log2fc_threshold = 0.38
      ),
      ilincs = list(
        connectivity_threshold = -0.75,
        fdr_threshold = 0.05
      )
    ))
  }
}

# Load DESeq2 results
load_deseq2_results <- function(results_path = "results/deseq2/de_full.csv") {
  log_info("Loading DESeq2 results")
  
  if (!file.exists(results_path)) {
    log_error(paste("DESeq2 results not found:", results_path))
    stop("DESeq2 results required for signature building")
  }
  
  de_results <- read_csv(results_path, show_col_types = FALSE)
  log_info(paste("Loaded", nrow(de_results), "genes from DESeq2 results"))
  
  return(de_results)
}

# Load normalized counts
load_normalized_counts <- function(counts_path = "results/deseq2/counts_matrix.csv") {
  log_info("Loading normalized counts")
  
  if (!file.exists(counts_path)) {
    log_warning(paste("Normalized counts not found:", counts_path))
    return(NULL)
  }
  
  counts_data <- read_csv(counts_path, show_col_types = FALSE) %>%
    column_to_rownames("gene_id")
  
  log_info(paste("Loaded normalized counts for", nrow(counts_data), "genes"))
  
  return(counts_data)
}

# Create connectivity map signature
create_cmap_signature <- function(de_results, config, signature_size = c(150, 150)) {
  log_info("Creating Connectivity Map signature")
  
  # Filter for high-quality results
  filtered_results <- de_results %>%
    filter(!is.na(log2FoldChange) & !is.na(padj) & !is.na(baseMean)) %>%
    filter(baseMean > 10)  # Remove lowly expressed genes
  
  log_info(paste("Filtered to", nrow(filtered_results), "high-quality genes"))
  
  # Separate upregulated and downregulated genes
  up_genes <- filtered_results %>%
    filter(log2FoldChange > 0 & padj < config$deseq2$padj_threshold) %>%
    arrange(padj) %>%
    head(signature_size[1])
  
  down_genes <- filtered_results %>%
    filter(log2FoldChange < 0 & padj < config$deseq2$padj_threshold) %>%
    arrange(padj) %>%
    head(signature_size[2])
  
  log_info(paste("Selected", nrow(up_genes), "upregulated and", 
                nrow(down_genes), "downregulated genes"))
  
  # Create signature
  cmap_signature <- list(
    up = up_genes %>% 
      select(gene_symbol, log2FoldChange, padj, baseMean) %>%
      arrange(desc(log2FoldChange)),
    down = down_genes %>% 
      select(gene_symbol, log2FoldChange, padj, baseMean) %>%
      arrange(log2FoldChange)
  )
  
  return(cmap_signature)
}

# Create L1000 signature (for iLINCS)
create_l1000_signature <- function(de_results, config) {
  log_info("Creating L1000 signature")
  
  # L1000 focuses on landmark genes - create comprehensive ranked list
  ranked_genes <- de_results %>%
    filter(!is.na(log2FoldChange) & !is.na(padj) & !is.na(baseMean)) %>%
    filter(baseMean > 10) %>%
    mutate(
      # Create combined score for ranking
      abs_lfc = abs(log2FoldChange),
      neg_log_padj = -log10(pmax(padj, 1e-10)),
      rank_score = abs_lfc * neg_log_padj
    ) %>%
    arrange(desc(rank_score))
  
  # Extract top genes for signature
  l1000_signature <- ranked_genes %>%
    head(1000) %>%  # Top 1000 genes
    select(gene_symbol, log2FoldChange, padj, rank_score, baseMean) %>%
    mutate(direction = ifelse(log2FoldChange > 0, "up", "down"))
  
  log_info(paste("Created L1000 signature with", nrow(l1000_signature), "genes"))
  
  return(l1000_signature)
}

# Create weighted gene correlation network
create_wgcna_signature <- function(normalized_counts, de_results, config) {
  log_info("Creating WGCNA-based signature")
  
  if (is.null(normalized_counts)) {
    log_warning("Normalized counts not available, skipping WGCNA signature")
    return(NULL)
  }
  
  # Prepare expression data
  # Filter for genes with sufficient expression and variation
  gene_vars <- apply(normalized_counts, 1, var, na.rm = TRUE)
  top_var_genes <- names(sort(gene_vars, decreasing = TRUE))[1:5000]
  
  expr_data <- normalized_counts[top_var_genes, ]
  expr_data <- t(expr_data)  # Transpose for WGCNA (samples as rows)
  
  # Check for good samples and genes
  gsg <- goodSamplesGenes(expr_data, verbose = 3)
  if (!gsg$allOK) {
    if (sum(!gsg$goodGenes) > 0) {
      log_info(paste("Removing", sum(!gsg$goodGenes), "genes"))
    }
    if (sum(!gsg$goodSamples) > 0) {
      log_info(paste("Removing", sum(!gsg$goodSamples), "samples"))
    }
    expr_data <- expr_data[gsg$goodSamples, gsg$goodGenes]
  }
  
  # Choose soft threshold
  powers <- c(1:10, seq(from = 12, to = 20, by = 2))
  sft <- pickSoftThreshold(expr_data, powerVector = powers, verbose = 5)
  
  soft_power <- sft$powerEstimate
  if (is.na(soft_power)) {
    soft_power <- 6  # Default value
    log_warning("Could not determine soft threshold, using default value of 6")
  }
  
  log_info(paste("Using soft threshold power:", soft_power))
  
  # Build network
  net <- blockwiseModules(
    expr_data,
    power = soft_power,
    TOMType = "unsigned",
    minModuleSize = 30,
    reassignThreshold = 0,
    mergeCutHeight = 0.25,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs = FALSE,
    verbose = 3
  )
  
  # Extract module assignments
  module_colors <- labels2colors(net$colors)
  module_df <- data.frame(
    gene_id = colnames(expr_data),
    module_color = module_colors,
    module_number = net$colors,
    stringsAsFactors = FALSE
  )
  
  # Calculate module eigengenes
  MEs <- net$MEs
  
  # Create trait data (condition)
  sample_info <- data.frame(
    sample_id = rownames(expr_data),
    condition = ifelse(grepl("Flight", rownames(expr_data)), 1, 0),
    stringsAsFactors = FALSE
  )
  
  # Calculate module-trait correlations
  nGenes <- ncol(expr_data)
  nSamples <- nrow(expr_data)
  
  moduleTraitCor <- cor(MEs, sample_info$condition, use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
  
  # Find modules significantly associated with condition
  sig_modules <- which(abs(moduleTraitCor) > 0.3 & moduleTraitPvalue < 0.05)
  
  if (length(sig_modules) > 0) {
    log_info(paste("Found", length(sig_modules), "condition-associated modules"))
    
    # Extract genes from significant modules
    wgcna_genes <- module_df %>%
      filter(module_number %in% sig_modules) %>%
      left_join(de_results %>% select(gene_id, gene_symbol, log2FoldChange, padj), 
               by = "gene_id") %>%
      filter(!is.na(gene_symbol))
    
    wgcna_signature <- list(
      modules = wgcna_genes,
      module_trait_correlations = data.frame(
        module = names(MEs)[sig_modules],
        correlation = moduleTraitCor[sig_modules, 1],
        pvalue = moduleTraitPvalue[sig_modules, 1]
      ),
      eigengenes = MEs[, sig_modules, drop = FALSE]
    )
  } else {
    log_warning("No condition-associated modules found")
    wgcna_signature <- NULL
  }
  
  return(wgcna_signature)
}

# Create pathway-based signature
create_pathway_signature <- function(de_results, config) {
  log_info("Creating pathway-based signature")
  
  # Load pathway annotations from multiple sources
  pathways <- list()
  
  # Try to load pre-computed pathway annotations
  if (file.exists("data/reference/pathway_annotations.rds")) {
    pathways <- readRDS("data/reference/pathway_annotations.rds")
  } else {
    # Create mock pathway annotations for key spaceflight-relevant pathways
    pathways <- create_mock_pathway_annotations()
  }
  
  # Score each pathway
  pathway_scores <- list()
  
  for (pathway_name in names(pathways)) {
    pathway_genes <- pathways[[pathway_name]]
    
    # Find genes in this pathway
    pathway_de <- de_results %>%
      filter(gene_symbol %in% pathway_genes) %>%
      filter(!is.na(log2FoldChange) & !is.na(padj))
    
    if (nrow(pathway_de) >= 5) {  # Minimum 5 genes for analysis
      # Calculate pathway enrichment score
      score <- calculate_pathway_enrichment_score(pathway_de)
      
      pathway_scores[[pathway_name]] <- list(
        genes = pathway_de %>% 
          select(gene_symbol, log2FoldChange, padj) %>%
          arrange(padj),
        enrichment_score = score,
        n_genes = nrow(pathway_de)
      )
    }
  }
  
  # Sort pathways by enrichment score
  pathway_scores <- pathway_scores[order(sapply(pathway_scores, function(x) abs(x$enrichment_score)), decreasing = TRUE)]
  
  log_info(paste("Analyzed", length(pathway_scores), "pathways"))
  
  return(pathway_scores)
}

# Create mock pathway annotations
create_mock_pathway_annotations <- function() {
  log_info("Creating mock pathway annotations")
  
  pathways <- list(
    "Bone and Cartilage Development" = c(
      "COL1A1", "COL1A2", "COL2A1", "RUNX2", "SP7", "SOX9", "BMP2", "BMP4",
      "TGFB1", "TGFB2", "SMAD3", "CTSK", "MMP13", "ALPL", "BGLAP"
    ),
    "Muscle Atrophy and Development" = c(
      "MYOD1", "MYF5", "MYF6", "MYOG", "PAX7", "MSTN", "IGF1", "MTOR",
      "FOXO1", "FOXO3", "TRIM63", "FBXO32", "UBE2B", "CTSB", "CTSL"
    ),
    "Cardiovascular Response" = c(
      "ACTA2", "MYH11", "CNN1", "TAGLN", "VCL", "FLNA", "TPM1", "TPM2",
      "MYLK", "ROCK1", "ROCK2", "RHOA", "CDC42", "VASP", "VIM"
    ),
    "Immune System Response" = c(
      "IL1B", "IL6", "TNF", "IFNG", "CCL2", "CCL3", "CCL4", "CXCL1",
      "CXCL2", "TLR4", "NFKB1", "RELA", "STAT1", "STAT3", "IRF3"
    ),
    "Oxidative Stress Response" = c(
      "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "PRDX6", "TXN",
      "TXNRD1", "NRF2", "KEAP1", "HMOX1", "NQO1", "GCLC", "GSR"
    ),
    "DNA Damage and Repair" = c(
      "TP53", "ATM", "ATR", "CHEK1", "CHEK2", "BRCA1", "BRCA2", "RAD51",
      "XRCC1", "XRCC3", "LIG4", "PARP1", "H2AX", "MDM2", "CDKN1A"
    ),
    "Cell Cycle and Proliferation" = c(
      "CCND1", "CCNE1", "CDK2", "CDK4", "CDK6", "RB1", "E2F1", "E2F3",
      "PCNA", "MKI67", "AURKA", "AURKB", "PLK1", "CDC20", "CDKN2A"
    ),
    "Apoptosis and Cell Death" = c(
      "BAX", "BCL2", "BCL2L1", "BAK1", "BID", "CASP3", "CASP7", "CASP8",
      "CASP9", "APAF1", "CYCS", "DIABLO", "XIAP", "BIRC2", "BIRC3"
    ),
    "Metabolic Reprogramming" = c(
      "HK1", "HK2", "PFKL", "PFKM", "ALDOA", "GAPDH", "PGK1", "ENO1",
      "PKM", "LDHA", "LDHB", "PDK1", "PDK4", "CS", "ACO1"
    ),
    "Extracellular Matrix" = c(
      "COL4A1", "COL4A2", "COL6A1", "FN1", "LAMB1", "LAMC1", "VTN",
      "SPP1", "THBS1", "THBS2", "MMP2", "MMP9", "TIMP1", "TIMP2", "PLAU"
    )
  )
  
  return(pathways)
}

# Calculate pathway enrichment score
calculate_pathway_enrichment_score <- function(pathway_de) {
  # Use a simple but effective scoring method
  # Weight by fold change and significance
  scores <- pathway_de$log2FoldChange * (-log10(pmax(pathway_de$padj, 1e-10)))
  enrichment_score <- mean(scores, na.rm = TRUE)
  
  return(enrichment_score)
}

# Create drug repurposing query signature
create_drug_query_signature <- function(cmap_signature, l1000_signature, config) {
  log_info("Creating drug repurposing query signature")
  
  # Create optimal signature for drug repurposing
  # Combine top genes from both approaches
  
  # Get top upregulated genes
  top_up <- cmap_signature$up %>%
    head(100) %>%
    mutate(direction = "up", source = "cmap")
  
  # Get top downregulated genes  
  top_down <- cmap_signature$down %>%
    head(100) %>%
    mutate(direction = "down", source = "cmap")
  
  # Add high-scoring L1000 genes
  l1000_up <- l1000_signature %>%
    filter(direction == "up") %>%
    head(50) %>%
    mutate(source = "l1000")
  
  l1000_down <- l1000_signature %>%
    filter(direction == "down") %>%
    head(50) %>%
    mutate(source = "l1000")
  
  # Combine and deduplicate
  query_signature <- bind_rows(
    top_up,
    top_down,
    l1000_up,
    l1000_down
  ) %>%
    group_by(gene_symbol) %>%
    slice_min(padj, n = 1) %>%  # Keep best entry for each gene
    ungroup() %>%
    arrange(direction, padj)
  
  log_info(paste("Created query signature with", nrow(query_signature), "genes"))
  
  return(query_signature)
}

# Export signatures in multiple formats
export_signatures <- function(signatures, config) {
  log_info("Exporting signatures in multiple formats")
  
  # Create output directory
  dir.create("results/signatures", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Export CMap signature
  if (!is.null(signatures$cmap)) {
    # Up genes
    write_tsv(signatures$cmap$up, "results/signatures/cmap_up_genes.tsv")
    write_lines(signatures$cmap$up$gene_symbol, "results/signatures/cmap_up_genes.txt")
    
    # Down genes
    write_tsv(signatures$cmap$down, "results/signatures/cmap_down_genes.tsv")
    write_lines(signatures$cmap$down$gene_symbol, "results/signatures/cmap_down_genes.txt")
    
    # Combined signature for CMap query
    cmap_query <- data.frame(
      gene_symbol = c(signatures$cmap$up$gene_symbol, signatures$cmap$down$gene_symbol),
      direction = c(rep("up", nrow(signatures$cmap$up)), rep("down", nrow(signatures$cmap$down))),
      log2FoldChange = c(signatures$cmap$up$log2FoldChange, signatures$cmap$down$log2FoldChange),
      padj = c(signatures$cmap$up$padj, signatures$cmap$down$padj)
    )
    write_csv(cmap_query, "results/signatures/cmap_query_signature.csv")
  }
  
  # 2. Export L1000 signature
  if (!is.null(signatures$l1000)) {
    write_csv(signatures$l1000, "results/signatures/l1000_signature.csv")
    
    # Create ranked list for iLINCS
    ranked_list <- signatures$l1000 %>%
      arrange(desc(rank_score)) %>%
      select(gene_symbol, log2FoldChange)
    
    write_tsv(ranked_list, "results/signatures/ilincs_ranked_list.rnk", col_names = FALSE)
  }
  
  # 3. Export drug query signature
  if (!is.null(signatures$drug_query)) {
    write_csv(signatures$drug_query, "results/signatures/drug_query_signature.csv")
    
    # Create up and down gene lists for drug repurposing tools
    up_genes <- signatures$drug_query %>% filter(direction == "up")
    down_genes <- signatures$drug_query %>% filter(direction == "down")
    
    write_lines(up_genes$gene_symbol, "results/signatures/drug_query_up.txt")
    write_lines(down_genes$gene_symbol, "results/signatures/drug_query_down.txt")
  }
  
  # 4. Export WGCNA signature
  if (!is.null(signatures$wgcna)) {
    write_csv(signatures$wgcna$modules, "results/signatures/wgcna_modules.csv")
    write_csv(signatures$wgcna$module_trait_correlations, "results/signatures/wgcna_correlations.csv")
  }
  
  # 5. Export pathway signatures
  if (!is.null(signatures$pathways) && length(signatures$pathways) > 0) {
    # Create summary table
    pathway_summary <- data.frame(
      pathway = names(signatures$pathways),
      enrichment_score = sapply(signatures$pathways, function(x) x$enrichment_score),
      n_genes = sapply(signatures$pathways, function(x) x$n_genes),
      stringsAsFactors = FALSE
    ) %>%
      arrange(desc(abs(enrichment_score)))
    
    write_csv(pathway_summary, "results/signatures/pathway_summary.csv")
    
    # Export detailed pathway results
    pathway_details <- list()
    for (pathway_name in names(signatures$pathways)) {
      pathway_details[[pathway_name]] <- signatures$pathways[[pathway_name]]$genes
    }
    write_json(pathway_details, "results/signatures/pathway_genes.json", pretty = TRUE)
  }
  
  # 6. Create signature metadata
  metadata <- list(
    timestamp = Sys.time(),
    config = config,
    signature_counts = list(
      cmap_up = if (!is.null(signatures$cmap)) nrow(signatures$cmap$up) else 0,
      cmap_down = if (!is.null(signatures$cmap)) nrow(signatures$cmap$down) else 0,
      l1000_total = if (!is.null(signatures$l1000)) nrow(signatures$l1000) else 0,
      drug_query_total = if (!is.null(signatures$drug_query)) nrow(signatures$drug_query) else 0,
      pathways_analyzed = if (!is.null(signatures$pathways)) length(signatures$pathways) else 0
    ),
    files_created = list(
      "cmap_query_signature.csv" = "Primary CMap query signature",
      "ilincs_ranked_list.rnk" = "Ranked gene list for iLINCS",
      "drug_query_up.txt" = "Upregulated genes for drug tools",
      "drug_query_down.txt" = "Downregulated genes for drug tools",
      "pathway_summary.csv" = "Pathway enrichment summary"
    )
  )
  
  write_json(metadata, "results/signatures/signature_metadata.json", pretty = TRUE)
  
  log_info("Signatures exported to results/signatures/")
}

# Main execution function
main <- function() {
  log_info("Starting gene signature building")
  
  # Load configuration
  config <- load_config()
  
  # Load DESeq2 results
  de_results <- load_deseq2_results()
  
  # Load normalized counts
  normalized_counts <- load_normalized_counts()
  
  # Create different types of signatures
  signatures <- list()
  
  # 1. CMap signature
  signatures$cmap <- create_cmap_signature(de_results, config)
  
  # 2. L1000 signature
  signatures$l1000 <- create_l1000_signature(de_results, config)
  
  # 3. WGCNA signature (if normalized counts available)
  if (!is.null(normalized_counts)) {
    signatures$wgcna <- create_wgcna_signature(normalized_counts, de_results, config)
  }
  
  # 4. Pathway-based signature
  signatures$pathways <- create_pathway_signature(de_results, config)
  
  # 5. Optimized drug query signature
  signatures$drug_query <- create_drug_query_signature(signatures$cmap, signatures$l1000, config)
  
  # Export all signatures
  export_signatures(signatures, config)
  
  log_info("Gene signature building completed successfully")
}

# Run main function if script is executed directly
if (!interactive()) {
  main()
}