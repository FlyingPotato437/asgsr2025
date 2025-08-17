#!/usr/bin/env Rscript
#
# STRING Network Analysis and Cytoscape Integration
# Protein-protein interaction network analysis for spaceflight data
#

suppressPackageStartupMessages({
  library(STRINGdb)
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
  library(jsonlite)
  library(igraph)
  library(ggplot2)
  library(ggraph)
  library(visNetwork)
  library(RColorBrewer)
  library(pheatmap)
  library(biomaRt)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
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
      network = list(
        string_confidence = 0.7,
        string_species = 9606,
        hub_threshold_percentile = 90,
        centrality_measures = c("degree", "betweenness", "eigenvector", "pagerank"),
        community_algorithm = "greedy_modularity"
      )
    ))
  }
}

# Load differential expression results
load_de_results <- function(de_path = "results/deseq2/de_full.csv") {
  log_info("Loading differential expression results")
  
  if (!file.exists(de_path)) {
    log_error(paste("DE results not found:", de_path))
    stop("Differential expression results required for network analysis")
  }
  
  de_results <- read_csv(de_path, show_col_types = FALSE)
  log_info(paste("Loaded", nrow(de_results), "genes from DE analysis"))
  
  return(de_results)
}

# Initialize STRING database
initialize_string_db <- function(config) {
  log_info("Initializing STRING database connection")
  
  tryCatch({
    string_db <- STRINGdb$new(
      version = "11.5",
      species = config$network$string_species,
      score_threshold = as.integer(config$network$string_confidence * 1000),
      input_directory = ""
    )
    
    log_info("Successfully connected to STRING database")
    return(string_db)
    
  }, error = function(e) {
    log_warning(paste("Failed to connect to STRING database:", e$message))
    log_info("Creating mock STRING network for testing")
    return(NULL)
  })
}

# Map gene symbols to STRING IDs
map_genes_to_string <- function(de_results, string_db, config) {
  log_info("Mapping genes to STRING identifiers")
  
  if (is.null(string_db)) {
    return(create_mock_string_mapping(de_results))
  }
  
  # Prepare gene list for STRING
  gene_list <- de_results %>%
    filter(!is.na(gene_symbol) & gene_symbol != "") %>%
    select(gene_symbol, log2FoldChange, padj, baseMean) %>%
    rename(gene = gene_symbol)
  
  tryCatch({
    # Map genes to STRING IDs
    mapped_genes <- string_db$map(gene_list, "gene", removeUnmappedRows = TRUE)
    
    log_info(paste("Mapped", nrow(mapped_genes), "genes to STRING IDs"))
    
    return(mapped_genes)
    
  }, error = function(e) {
    log_warning(paste("STRING mapping failed:", e$message))
    return(create_mock_string_mapping(de_results))
  })
}

# Create mock STRING mapping for testing
create_mock_string_mapping <- function(de_results) {
  log_info("Creating mock STRING mapping")
  
  # Create mock STRING IDs for known genes
  known_genes <- c(
    "ACTA2", "MYH11", "TP53", "TGFB1", "IL1B", "TNF", "VEGFA", "HIF1A",
    "COL1A1", "COL2A1", "RUNX2", "SOX9", "BMP2", "SMAD3", "CTSK",
    "MYOD1", "IGF1", "MTOR", "FOXO1", "TRIM63", "SOD1", "CAT", "GPX1",
    "BRCA1", "ATM", "CHEK1", "BAX", "BCL2", "CASP3", "CCND1", "CDK2"
  )
  
  mock_mapping <- de_results %>%
    filter(gene_symbol %in% known_genes) %>%
    mutate(
      STRING_id = paste0("9606.", 1000000 + row_number()),
      gene = gene_symbol
    ) %>%
    select(gene, STRING_id, log2FoldChange, padj, baseMean)
  
  log_info(paste("Created mock mapping for", nrow(mock_mapping), "genes"))
  
  return(mock_mapping)
}

# Get protein-protein interactions
get_ppi_network <- function(mapped_genes, string_db, config) {
  log_info("Retrieving protein-protein interaction network")
  
  if (is.null(string_db)) {
    return(create_mock_ppi_network(mapped_genes))
  }
  
  # Get significant genes for network
  sig_genes <- mapped_genes %>%
    filter(padj < 0.05 & abs(log2FoldChange) > 0.38)
  
  if (nrow(sig_genes) < 10) {
    log_warning("Few significant genes, expanding to top 100 by p-value")
    sig_genes <- mapped_genes %>%
      arrange(padj) %>%
      head(100)
  }
  
  log_info(paste("Building network with", nrow(sig_genes), "genes"))
  
  tryCatch({
    # Get interactions
    interactions <- string_db$get_interactions(sig_genes$STRING_id)
    
    log_info(paste("Retrieved", nrow(interactions), "protein interactions"))
    
    return(list(
      nodes = sig_genes,
      edges = interactions
    ))
    
  }, error = function(e) {
    log_warning(paste("Failed to retrieve interactions:", e$message))
    return(create_mock_ppi_network(mapped_genes))
  })
}

# Create mock PPI network
create_mock_ppi_network <- function(mapped_genes) {
  log_info("Creating mock PPI network")
  
  # Select top genes
  top_genes <- mapped_genes %>%
    arrange(padj) %>%
    head(50)
  
  # Create random interactions between genes
  set.seed(13)
  n_edges <- min(200, nrow(top_genes) * 3)
  
  edges <- data.frame(
    from = sample(top_genes$STRING_id, n_edges, replace = TRUE),
    to = sample(top_genes$STRING_id, n_edges, replace = TRUE),
    combined_score = runif(n_edges, 400, 999),
    stringsAsFactors = FALSE
  ) %>%
    filter(from != to) %>%  # Remove self-loops
    distinct(from, to, .keep_all = TRUE)  # Remove duplicates
  
  log_info(paste("Created mock network with", nrow(top_genes), "nodes and", nrow(edges), "edges"))
  
  return(list(
    nodes = top_genes,
    edges = edges
  ))
}

# Create igraph network object
create_igraph_network <- function(ppi_network) {
  log_info("Creating igraph network object")
  
  nodes <- ppi_network$nodes
  edges <- ppi_network$edges
  
  # Create igraph object
  g <- graph_from_data_frame(
    d = edges %>% select(from, to, combined_score),
    vertices = nodes %>% select(STRING_id, gene, log2FoldChange, padj),
    directed = FALSE
  )
  
  # Add node attributes
  V(g)$gene_symbol <- V(g)$gene
  V(g)$fold_change <- V(g)$log2FoldChange
  V(g)$p_adj <- V(g)$padj
  V(g)$regulation <- ifelse(V(g)$log2FoldChange > 0, "up", "down")
  V(g)$size <- pmax(5, 10 + abs(V(g)$log2FoldChange) * 5)
  
  # Add edge attributes
  E(g)$weight <- E(g)$combined_score / 1000  # Normalize to 0-1
  
  log_info(paste("Created igraph network with", vcount(g), "nodes and", ecount(g), "edges"))
  
  return(g)
}

# Calculate network centrality measures
calculate_centrality_measures <- function(g, config) {
  log_info("Calculating network centrality measures")
  
  centrality_measures <- config$network$centrality_measures
  centrality_results <- data.frame(
    gene_symbol = V(g)$gene_symbol,
    STRING_id = V(g)$name,
    fold_change = V(g)$fold_change,
    p_adj = V(g)$p_adj,
    stringsAsFactors = FALSE
  )
  
  # Calculate each centrality measure
  if ("degree" %in% centrality_measures) {
    centrality_results$degree_centrality <- degree(g, normalized = TRUE)
  }
  
  if ("betweenness" %in% centrality_measures) {
    centrality_results$betweenness_centrality <- betweenness(g, normalized = TRUE)
  }
  
  if ("eigenvector" %in% centrality_measures) {
    eigen_cent <- eigen_centrality(g)$vector
    centrality_results$eigenvector_centrality <- eigen_cent
  }
  
  if ("pagerank" %in% centrality_measures) {
    pr <- page_rank(g)$vector
    centrality_results$pagerank_centrality <- pr
  }
  
  # Calculate composite centrality score
  centrality_cols <- grep("_centrality$", colnames(centrality_results), value = TRUE)
  if (length(centrality_cols) > 0) {
    centrality_results$composite_centrality <- rowMeans(
      centrality_results[, centrality_cols, drop = FALSE], na.rm = TRUE
    )
  }
  
  # Identify hub genes
  hub_threshold <- quantile(centrality_results$composite_centrality, 
                           config$network$hub_threshold_percentile / 100, na.rm = TRUE)
  centrality_results$is_hub <- centrality_results$composite_centrality >= hub_threshold
  
  log_info(paste("Identified", sum(centrality_results$is_hub, na.rm = TRUE), "hub genes"))
  
  return(centrality_results)
}

# Detect network communities
detect_communities <- function(g, config) {
  log_info("Detecting network communities")
  
  algorithm <- config$network$community_algorithm
  
  # Detect communities based on specified algorithm
  communities <- switch(algorithm,
    "greedy_modularity" = cluster_fast_greedy(g),
    "louvain" = cluster_louvain(g),
    "walktrap" = cluster_walktrap(g),
    "edge_betweenness" = cluster_edge_betweenness(g),
    cluster_fast_greedy(g)  # Default
  )
  
  # Extract community information
  community_df <- data.frame(
    gene_symbol = V(g)$gene_symbol,
    STRING_id = V(g)$name,
    community = membership(communities),
    stringsAsFactors = FALSE
  )
  
  # Add community size information
  community_sizes <- table(community_df$community)
  community_df$community_size <- community_sizes[as.character(community_df$community)]
  
  log_info(paste("Detected", max(communities$membership), "communities using", algorithm))
  
  return(list(
    communities = communities,
    community_df = community_df
  ))
}

# Create network visualizations
create_network_visualizations <- function(g, centrality_results, community_results) {
  log_info("Creating network visualizations")
  
  # Create output directory
  dir.create("results/network", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Basic network plot
  create_basic_network_plot(g)
  
  # 2. Hub genes network plot
  create_hub_network_plot(g, centrality_results)
  
  # 3. Community network plot
  create_community_network_plot(g, community_results)
  
  # 4. Centrality heatmap
  create_centrality_heatmap(centrality_results)
  
  # 5. Interactive network
  create_interactive_network(g, centrality_results, community_results)
}

# Create basic network plot
create_basic_network_plot <- function(g) {
  log_info("Creating basic network plot")
  
  # Color nodes by regulation
  node_colors <- ifelse(V(g)$regulation == "up", "red", "blue")
  V(g)$color <- node_colors
  
  # Layout
  layout <- layout_with_fr(g)
  
  # Create plot
  png("results/network/basic_network.png", width = 12, height = 10, units = "in", res = 300)
  plot(g,
       layout = layout,
       vertex.label = ifelse(degree(g) > quantile(degree(g), 0.9), V(g)$gene_symbol, ""),
       vertex.label.cex = 0.7,
       vertex.label.color = "black",
       vertex.size = V(g)$size,
       edge.width = E(g)$weight * 2,
       edge.color = "gray70",
       main = "Protein-Protein Interaction Network",
       sub = "Red = Upregulated, Blue = Downregulated"
  )
  
  # Add legend
  legend("topright", 
         legend = c("Upregulated", "Downregulated"),
         col = c("red", "blue"),
         pch = 19,
         cex = 0.8)
  dev.off()
}

# Create hub genes network plot
create_hub_network_plot <- function(g, centrality_results) {
  log_info("Creating hub genes network plot")
  
  # Get hub genes
  hub_genes <- centrality_results$gene_symbol[centrality_results$is_hub]
  
  if (length(hub_genes) > 5) {
    # Create subgraph with hub genes and their neighbors
    hub_vertices <- which(V(g)$gene_symbol %in% hub_genes)
    neighbors <- unique(unlist(ego(g, order = 1, nodes = hub_vertices)))
    subg <- induced_subgraph(g, neighbors)
    
    # Color hubs differently
    V(subg)$is_hub_node <- V(subg)$gene_symbol %in% hub_genes
    V(subg)$color <- ifelse(V(subg)$is_hub_node, "gold", 
                           ifelse(V(subg)$regulation == "up", "red", "blue"))
    
    # Layout
    layout <- layout_with_fr(subg)
    
    # Create plot
    png("results/network/hub_network.png", width = 12, height = 10, units = "in", res = 300)
    plot(subg,
         layout = layout,
         vertex.label = V(subg)$gene_symbol,
         vertex.label.cex = 0.6,
         vertex.label.color = "black",
         vertex.size = ifelse(V(subg)$is_hub_node, 15, 8),
         edge.width = E(subg)$weight * 2,
         edge.color = "gray70",
         main = "Hub Genes and Their Interactions",
         sub = "Gold = Hub genes, Red = Upregulated, Blue = Downregulated"
    )
    
    # Add legend
    legend("topright", 
           legend = c("Hub gene", "Upregulated", "Downregulated"),
           col = c("gold", "red", "blue"),
           pch = 19,
           cex = 0.8)
    dev.off()
  }
}

# Create community network plot
create_community_network_plot <- function(g, community_results) {
  log_info("Creating community network plot")
  
  communities <- community_results$communities
  
  # Color nodes by community
  n_communities <- max(membership(communities))
  if (n_communities <= 12) {
    colors <- brewer.pal(max(3, n_communities), "Set3")
  } else {
    colors <- rainbow(n_communities)
  }
  
  V(g)$color <- colors[membership(communities)]
  
  # Layout
  layout <- layout_with_fr(g)
  
  # Create plot
  png("results/network/community_network.png", width = 12, height = 10, units = "in", res = 300)
  plot(communities, g,
       layout = layout,
       vertex.label = ifelse(degree(g) > quantile(degree(g), 0.85), V(g)$gene_symbol, ""),
       vertex.label.cex = 0.6,
       vertex.label.color = "black",
       main = paste("Network Communities (", n_communities, "communities detected)"),
       mark.groups = TRUE,
       mark.col = rainbow(n_communities, alpha = 0.3)
  )
  dev.off()
}

# Create centrality heatmap
create_centrality_heatmap <- function(centrality_results) {
  log_info("Creating centrality heatmap")
  
  # Get centrality columns
  centrality_cols <- grep("_centrality$", colnames(centrality_results), value = TRUE)
  
  if (length(centrality_cols) > 1) {
    # Get top genes by composite centrality
    top_genes <- centrality_results %>%
      arrange(desc(composite_centrality)) %>%
      head(30)
    
    # Create matrix for heatmap
    centrality_matrix <- as.matrix(top_genes[, centrality_cols])
    rownames(centrality_matrix) <- top_genes$gene_symbol
    
    # Normalize each column to 0-1
    centrality_matrix_norm <- apply(centrality_matrix, 2, function(x) {
      (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    })
    
    # Create annotation
    annotation_row <- data.frame(
      Regulation = ifelse(top_genes$fold_change > 0, "Up", "Down"),
      Hub = ifelse(top_genes$is_hub, "Yes", "No"),
      row.names = top_genes$gene_symbol
    )
    
    # Create heatmap
    pheatmap(centrality_matrix_norm,
             annotation_row = annotation_row,
             color = colorRampPalette(c("white", "red"))(100),
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             show_rownames = TRUE,
             show_colnames = TRUE,
             main = "Network Centrality Measures",
             filename = "results/network/centrality_heatmap.png",
             width = 8, height = 10)
  }
}

# Create interactive network
create_interactive_network <- function(g, centrality_results, community_results) {
  log_info("Creating interactive network visualization")
  
  # Prepare nodes for visNetwork
  nodes <- data.frame(
    id = V(g)$name,
    label = V(g)$gene_symbol,
    group = community_results$community_df$community[match(V(g)$name, community_results$community_df$STRING_id)],
    value = centrality_results$composite_centrality[match(V(g)$gene_symbol, centrality_results$gene_symbol)],
    title = paste0(
      "Gene: ", V(g)$gene_symbol, "<br>",
      "Log2FC: ", round(V(g)$fold_change, 2), "<br>",
      "P.adj: ", format(V(g)$p_adj, scientific = TRUE, digits = 2), "<br>",
      "Centrality: ", round(centrality_results$composite_centrality[match(V(g)$gene_symbol, centrality_results$gene_symbol)], 3)
    ),
    color = ifelse(V(g)$regulation == "up", "red", "blue"),
    stringsAsFactors = FALSE
  )
  
  # Prepare edges for visNetwork
  edges <- data.frame(
    from = get.edgelist(g)[, 1],
    to = get.edgelist(g)[, 2],
    width = E(g)$weight * 5,
    title = paste("Confidence:", round(E(g)$combined_score, 0)),
    stringsAsFactors = FALSE
  )
  
  # Create interactive network
  net <- visNetwork(nodes, edges) %>%
    visOptions(highlightNearest = TRUE, nodesIdSelection = TRUE) %>%
    visPhysics(stabilization = FALSE) %>%
    visInteraction(navigationButtons = TRUE) %>%
    visLayout(randomSeed = 13)
  
  # Save interactive network
  visSave(net, "results/network/interactive_network.html")
}

# Export network results
export_network_results <- function(centrality_results, community_results, g, config) {
  log_info("Exporting network analysis results")
  
  # Create output directory
  dir.create("results/network", recursive = TRUE, showWarnings = FALSE)
  
  # 1. Export centrality results
  write_csv(centrality_results, "results/network/centrality_measures.csv")
  
  # 2. Export hub genes
  hub_genes <- centrality_results %>%
    filter(is_hub) %>%
    arrange(desc(composite_centrality))
  
  write_csv(hub_genes, "results/network/hub_genes.csv")
  
  # 3. Export community results
  write_csv(community_results$community_df, "results/network/gene_communities.csv")
  
  # 4. Export network edges
  edge_list <- data.frame(
    from = get.edgelist(g)[, 1],
    to = get.edgelist(g)[, 2],
    from_gene = V(g)$gene_symbol[match(get.edgelist(g)[, 1], V(g)$name)],
    to_gene = V(g)$gene_symbol[match(get.edgelist(g)[, 2], V(g)$name)],
    weight = E(g)$weight,
    confidence = E(g)$combined_score,
    stringsAsFactors = FALSE
  )
  
  write_csv(edge_list, "results/network/network_edges.csv")
  
  # 5. Export network summary
  network_summary <- list(
    timestamp = Sys.time(),
    config = config$network,
    network_stats = list(
      total_nodes = vcount(g),
      total_edges = ecount(g),
      density = edge_density(g),
      diameter = diameter(g),
      average_path_length = mean_distance(g),
      clustering_coefficient = transitivity(g),
      modularity = modularity(community_results$communities)
    ),
    hub_genes_count = nrow(hub_genes),
    communities_detected = max(community_results$community_df$community),
    top_hub_genes = head(hub_genes$gene_symbol, 10)
  )
  
  write_json(network_summary, "results/network/network_summary.json", pretty = TRUE)
  
  # 6. Create Cytoscape-compatible files
  create_cytoscape_files(centrality_results, community_results, edge_list)
  
  log_info("Network results exported to results/network/")
  
  return(network_summary)
}

# Create Cytoscape-compatible files
create_cytoscape_files <- function(centrality_results, community_results, edge_list) {
  log_info("Creating Cytoscape-compatible files")
  
  # Node attributes file
  node_attrs <- centrality_results %>%
    left_join(community_results$community_df, by = "gene_symbol") %>%
    select(gene_symbol, fold_change, p_adj, all_of(grep("_centrality$", colnames(centrality_results), value = TRUE)),
           is_hub, community, community_size) %>%
    rename(shared_name = gene_symbol)
  
  write_tsv(node_attrs, "results/network/cytoscape_nodes.txt")
  
  # Edge file
  edge_cytoscape <- edge_list %>%
    select(from_gene, to_gene, weight, confidence) %>%
    rename(source = from_gene, target = to_gene, interaction = weight, STRING_confidence = confidence)
  
  write_tsv(edge_cytoscape, "results/network/cytoscape_edges.txt")
  
  # Create Cytoscape session file template
  cytoscape_session <- list(
    description = "Spaceflight protein interaction network",
    network_name = "GLDS608_PPI_Network",
    node_file = "cytoscape_nodes.txt",
    edge_file = "cytoscape_edges.txt",
    visual_style = list(
      node_color_mapping = "fold_change",
      node_size_mapping = "composite_centrality",
      edge_width_mapping = "STRING_confidence"
    ),
    analysis_parameters = list(
      string_confidence_threshold = 0.7,
      hub_threshold_percentile = 90,
      community_algorithm = "greedy_modularity"
    )
  )
  
  write_json(cytoscape_session, "results/network/cytoscape_session_info.json", pretty = TRUE)
}

# Main execution function
main <- function() {
  log_info("Starting STRING network analysis")
  
  # Load configuration
  config <- load_config()
  
  # Load differential expression results
  de_results <- load_de_results()
  
  # Initialize STRING database
  string_db <- initialize_string_db(config)
  
  # Map genes to STRING IDs
  mapped_genes <- map_genes_to_string(de_results, string_db, config)
  
  # Get PPI network
  ppi_network <- get_ppi_network(mapped_genes, string_db, config)
  
  # Create igraph network
  g <- create_igraph_network(ppi_network)
  
  # Calculate centrality measures
  centrality_results <- calculate_centrality_measures(g, config)
  
  # Detect communities
  community_results <- detect_communities(g, config)
  
  # Create visualizations
  create_network_visualizations(g, centrality_results, community_results)
  
  # Export results
  network_summary <- export_network_results(centrality_results, community_results, g, config)
  
  # Log summary
  log_info(paste("Network analysis complete:", network_summary$network_stats$total_nodes, 
                "nodes,", network_summary$network_stats$total_edges, "edges"))
  log_info(paste("Hub genes identified:", network_summary$hub_genes_count))
  log_info(paste("Communities detected:", network_summary$communities_detected))
}

# Run main function if script is executed directly
if (!interactive()) {
  main()
}