#PUNKEGGER

library(punKEGGer)
library(tidyverse)
library(ggraph)
library(tidygraph)
library(tidyr)
library(xml2)
library(biomaRt)
library(dplyr)

#--- apoptosis ---
# Step 1: Fetch KGML from KEGG using KEGGREST
kgml_ap <- fetch_kegg_kgml("hsa04210")

# Step 2: Get original KEGG layout (coordinates)
layout_ap <- layout_kegg(kgml_ap)

# Step 3: Build raw network (non-expanded) and extract node info
g_ap <- combine_kegg_network(kgml_ap) # Nwtwork at KEGG entry level
node_info_ap <- extract_kegg_nodes(kgml_ap) #Info about each KEGG

# Visualize non-expanded network
set.seed(123)

plot(g_ap,
     layout = igraph::layout_with_fr(g_ap),
     vertex.size = 8,
     vertex.color = "#ff74c3",
     vertex.frame.color = NA,
     vertex.label.cex = 0.5,
     vertex.label.color = "black",
     edge.arrow.size = 0.2,
     edge.color = "grey70",
     edge.width = 0.8,
     main = "Non-expanded network")

# Separate multiple molecular identifiers in the same KEGG entry
kegg_ids_ap <-
  node_info_ap |> 
  mutate(kegg_ids_ap = stringr::str_split(kegg_id, "\\+ | ")) |> 
  tidyr::unnest(kegg_ids_ap)

# Step 4: Expand group/multi-gene entries into individual genes
g_ex_ap <- expand_metagraph(g_ap, node_info_ap, node_types = c("gene", "compound"))

# Step 5: Create dictionary for gene annotation

# Connect to human Ensembl genes dataset
ensembl_ap <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Extract Entrez IDs from KEGG pathway
entrez_ids_ap <- sub("hsa:", "", kegg_ids_ap$kegg_id)

# Download gene dictionary with ensembl, hgnc and entrez identifiers

kegg_dict_ap <- biomaRt::getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol", "entrezgene_id"),
  filters = "entrezgene_id",
  values = entrez_ids_ap,
  mart = ensembl_ap
)

# Adapt dictionary to punKEGGer format 
kegg_dict_ap <- kegg_dict_ap %>%
  rename(ensembl_id = ensembl_gene_id, entrez_id = entrezgene_id) %>%
  mutate(kegg_id = paste0("hsa:", entrez_id)) %>%
  distinct() %>% # remove duplicates
  as_tibble()

# Step 6: Annotate expanded network with HGNC

# Create dictionary linking KEGG entries to molecular identifiers
meta_dict_ap <- create_meta_dict(node_info_ap, kegg_dict_ap) 

# Add HGNC to the expanded netrork
g_annotated_ap <- annotate_kegg_graph(g_ex_ap, meta_dict_ap, identifiers = c("hgnc_symbol"))

# Step 7: Add layout and visualize
g_annotated_layout_ap <- add_kegg_layout(g_annotated_ap, layout_ap)

# Identify nodes with missing KEGG coordinates
nodes_without_layout_ap <- g_annotated_layout_ap |> 
  tidygraph::activate(nodes) |> 
  as_tibble() |> 
  filter(is.na(x) | is.na(y))

# Exclude nodes with missing coordinates for visualization
g_annotated_layout_ap <- g_annotated_layout_ap |> 
  tidygraph::activate(nodes) |> 
  filter(!is.na(x) & !is.na(y))

# Visualize expanded network using original KEGG coordinates
plot_kegg_graph(g_annotated_layout_ap, id = hgnc_symbol) +
  labs(title = "PunKEGGer Expanded network", subtitle = "Apoptosis pathway") +
  theme_void() +
  theme(
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 12),
    legend.position = "bottom",
    legend.text = element_text(size = 9)
  )


# -------------------------------------------
# COMPARISON BETWEEN NON EXPANDED AND EXPANDED NETWORKS

# Total number of nodes before and after expansion
igraph::vcount(g_ap)
igraph::vcount(g_ex_ap)

# Total number of edges before and after expansion
igraph::ecount(g_ap)
igraph::ecount(g_ex_ap)


# Table comparing network before and after expansion
network_comparison_ap <- data.frame(
  network = c("Non-expanded", "Expanded"),
  nodes = c(igraph::vcount(g_ap), igraph::vcount(g_ex_ap)),
  edges = c(igraph::ecount(g_ap), igraph::ecount(g_ex_ap)),
  mean_degree = c(mean(igraph::degree(g_ap)), mean(igraph::degree(g_ex_ap)))
)


# Calculate fold change of expanded vs non-expanded network
network_comparison_ap <- network_comparison_ap %>%
  mutate(
    nodes_foldch = nodes / first(nodes),
    edges_foldch = edges / first(edges),
    mean_degree_foldch = mean_degree / first(mean_degree)
  )


# Data frame with degree of each node in both networks
degree_df_ap <- data.frame(degree = c(igraph::degree(g_ap), igraph::degree(g_ex_ap)),
                           network = rep(
                             c("Non-expanded", "Expanded"),
                             c(igraph::vcount(g_ap), igraph::vcount(g_ex_ap))
                           )) |> 
  arrange(desc(degree))

degree_frequency_ap <- degree_df_ap |>
  dplyr::count(network, degree) |>
  dplyr::group_by(network) |>
  dplyr::mutate(
    percentage = n / sum(n) * 100
  ) |>
  dplyr::ungroup()

p2 <- ggplot(
  degree_frequency_ap,
  aes(
    x = degree,
    y = percentage,
    fill = network
  )
) +
  geom_col(
    position = "dodge",
    alpha = 0.8,
    width = 0.85
  ) +
  scale_fill_manual(
    values = c(
      "Non-expanded" = "#F78DA0",
      "Expanded" = "#C61BA0"
    )
  ) +
  scale_x_continuous(
    breaks = scales::pretty_breaks()
  ) +
  labs(
    title = "Degree distribution - Apoptosis",
    x = "Degree",
    y = "Percentage of nodes (%)",
    fill = "Network"
  ) +
  theme_classic()

degree_frequency_ap |>
  dplyr::arrange(network, degree) |> 
  print(n=26)

#CDF cumulative distribution function 
cdf_ap <- degree_df_ap |>
  dplyr::count(network, degree) |>
  dplyr::group_by(network) |>
  dplyr::arrange(degree, .by_group = TRUE) |>
  dplyr::mutate(
    cumulative_frequency = cumsum(n),
    cdf = cumulative_frequency / sum(n),
    cdf_percentage = cdf * 100
  ) |>
  dplyr::ungroup() |> 
  print(n=26)

p1 <- ggplot(
  cdf_ap,
  aes(
    x = degree,
    y = cdf,
    color = network
  )
) +
  geom_step(
    linewidth = 1.1
  ) +
  scale_color_manual(
    values = c(
      "Non-expanded" = "#F78DA0",
      "Expanded" = "#C61BA0"
    )
  ) +
  labs(
    title = "Cumulative degree distribution - Apoptosis",
    x = "Degree",
    y = "Cumulative probability",
    color = "Network"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  theme_classic()

# Identify compounds in expanded network
print(g_ex_ap, n=133)
igraph::V(g_ex_ap)$name[grepl("^cpd:", igraph::V(g_ex_ap)$name)]



# Identify compounds in the network used that appear in the visualization
igraph::V(g_annotated_layout_ap)$name[grepl("^cpd:", igraph::V(g_annotated_layout_ap)$name)]

# ----------------------------
# NETWORK CONNECTIVITY

# Number of connected components
components_ap <- igraph::components(g_ex_ap, mode = "weak")


# Size of the largest connected component
max(components_ap$csize)

# Relative size of the largest connected component
max(components_ap$csize) / igraph::vcount(g_ex_ap)


# -------------------------------------------
# COMMUNITY DETECTION


# Identify communities based on nw connectivity
set.seed(123)

g_annotated_ap_comm <- g_annotated_ap |> 
  activate(nodes) |> 
  mutate(infomap = group_infomap())

print(as.data.frame(g_annotated_ap_comm))

# Number and size of communities
g_annotated_ap_comm |> 
  as.data.frame() |> 
  count(infomap, sort = TRUE)


# ------------------------------
# DEGREE CENTRALITY
# Calculate number of connections per node
g_annotated_ap_comm <- g_annotated_ap_comm |> 
  mutate(degree = centrality_degree(mode = "all"))


# Identify the nodes with highest degree centrality per community
df_ap <- g_annotated_ap_comm |> 
  as_tibble() |> 
  group_by(infomap) |> 
  filter(degree == max(degree)) |> 
  arrange(infomap)

print(df_ap)

df_ap[df_ap$degree == max(df_ap$degree), ]

# Rank nodes according to degree centrality
g_annotated_ap_comm |> 
  as.data.frame() |> 
  arrange(desc(degree))

# Number and size of communities
g_annotated_ap_comm |> 
  as.data.frame() |> 
  count(infomap, sort = TRUE) 

communities_ap <- igraph::cluster_infomap(g_annotated_ap)

# Community membership of each node
head(catalog_ap)

view(catalog_ap) 

# Number of nodes in each community
table(catalog_ap$community)

# Number of communities
length(unique(catalog_ap$community))

membership_ap <- data.frame(
  name = names(igraph::membership(communities_ap)),
  community = as.integer(igraph::membership(communities_ap)))

#community of each node 
edges_ap <- igraph::as_data_frame(
  g_annotated_ap,
  what = "edges")

#connections between communities 
edges_communities_ap <- edges_ap |> 
   dplyr::select(from, to) |> 
  dplyr::left_join(
    membership_ap,
    by = c("from" = "name")) |> 
  dplyr::rename(community_from = community) |> 
  dplyr::left_join(
    membership_ap,
    by = c("to" = "name") ) |> 
  dplyr::rename(community_to = community)

#connections between different communities 
cross_community_edges_ap <- edges_communities_ap |> 
  dplyr::filter(community_from != community_to)

head(cross_community_edges_ap)

nrow(cross_community_edges_ap)

#genes as connectors
connector_genes_ap <- dplyr::bind_rows(
   cross_community_edges_ap |> 
    dplyr::transmute(
      name = from,
      connected_community = community_to ),
  cross_community_edges_ap |> 
    dplyr::transmute(
      name = to,
      connected_community = community_from )) |> 
  dplyr::group_by(name) |> 
  dplyr::summarise(
    n_other_communities = dplyr::n_distinct(
      connected_community ),
    n_intercommunity_edges = dplyr::n(),
    .groups = "drop" ) |> 
  dplyr::left_join(
    data.frame(
      name = V(g_annotated_ap)$name,
      hgnc_symbol = V(g_annotated_ap)$hgnc_symbol ),
    by = "name" ) |> 
  dplyr::arrange(
    desc(n_other_communities),
    desc(n_intercommunity_edges) )

head(connector_genes_ap, 20)
connector_genes_ap$n_intercommunity_edges
sum(connector_genes_ap$n_other_communities)


# -------------------------------------------
# CENTRALITY ANALYSIS
# Degree centrality
degree_ap <- igraph::degree(
  g_annotated_ap,
  mode = "all"
)

# In-degree
indegree_ap <- igraph::degree(
  g_annotated_ap,
  mode = "in"
)

# Out-degree
outdegree_ap <- igraph::degree(
  g_annotated_ap,
  mode = "out"
)

# Betweenness centrality
betweenness_ap <- igraph::betweenness(
  g_annotated_ap,
  directed = TRUE,
  weights = NA
)

# Community detection
set.seed(123)

communities_ap <- igraph::cluster_infomap(
  g_annotated_ap
)


#--------- 
# NODE TYPE DISTRIBUTION
g_annotated_ap |>
  tidygraph::activate(nodes) |>
  as_tibble() |>
  count(type, sort = TRUE)

# Genes without HGNC annotation
g_annotated_ap |>
  tidygraph::activate(nodes) |>
  as_tibble() |>
  summarise(
    total_nodes = n(),
    annotated_genes = sum(!is.na(hgnc_symbol) & hgnc_symbol != ""),
    missing_hgnc = sum(is.na(hgnc_symbol) | hgnc_symbol == "")
  )

# Check duplicated HGNC symbols
g_annotated_ap |>
  tidygraph::activate(nodes) |>
  as_tibble() |>
  filter(!is.na(hgnc_symbol), hgnc_symbol != "") |>
  count(hgnc_symbol, sort = TRUE) |>
  filter(n > 1)

# -------------------------------------------
# CREATE NODE-LEVEL CATALOG
catalog_ap <- data.frame(
  node_id = igraph::V(g_annotated_ap)$name,
  meta_id = igraph::V(g_annotated_ap)$meta_id,
  type = igraph::V(g_annotated_ap)$type,
  hgnc_symbol = igraph::V(g_annotated_ap)$hgnc_symbol,
  
  degree = as.numeric(degree_ap),
  in_degree = as.numeric(indegree_ap),
  out_degree = as.numeric(outdegree_ap),
  betweenness = as.numeric(betweenness_ap),
  
  community = as.integer(
    igraph::membership(communities_ap)
  )
)

# Keep annotated genes only
catalog_genes_ap <- catalog_ap |>
  filter(
    !is.na(hgnc_symbol),
    hgnc_symbol != ""
  ) |>
  arrange(desc(degree), desc(betweenness))

# Inspect results
head(catalog_genes_ap, 130)

# Check genes sharing the same KEGG meta_id

catalog_genes_ap |>
  dplyr::group_by(meta_id) |>
  dplyr::filter(dplyr::n() > 1) |>
  dplyr::arrange(meta_id, hgnc_symbol) |>
  dplyr::select(
    meta_id,
    hgnc_symbol,
    degree,
    in_degree,
    out_degree,
    betweenness
  )

catalog_genes_ap |> arrange(desc(degree))

correlation_ap <- cor.test(
  catalog_genes_ap$degree,
  catalog_genes_ap$betweenness,
  method = "spearman",
  exact = FALSE
)

correlation_ap

ggplot(catalog_genes_ap, aes(x = degree)) +
  geom_histogram(
    binwidth = 1,
    fill = "#D66BA0",
    color = "white"
  ) +
  labs(
    title = "Degree distribution - Apoptosis",
    x = "Degree",
    y = "Number of genes"
  ) +
  theme_classic()

ggplot(
  catalog_genes_ap,
  aes(x = degree, y = betweenness)
) +
  geom_point(
    color = "#D66BA0",
    size = 2.5,
    alpha = 0.8
  ) +
  scale_y_continuous(
    trans = "log1p"
  ) +
  labs(
    title = "Degree vs Betweenness - Apoptosis",
    x = "Degree",
    y = "Betweenness centrality (log1p)"
  ) +
  theme_classic()


# Check identical topological profiles
# among genes from the same KEGG entry

meta_id_check_ap <- catalog_genes_ap |>
  dplyr::group_by(meta_id) |>
  dplyr::summarise(
    n_genes = dplyr::n(),
    
    degree_values = dplyr::n_distinct(degree),
    
    indegree_values = dplyr::n_distinct(in_degree),
    
    outdegree_values = dplyr::n_distinct(out_degree),
    
    betweenness_values = dplyr::n_distinct(betweenness),
    
    .groups = "drop"
  ) |>
  dplyr::filter(n_genes > 1) |>
  dplyr::arrange(desc(n_genes))

meta_id_check_ap

# -------------------------------------------
# CHECK IDENTICAL NEIGHBORHOODS

shared_meta_ap <- catalog_genes_ap |>
  dplyr::group_by(meta_id) |>
  dplyr::filter(dplyr::n() > 1) |>
  dplyr::ungroup()

neighborhood_check_ap <- shared_meta_ap |>
  dplyr::group_by(meta_id) |>
  dplyr::summarise(
    genes = paste(hgnc_symbol, collapse = ", "),
    
    identical_in_neighbors = {
      profiles <- lapply(node_id, function(x) {
        sort(igraph::as_ids(
          igraph::neighbors(
            g_annotated_ap,
            v = x,
            mode = "in"
          )
        ))
      })
      
      all(vapply(
        profiles[-1],
        identical,
        logical(1),
        profiles[[1]]
      ))
    },
    
    identical_out_neighbors = {
      profiles <- lapply(node_id, function(x) {
        sort(igraph::as_ids(
          igraph::neighbors(
            g_annotated_ap,
            v = x,
            mode = "out"
          )
        ))
      })
      
      all(vapply(
        profiles[-1],
        identical,
        logical(1),
        profiles[[1]]
      ))
    },
    
    .groups = "drop"
  )

neighborhood_check_ap

# -------------------------------------------
# SENSITIVITY ANALYSIS - APOPTOSIS

# Count genes per KEGG entry
catalog_sensitivity_ap <- catalog_genes_ap |>
  dplyr::group_by(meta_id) |>
  dplyr::mutate(
    genes_per_entry = dplyr::n()
  ) |>
  dplyr::ungroup()

# Keep one representative per KEGG entry
catalog_unique_ap <- catalog_sensitivity_ap |>
  dplyr::distinct(
    meta_id,
    .keep_all = TRUE
  )

# Original gene-level correlation
cor_all_ap <- cor.test(
  catalog_genes_ap$degree,
  catalog_genes_ap$betweenness,
  method = "spearman",
  exact = FALSE
)

# One observation per KEGG entry
cor_unique_ap <- cor.test(
  catalog_unique_ap$degree,
  catalog_unique_ap$betweenness,
  method = "spearman",
  exact = FALSE
)

# Compare results
sensitivity_comparison_ap <- data.frame(
  analysis = c(
    "All expanded genes",
    "One observation per KEGG entry"
  ),
  observations = c(
    nrow(catalog_genes_ap),
    nrow(catalog_unique_ap)
  ),
  spearman_rho = c(
    unname(cor_all_ap$estimate),
    unname(cor_unique_ap$estimate)
  ),
  p_value = c(
    cor_all_ap$p.value,
    cor_unique_ap$p.value
  )
)




