# INSULIN - APOPTOSIS 
library(igraph)
library(dplyr)


#SIMILAR. NODES
# Extract KEGG identifiers
ids_ap <- igraph::V(g_annotated_ap)$name
ids_ins <- igraph::V(g_annotated_ins)$name

# Shared nodes
shared_ids <- intersect(ids_ap, ids_ins)

# Number of nodes
length(ids_ap)
length(ids_ins)
length(shared_ids)

# Shared genes
shared_genes <- data.frame(
  KEGG_ID = shared_ids,
  HGNC_apoptosis = igraph::V(g_annotated_ap)$hgnc_symbol[
    match(shared_ids, ids_ap)
  ],
  HGNC_insulin = igraph::V(g_annotated_ins)$hgnc_symbol[
    match(shared_ids, ids_ins)
  ]
)

# Edge attributes
igraph::edge_attr_names(g_annotated_ap)
igraph::edge_attr_names(g_annotated_ins)

# Number of edges
igraph::ecount(g_annotated_ap)
igraph::ecount(g_annotated_ins)

# Copy apoptosis network
g_ap_int <- g_annotated_ap

# Copy insulin network
g_ins_int <- g_annotated_ins

# Add pathway information to edges
E(g_ap_int)$pathway <- "Apoptosis"
E(g_ins_int)$pathway <- "Insulin"

# Add node membership
V(g_ap_int)$pathway_membership <- "Apoptosis"
V(g_ins_int)$pathway_membership <- "Insulin"

# Integrate networks
g_integrated <- igraph::union(
  g_ap_int,
  g_ins_int,
  byname = TRUE
)

#VERIFY PATHWAY DIMENTIONS
# Number of nodes
igraph::vcount(g_integrated)

# Number of edges
igraph::ecount(g_integrated)

# Directed network?
igraph::is_directed(g_integrated)

# Node attributes
igraph::vertex_attr_names(g_integrated)

# Edge attributes
igraph::edge_attr_names(g_integrated)

# Inspect shared nodes
shared_nodes_integrated <- igraph::as_data_frame(
  g_integrated,
  what = "vertices"
) |> 
  filter(name %in% shared_ids)

# Node membership table
membership_ap <- data.frame(
  name = V(g_annotated_ap)$name,
  apoptosis = TRUE
)

membership_ins <- data.frame(
  name = V(g_annotated_ins)$name,
  insulin = TRUE
)

membership_table <- full_join(
  membership_ap,
  membership_ins,
  by = "name"
) |> 
  mutate(
    apoptosis = coalesce(apoptosis, FALSE),
    insulin = coalesce(insulin, FALSE),
    pathway_membership = case_when(
      apoptosis & insulin ~ "Both",
      apoptosis ~ "Apoptosis",
      insulin ~ "Insulin"
    )
  )

table(membership_table$pathway_membership)

# Assign edge provenance
E(g_integrated)$pathway_membership <- dplyr::case_when(
  !is.na(E(g_integrated)$pathway_1) &
    !is.na(E(g_integrated)$pathway_2) ~ "Both",
  
  !is.na(E(g_integrated)$pathway_1) ~ "Apoptosis",
  
  !is.na(E(g_integrated)$pathway_2) ~ "Insulin"
)

# Check distribution
table(E(g_integrated)$pathway_membership)

# Consolidate common edge attributes
edge_attributes <- c(
  "from_legacy",
  "to_legacy",
  "type",
  "subtype",
  "type_from",
  "type_to"
)

V(g_integrated)$pathway_membership <-
  membership_table$pathway_membership[
    match(
      V(g_integrated)$name,
      membership_table$name
    )
  ]

table(V(g_integrated)$pathway_membership, useNA = "always")

set.seed(123)

ggraph(
  g_integrated,
  layout = "fr"
) +
  geom_edge_link(
    aes(color = pathway_membership),
    alpha = 0.35,
    linewidth = 0.4,
    show.legend = TRUE
  ) +
  geom_node_point(
    aes(color = pathway_membership),
    size = 2.5
  ) +
  scale_color_manual(
    values = c(
      "Apoptosis" = "#3686C8",
      "Insulin" = "#D58AB5",
      "Both" = "#269B79"
    )
  ) +
  scale_edge_color_manual(
    values = c(
      "Apoptosis" = "#3686C8",
      "Insulin" = "#D58AB5",
      "Both" = "#269B79"
    )
  ) +
  labs(
    title = "Integrated Apoptosis–Insulin Network",
    color = "Node membership",
    edge_color = "Edge origin"
  ) +
  theme_void()


# WITH GENE NAMES 
V(g_integrated)$hgnc_symbol <- dplyr::coalesce(
  V(g_integrated)$hgnc_symbol_1,
  V(g_integrated)$hgnc_symbol_2
)

V(g_integrated)$label <- ifelse(
  !is.na(V(g_integrated)$hgnc_symbol),
  V(g_integrated)$hgnc_symbol,
  V(g_integrated)$name
)

ggraph(g_integrated, layout = "stress") +
  geom_edge_link(
    aes(color = pathway_membership),
    alpha = 0.5,
    arrow = arrow(length = unit(1.5, "mm")),
    end_cap = circle(2, "mm")
  ) +
  geom_node_point(
    aes(fill = pathway_membership),
    shape = 21,
    size = 4,
    color = "black"
  ) +
  geom_node_text(
    aes(label = label),
    repel = TRUE,
    size = 2.5
  ) +
  scale_fill_manual(values = c(
    "Apoptosis" = "#3686C8",
    "Insulin" = "#D58AB5",
    "Both" = "#269B79"
  )) +
  scale_edge_color_manual(values = c(
    "Apoptosis" = "#3686C8",
    "Insulin" = "#D58AB5",
    "Both" = "#269B79"
  )) +
  theme_void() +
  labs(
    title = "Integrated Apoptosis–Insulin Network",
    fill = "Pathway membership",
    edge_color = "Pathway"
  )




