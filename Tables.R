library(flextable)
library("dplyr")


Insulin <- rep("Insulin", 7)
names(Insulin) <- colnames(network_comparison)

Apoptosis <- rep("Apoptosis", 7)
names(Apoptosis) <- colnames(network_comparison_ap)

x <- rbind(
  Insulin,
  network_comparison |> 
    mutate(across(where(is.numeric), \(x) round(x, digits = 2))), 
  Apoptosis,
  network_comparison_ap |> 
    mutate(across(where(is.numeric), \(x) round(x, digits = 2)))
)

colnames(x) <- gsub("(.*)_(.*)","\\1 \\2",stringr::str_to_title(colnames(x)))
x <- x |> 
  rename("Mean degree foldch" = `Mean_degree foldch`) 

x |> 
flextable() |> 
  merge_at(i=1, j=1:7, part = "body") |> 
  merge_at(i=4, j=1:7, part = "body") |> 
  bold(part = "header", j = 1:7) |> 
  bold(i=1, j=1, bold=TRUE, part = "body") |> 
  bold(i=4, j=1, bold=TRUE, part = "body") 

#----- APOPTOSIS ----------
#------ COMMUNITY DETECTION 
g_annotated_ap_comm |> 
  as.data.frame() |> 
  count(infomap, sort = TRUE) |> 
  flextable()

df_ap |> 
  as.data.frame() |> 
  rename("community"=infomap) |> 
  arrange(desc(degree)) |> 
  flextable()

colnames(g_annotated_ap_comm) <-
  gsub("(.*)_(.*)","\\1 \\2",stringr::str_to_title(colnames(g_annotated_ap_comm)))



g_annotated_ap_comm |> 
  as.data.frame() |> 
  arrange(desc(degree)) |> 
  rename("community"=infomap) |> 
  rename("meta id"=meta_id) |> 
  rename("hgnc symbol"=hgnc_symbol) |> 
  flextable()

table(catalog_ap$community) |> 
  as.data.frame() |> 
  setNames(c("Community", "Number of genes")) |> 
  flextable()

connector_genes_ap |> 
  setNames(c("Name", "Connections to other communities", "Connections to nodes from other communities", "HGNC symbol")) |> 
  flextable()

#------ GENES CATALOG 
colnames(catalog_genes_ap) <- gsub("(.*)_(.*)","\\1 \\2",stringr::str_to_title(colnames(catalog_genes_ap)))

catalog_genes_ap |> 
  arrange(desc(Betweenness)) |> 
  flextable() |> 
  bold(part= "header", j=1:9)

#----- Participation coefficient 
colnames(participation_table_ap) <- gsub("(.*)_(.*)","\\1 \\2",stringr::str_to_title(colnames(participation_table_ap)))
participation_table_ap |> 
  flextable()


#(AUC) of the largest component and global efficiency 
colnames(auc_robust_ap) <- gsub("(.*)_(.*)","\\1 \\2 \\3",stringr::str_to_title(colnames(auc_robust_ap)))

auc_robust_ap |> 
  as.data.frame() |> 
  setNames(c("Stategy", "AUC largest component", "AUC global efficiency")) |> 
  mutate(across(where(is.numeric), function(i){round(i, digits=2)})) |> 
  flextable() |> 
  bold(part= "header", j=1:3) 

fragmentation_threshold_ap |> 
  as.data.frame() |> 
  setNames(c("Strategy", "Fragmentation threshold", "Relative LCC at threshold")) |> 
  mutate(across(where(is.numeric), function(i){round(i, digits=2)})) |> 
  flextable() |> 
  bold(part= "header", j=1:3) 


#------- INSULIN --------
table(catalog_ins$community) |> 
  as.data.frame() |> 
  setNames(c("Community", "Number of genes")) |> 
  flextable()

connector_genes_ins |> 
  setNames(c("Name", "Connections to other communities", "Connections to nodes from other communities", "HGNC symbol")) |> 
  flextable()

colnames(catalog_genes_ins) <- gsub("(.*)_(.*)","\\1 \\2",stringr::str_to_title(colnames(catalog_genes_ins)))
catalog_genes_ins |> 
  flextable() |> 
  bold(part= "header", j=1:9)
