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




