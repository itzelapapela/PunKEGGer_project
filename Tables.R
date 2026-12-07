library(flextable)

network_comparison$path <- "Insuline"
network_comparison_ap$path <- "Apoptosis"
rbind(network_comparison, network_comparison_ap) |> 
  dplyr::relocate(path) |> 
  flextable() |> 
  add_header_row( values = "Insuline", colwidths = 8)
