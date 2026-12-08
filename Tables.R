library(flextable)
library("dplyr")

network_comparison
network_comparison_ap
rbind(network_comparison, network_comparison_ap) |> 
  dplyr::relocate(path) |> 
  flextable() |> 
  add_header_row( values = "Insuline", colwidths = 8)


# Crear filas de agrupación
fila_insuline <- as.data.frame(
  matrix(NA, nrow = 1, ncol = ncol(network_comparison))
)

fila_apoptosis <- as.data.frame(
  matrix(NA, nrow = 1, ncol = ncol(network_comparison))
)

names(fila_insuline) <- names(network_comparison)
names(fila_apoptosis) <- names(network_comparison)
fila_insuline$path <- "Insuline"
fila_apoptosis$path <- "Apoptosis"

# Unir las tablas
tabla1 <- bind_rows(
  fila_insuline,
  network_comparison,
  fila_apoptosis,
  network_comparison_ap
)

table <- flextable(tabla1) |>
  merge_at(i = 1, j = 1:ncol(tabla1), part = "body") |>
  merge_at(
    i = nrow(network_comparison) + 2,
    j = 1:ncol(tabla1),
    part = "body"
  ) |>
  bold(i = c(1, nrow(network_comparison) + 2), part = "body") |>
  align(i = c(1, nrow(network_comparison) + 2),
        align = "center", part = "body") |>
  delete_columns(j = "path") |>
  colformat_double(digits = 4) |>
  autofit()

# Crear filas de agrupación
fila_insuline <- as.data.frame(
  matrix(NA, nrow = 1, ncol = ncol(network_comparison))
)

fila_apoptosis <- as.data.frame(
  matrix(NA, nrow = 1, ncol = ncol(network_comparison))
)

names(fila_insuline) <- names(network_comparison)
names(fila_apoptosis) <- names(network_comparison)

fila_insuline$path <- "Insuline"
fila_apoptosis$path <- "Apoptosis"

# Unir tablas
tabla1 <- bind_rows(
  fila_insuline,
  network_comparison,
  fila_apoptosis,
  network_comparison_ap
)

# Crear una columna para los títulos
tabla1 <- tabla1 |>
  mutate(Section = ifelse(
    !is.na(path) & path %in% c("Insuline", "Apoptosis"),
    path,
    ""
  )) |>
  select(-path) |>
  relocate(Section)

# Crear flextable
table <- flextable(tabla1) |>
  merge_at(i = 1, j = 1:ncol(tabla1), part = "body") |>
  merge_at(
    i = nrow(network_comparison) + 2,
    j = 1:ncol(tabla1),
    part = "body"
  ) |>
  bold(i = c(1, nrow(network_comparison) + 2), part = "body") |>
  align(
    i = c(1, nrow(network_comparison) + 2),
    align = "center",
    part = "body"
  ) |>
  colformat_double(digits = 4) |>
  autofit()

table
