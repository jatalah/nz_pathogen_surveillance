# Define name replacements
clean_var_names <- function(var) {
  case_when(
    str_detect(var, "chl") ~ "Chlorophyll-a",
    str_detect(var, "mlotst") ~ "Mixed Layer Depth",
    str_detect(var, "po4") ~ "Phosphate",
    str_detect(var, "thetao") ~ "Temperature",
    str_detect(var, "o2") ~ "Oxygen",
    str_detect(var, "no3") ~ "Nitrate",
    str_detect(var, "sws") ~ "Sea Water Speed",
    str_detect(var, "so") ~ "Salinity",
    str_detect(var, 'ph_') ~ "pH",
    str_detect(var, 'bathy_') ~ "Depth",
    TRUE ~ var
  )
}
