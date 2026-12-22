# make a table of all species' responses to all changes

library(dplyr)



# get abundance change groups ---------------------------------------------
counts <- readRDS(
  here::here(
    "data-processed",
    "abundance-data",
    "abundance_change_slopes_counts_cattidalheight_HS.rds"
  )
) %>%
  select(-data, -pred)

# summarize
counts <- counts %>%
  select(organism, slope, slope_se,  conf.low, conf.high) %>%
  tidyr::separate(organism, into = c("Genus","Species")) %>%
  mutate(G = paste0(stringr::str_sub(Genus,1,1),".")) %>%
  mutate(organism = paste(G, Species)) %>%
  select(-Genus, -Species, -G) %>%
  relocate(organism) %>%
  rename_with(~ paste0("count_", .x), .cols = 2:5)




# upload full df for percent cover species slopes
cover <- readRDS(
  here::here(
    "data-processed",
    "abundance-data",
    "abundance_change_slopes_cover_cattidalheight_HS.rds"
  )
) %>%
  select(-data, -pred, -intercept_prior)

cover <- cover %>%   
  select(organism, slope, slope_se,  conf.low, conf.high) %>%
  tidyr::separate(organism, into = c("Genus","Species")) %>%
  mutate(G = paste0(stringr::str_sub(Genus,1,1),".")) %>%
  mutate(organism = paste(G, Species)) %>%
  select(-Genus, -Species, -G) %>%
  relocate(organism) %>%
  rename_with(~ paste0("cover_", .x), .cols = 2:5)


# get occurrence based groups ---------------------------------------------
occ <- readRDS(file = "outputs/r2_response/sp_response_groups.rds")

occ <- occ %>%
  tidyr::separate(organism, into = c("Genus","Species")) %>%
  mutate(G = paste0(stringr::str_sub(Genus,1,1),".")) %>%
  mutate(organism = paste(G, Species)) %>%
  select(-Genus, -Species, -G) %>%
  relocate(organism)

# find that species are the same in each group
(cover$organism %in% occ$organism) %>% table()
(counts$organism %in% occ$organism) %>% table()


# get depth shifts --------------------------------------------------------
depth <- readRDS(file = "outputs/r2_response/elevation_shifts.rds")

depth <- depth %>%
  select(organism, sign, param) %>%
  tidyr::pivot_wider(names_from = param,
                     values_from = sign)

(depth$organism %in% occ$organism) %>% table()
depth$organism[!(depth$organism %in% occ$organism)]



# get thermal affinities -------------------------------------------------------
stis <- readr::read_csv("data-processed/species-thermal-affinities/spp_thermal_affinities.csv")

stis <- stis %>%
  tidyr::separate(organism, into = c("Genus","Species")) %>%
  mutate(G = paste0(stringr::str_sub(Genus,1,1),".")) %>%
  mutate(organism = paste(G, Species)) %>%
  select(-Genus, -Species, -G) %>%
  relocate(organism) %>%
  select(organism, mean_monthly_mean)

# merge and make table ----------------------------------------------------
tab <- occ %>% 
  left_join(counts) %>%
  left_join(cover) %>%
  left_join(depth) %>%
  left_join(stis) %>%
  glimpse()

tab %>% glimpse()



# make table --------------------------------------------------------------
library(flextable)
library(officer)


# Format data ---------------------------------------------

format_slope <- function(slope, se) {
  ifelse(
    is.na(slope), "—",
    sprintf("%.3f ± %.3f", slope, se)
  )
}

tab_data <- tab %>%
  arrange(org_group, organism) %>%
  mutate(
    density = format_slope(count_slope, count_slope_se),
    cover = format_slope(cover_slope, cover_slope_se),
    across(
      c(height05, heightmean, heightmed, height95),
      ~ coalesce(.x, "—")
    )
  ) %>%
  select(
    org_group, organism, mean_monthly_mean,
    density, cover,
    height05, heightmean, heightmed, height95,
    count_slope, cover_slope
  ) %>%
  mutate(mean_monthly_mean = round(mean_monthly_mean,2)) %>%
  arrange(org_group, mean_monthly_mean) %>%
  mutate(org_group = paste(org_group,"Species"))

# Create table with occurrence group headings -------------


group_cols <- c(
  "Arriving Species" = "magenta3",
  "Disappearing Species" = "darkturquoise",
  "Persistent Species" = "grey70",
  "Rare / Other Species" = "grey85")

pos_col <- "#2875AC"
neg_col <- "#C04C42"

# Function to lighten background colours
lighten <- function(col, amount = 0.8) {
  x <- col2rgb(col) / 255
  x <- x + (1 - x) * amount
  rgb(x[1, ], x[2, ], x[3, ])
}



# Insert group header rows
tab_f <- bind_rows(lapply(unique(tab_data$org_group), function(g) {
  
  spp <- tab_data %>%
    filter(org_group == g) %>%
    mutate(group_header = FALSE)
  
  header <- spp[1, ]
  header[,] <- NA
  header$org_group <- g
  header$organism <- g
  header$group_header <- TRUE
  
  bind_rows(header, spp)
}))

# Identify header and species rows
group_rows <- which(tab_f$group_header)
species_rows <- which(!tab_f$group_header)

# Construct flextable
ft <- flextable(
  tab_f,
  col_keys = c(
    "organism", "mean_monthly_mean",
    "density", "cover",
    "height05", "heightmean", "heightmed", "height95"
  )
) %>%
  set_header_labels(
    organism = "Species",
    mean_monthly_mean = "Thermal affinity (°C)",
    density = "Density",
    cover = "Cover",
    height05 = "5th",
    heightmean = "Mean",
    heightmed = "Median",
    height95 = "95th"
  ) %>%
  add_header_row(
    values = c("", "", "Abundance trends", "Depth shifts"),
    colwidths = c(1, 1, 2, 4)
  ) %>%
  theme_booktabs() %>%
  font(fontname = "Arial", part = "all") %>%
  fontsize(size = 8, part = "all") %>%
  color(color = "black", part = "all") %>%
  bold(part = "header") %>%
  align(align = "center", part = "all") %>%
  align(j = "organism", align = "left", part = "all") %>%
  valign(valign = "center", part = "all") %>%
  italic(i = species_rows, j = "organism", italic = TRUE) %>%
  bold(i = species_rows, j = "organism", bold = FALSE) %>%
  padding(padding = 2, part = "all")


ft

# Format response group headers and species cells
for (g in unique(tab_f$org_group)) {
  
  header_i <- which(tab_f$org_group == g & tab_f$group_header)
  species_i <- which(tab_f$org_group == g & !tab_f$group_header)
  
  ft <- ft %>%
    # Group header spanning the full table
    merge_at(i = header_i, j = 1:8) %>%
    bg(i = header_i, bg = lighten(group_cols[[g]], 0.45)) %>%
    bold(i = header_i, bold = TRUE) %>%
    italic(i = header_i, italic = FALSE) %>%
    align(i = header_i, align = "left") %>%
    
    # Species-name cells
    bg(i = species_i, j = "organism",
       bg = lighten(group_cols[[g]], 0.8))
}

ft

# Colour abundance trend cells by slope direction
for (j in c("density", "cover")) {
  
  pos_i <- which(!tab_f$group_header &
                   grepl("^[0-9]", tab_f[[j]]))
  
  neg_i <- which(!tab_f$group_header &
                   grepl("^-", tab_f[[j]]))
  
  ft <- ft %>%
    bg(i = pos_i, j = j, bg = lighten(pos_col, 0.85)) %>%
    bg(i = neg_i, j = j, bg = lighten(neg_col, 0.85))
}

ft

# Colour depth-shift cells and bold significant shifts
for (j in c("height05", "heightmean", "heightmed", "height95")) {
  
  pos_i <- which(grepl("+", tab_f[[j]], fixed = TRUE))
  neg_i <- which(grepl("-", tab_f[[j]], fixed = TRUE))
  sig_i <- which(grepl("*", tab_f[[j]], fixed = TRUE))
  
  ft <- ft %>%
    bg(i = pos_i, j = j, bg = lighten(pos_col, 0.85)) %>%
    bg(i = neg_i, j = j, bg = lighten(neg_col, 0.85)) %>%
    bold(i = sig_i, j = j, bold = TRUE)
}

ft

# Final sizing
ft <- ft %>%
  autofit() %>%
  width(j = "organism", width = 1.3) %>%
  width(j = "mean_monthly_mean", width = 0.85) %>%
  width(j = c("density", "cover"), width = 1.05) %>%
  width(j = c("height05", "heightmean", "heightmed", "height95"),
        width = 0.55)

# Preview
ft

# Export to Word
save_as_docx(ft, path = "outputs/r2_response/species_climate_responses.docx")
