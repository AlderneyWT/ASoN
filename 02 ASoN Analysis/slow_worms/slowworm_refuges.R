# Slow worm refuge surveys for ASoN 2026
# Reads the refuge records for 2015, 2019, 2021 and 2025, works out naive
# occupancy by site and year, draws the Vau du Saou occupancy chart (Figure 4)
# and writes GeoPackage layers for the QGIS map (Figure 3).
# Reads slowworm_refuges.csv (not included). Outputs go to out/.

library(sf)
library(tidyverse)
library(showtext)
library(sysfonts)

# Paths - edit before running ----
root     <- "."                     # folder containing slowworm_refuges.csv
out_dir  <- file.path(root, "out")
font_dir <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE)

# Data ----
# One row per refuge per survey year, coordinates in WGS84.
# Sites: VDS Vau du Saou, LC Longis Reserve, EC Essex Castle,
# ACW Alderney Community Woodland, TV Trois Vaux
refuges <- read_csv(file.path(root, "slowworm_refuges.csv"),
                    col_types = cols(year = "i", occupied = "i", juvenile = "i")) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326)

# Occupancy summary ----
# Naive occupancy = occupied refuges / refuges surveyed. Season, refuge material
# and effort differ between years, so this isn't a like-for-like trend
occ_summary <- refuges |>
  st_drop_geometry() |>
  group_by(year, site, site_full) |>
  summarise(
    n_refuges    = n(),
    n_occupied   = sum(occupied, na.rm = TRUE),
    n_unoccupied = n_refuges - n_occupied,
    pct_occupied = round((n_occupied / n_refuges) * 100, 1),
    .groups = "drop"
  ) |>
  arrange(year, site)

write_csv(occ_summary, file.path(out_dir, "occupancy_summary.csv"))
print(occ_summary)

# Layers for QGIS (Figure 3) ----
# Field names match the layers used in the QGIS project for the map
refuges_out <- refuges |>
  select(refuge_id, year, site, site_full, ever_occupied = occupied,
         juvenile, hab_type = habitat)

st_write(refuges_out, file.path(out_dir, "all_refuges_combined.gpkg"), delete_dsn = TRUE)
st_write(refuges_out |> filter(ever_occupied == 1),
         file.path(out_dir, "occupied_refuges_all_years.gpkg"), delete_dsn = TRUE)

# Vau du Saou occupancy chart (Figure 4) ----
sysfonts::font_add(
  family     = "Adelle",
  regular    = file.path(font_dir, "Adelle_Reg.otf"),
  bold       = file.path(font_dir, "Adelle_Bold.otf"),
  italic     = file.path(font_dir, "Adelle_Italic.otf"),
  bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf")
)
showtext::showtext_auto()
showtext::showtext_opts(dpi = 300)

theme_son <- function(base_size = 15) {
  theme_classic(base_size = base_size, base_family = "Adelle") +
    theme(
      plot.title         = element_text(face = "bold", size = base_size + 1,
                                        colour = "#1a1a1a"),
      plot.subtitle      = element_text(colour = "grey40", size = base_size - 1),
      plot.caption       = element_text(colour = "grey50", size = base_size - 2,
                                        hjust = 0),
      plot.background    = element_rect(fill = "white", colour = NA),
      panel.background   = element_rect(fill = "white", colour = NA),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      axis.line          = element_line(colour = "black", linewidth = 0.9),
      axis.ticks         = element_line(colour = "black", linewidth = 0.7),
      axis.ticks.length  = unit(6, "pt"),
      axis.text          = element_text(colour = "black", margin = margin(t = 4, r = 4), size = 14),
      axis.text.x        = element_text(margin = margin(t = 6), size = 14),
      axis.text.y        = element_text(margin = margin(r = 6), size = 14),
      axis.title.x       = element_text(face = "bold", colour = "black",
                                        margin = margin(t = 10)),
      axis.title.y       = element_text(face = "bold", colour = "black",
                                        margin = margin(r = 10))
    )
}

# VdS was surveyed in 2015, 2019 and 2025 (not 2021)
vds_trend <- occ_summary |>
  filter(site == "VDS") |>
  mutate(
    year_f      = factor(year),
    bar_fill    = c("#DAE59F", "#BCCF1C", "#DAE59F"),
    label_vjust = c(1.8, -0.8, 1.8)  # % labels below the line for the outer years, above for the middle
  )

# The % line is drawn on the count axis, scaled so 100% = 15, and labelled
# with the % values
max_count <- 15
pct_scale <- max_count / 100

p_trend <- ggplot(vds_trend, aes(x = year_f)) +
  geom_col(aes(y = n_occupied, fill = I(bar_fill)), width = 0.8) +
  geom_line(aes(y = pct_occupied * pct_scale, group = 1),
            colour = "#4D9D34", linewidth = 1.3) +
  geom_point(aes(y = pct_occupied * pct_scale),
             colour = "#4D9D34", fill = "#4D9D34",
             shape = 21, size = 3.5, stroke = 1.5) +
  geom_text(aes(y = pct_occupied * pct_scale,
                label = paste0(pct_occupied, "%"),
                vjust = label_vjust),
            size = 5, family = "Adelle", fontface = "bold", colour = "black") +
  scale_y_continuous(name   = "Refuges occupied",
                     limits = c(0, max_count),
                     breaks = seq(0, max_count, by = 5),
                     expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL) +
  theme_son()

ggsave(file.path(out_dir, "chart_vds_trend.png"), p_trend,
       width = 4.5, height = 5, dpi = 300, bg = "white")
