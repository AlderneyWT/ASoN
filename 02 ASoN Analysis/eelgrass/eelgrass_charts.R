# Eelgrass (Zostera marina) charts for ASoN 2026
# Bed extent by site (Figure 12) and leaf C:N / C:P ratios (Figure 14).
# Reads zmarina_extent.csv and zmarina_nutrient_ratios.csv (not included).
# Charts are saved to out/.

library(tidyverse)
library(scales)
library(showtext)
library(sysfonts)

# Paths - edit before running ----
root     <- "."                     # folder containing the two csvs
out_dir  <- file.path(root, "out")
font_dir <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Fonts, colours and theme ----
sysfonts::font_add(
  family     = "Adelle",
  regular    = file.path(font_dir, "Adelle_Reg.otf"),
  bold       = file.path(font_dir, "Adelle_Bold.otf"),
  italic     = file.path(font_dir, "Adelle_Italic.otf"),
  bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf")
)
showtext::showtext_auto()
showtext::showtext_opts(dpi = 300)

col_assessed <- "#058295"  # Longis Bay / Maggies Bay, assessed for condition
col_other    <- "#8BCAB3"  # extent-only sites and benchmark averages

# Same as theme_son() in slow_worms/slowworm_refuges.R, but with bold axis text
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
      axis.text          = element_text(colour = "black", face = "bold",
                                        margin = margin(t = 4, r = 4), size = 16),
      axis.text.x        = element_text(margin = margin(t = 6), face = "bold", size = 16),
      axis.text.y        = element_text(margin = margin(r = 6), face = "bold", size = 16),
      axis.title.x       = element_text(face = "bold", colour = "black",
                                        margin = margin(t = 10)),
      axis.title.y       = element_text(face = "bold", colour = "black",
                                        margin = margin(r = 10)),
      plot.margin        = margin(t = 10, r = 16, b = 10, l = 10)
    )
}

# Extent by site (Figure 12) ----
# one row per site: site, group, extent_m2, assessed (TRUE/FALSE)
extent_df <- read_csv(file.path(root, "zmarina_extent.csv"),
                      show_col_types = FALSE) |>
  mutate(site = fct_reorder(site, extent_m2))

p_extent <- ggplot(extent_df,
                   aes(x = site, y = extent_m2,
                       fill = factor(assessed, levels = c(TRUE, FALSE)))) +
  geom_col(width = 0.85) +
  geom_text(aes(label = comma(extent_m2)), hjust = -0.15, size = 6,
            family = "Adelle", colour = "black", fontface = "bold") +
  coord_flip(clip = "off") +
  scale_y_continuous(name = "Extent (m²)", labels = comma,
                     expand = expansion(mult = c(0, 0.18))) +
  scale_fill_manual(values = c("TRUE" = col_assessed, "FALSE" = col_other),
                    breaks = "TRUE", labels = "Assessed bays", name = NULL) +
  labs(x = NULL) +
  theme_son() +
  theme(legend.position = c(0.82, 0.15),
        legend.background = element_blank(),
        legend.key = element_rect(fill = NA, colour = NA),
        legend.text = element_text(face = "bold", colour = "black", size = 14))

ggsave(file.path(out_dir, "zmarina_extent_by_site.png"), p_extent,
       width = 8, height = 5.5, dpi = 300, bg = "white")

# C:N and C:P ratios (Figure 14) ----
# one row per location: location, cn_ratio, cp_ratio (plotted in row order)
nutrient_df <- read_csv(file.path(root, "zmarina_nutrient_ratios.csv"),
                        show_col_types = FALSE) |>
  mutate(location = fct_inorder(location))

# Both ratios go on one panel: C:P is scaled down to the C:N range for
# plotting, and the secondary axis scales it back up
scale_factor <- max(nutrient_df$cp_ratio) / max(nutrient_df$cn_ratio)

nutrient_long <- nutrient_df |>
  pivot_longer(cols = c(cn_ratio, cp_ratio), names_to = "nutrient", values_to = "value") |>
  mutate(
    nutrient   = recode(nutrient, cn_ratio = "Carbon:nitrogen", cp_ratio = "Carbon:phosphorus"),
    nutrient   = fct_inorder(nutrient),
    plot_value = if_else(nutrient == "Carbon:nitrogen", value, value / scale_factor),
    label      = if_else(nutrient == "Carbon:nitrogen",
                         number(value, accuracy = 0.1), number(value, accuracy = 1))
  )

p_nutrient <- ggplot(nutrient_long, aes(x = location, y = plot_value, fill = nutrient)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  geom_text(aes(label = label), position = position_dodge(width = 0.75), vjust = -0.6,
            size = 6, fontface = "bold", family = "Adelle", colour = "black") +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 10)) +
  scale_y_continuous(name = "Carbon:nitrogen ratio",
                     expand = expansion(mult = c(0, 0.15)),
                     sec.axis = sec_axis(~ . * scale_factor, name = "Carbon:phosphorus ratio")) +
  scale_fill_manual(values = c("Carbon:nitrogen" = col_assessed,
                               "Carbon:phosphorus" = col_other),
                    name = NULL) +
  labs(x = NULL) +
  theme_son() +
  theme(axis.text.x = element_text(size = 14, face = "bold", lineheight = 0.9),
        legend.position = "top", legend.text = element_text(face = "bold"))

ggsave(file.path(out_dir, "zmarina_nutrient_ratios.png"), p_nutrient,
       width = 8.5, height = 5.5, dpi = 300, bg = "white")
