# ABC records summary for ASoN 2026
# Reads the full ABC records export (all_records.csv, not included) and makes
# the species-by-group donut and the records-by-year chart (Figure 19).
# Charts are saved to out/.

library(tidyverse)
library(scales)
library(showtext)
library(sysfonts)
library(ggtext)

# Paths - edit before running ----
root     <- "."                     # folder containing all_records.csv
out_dir  <- file.path(root, "out")
font_dir <- "path/to/fonts/Adelle"  # Adelle is a licensed font, not included

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# Fonts, colours and themes ----
sysfonts::font_add(
  family     = "Adelle",
  regular    = file.path(font_dir, "Adelle_Reg.otf"),
  bold       = file.path(font_dir, "Adelle_Bold.otf"),
  italic     = file.path(font_dir, "Adelle_Italic.otf"),
  bolditalic = file.path(font_dir, "Adelle_BoldItalic.otf")
)
showtext::showtext_auto()
showtext::showtext_opts(dpi = 300)

col_teal   <- "#058295"
col_orange <- "#E9511D"
col_lime   <- "#BCCF1C"
col_purple <- "#B281B7"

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
                                        margin = margin(r = 10)),
      legend.key.size    = unit(1, "lines"),
      legend.key.width   = unit(1.5, "lines"),
      legend.key.height  = unit(1, "lines")
    )
}

theme_son_void <- function(base_size = 15) {
  theme_void(base_size = base_size, base_family = "Adelle") +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 3,
                                   colour = "#1a1a1a", hjust = 0.5,
                                   margin = margin(b = 12)),
      plot.caption  = element_text(colour = "grey50", size = base_size - 2, hjust = 0),
      legend.text   = ggtext::element_markdown(size = base_size, family = "Adelle",
                                               colour = "#1a1a1a", lineheight = 1.05,
                                               margin = margin(l = 10), hjust = 0,
                                               face = "bold"),
      legend.title  = element_blank(),
      legend.key.size      = unit(1.2, "cm"),
      legend.key.width     = unit(1.2, "cm"),
      legend.key.height    = unit(1.2, "cm"),
      legend.key.spacing.y = unit(14, "pt"),
      legend.spacing.y     = unit(14, "pt"),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA)
    )
}

# Data ----
df <- read_csv(file.path(root, "all_records.csv"),
               locale = locale(encoding = "UTF-8"), show_col_types = FALSE)
names(df)[1] <- "Status"  # first column is unnamed in the export (review status/flags)

# Species by taxonomic group ----

# ABC "Species group" values -> four reporting groups
invert_groups <- c(
  "insect - butterfly", "insect - moth", "insect - beetle (Coleoptera)",
  "insect - hymenopteran", "insect - true fly (Diptera)", "coelenterate (=cnidarian)",
  "spider (Araneae)", "insect - true bug (Hemiptera)", "insect - dragonfly (Odonata)",
  "mollusc", "crustacean", "echinoderm", "annelid", "tunicate (Urochordata)", "bryozoan",
  "sponge (Porifera)", "insect - orthopteran", "springtail (Collembola)",
  "insect - lacewing (Neuroptera)", "flatworm (Turbellaria)", "harvestman (Opiliones)",
  "millipede", "insect - caddis fly (Trichoptera)", "comb jelly (Ctenophora)",
  "insect - cockroach (Blattodea)", "sea spider (Pycnogonida)", "centipede",
  "false scorpion (Pseudoscorpiones)", "insect - earwig (Dermaptera)"
)
plant_groups <- c("flowering plant", "fern", "moss", "horsetail", "quillwort")
vert_groups  <- c(
  "bird", "bony fish (Actinopterygii)", "terrestrial mammal", "marine mammal",
  "reptile", "amphibian", "cartilagenous fish (Chondrichthyes)"
)
other_groups <- c("alga", "chromist", "fungus", "lichen", "unassigned")

bucket_taxon <- function(x) {
  case_when(
    x %in% invert_groups ~ "Invertebrates",
    x %in% plant_groups  ~ "Plants",
    x %in% vert_groups   ~ "Vertebrates",
    x %in% other_groups  ~ "Lichens, Fungi & others",
    TRUE ~ "Other"
  )
}

df <- df %>% mutate(Bucket = bucket_taxon(`Species group`))

species_by_bucket <- df %>%
  group_by(Bucket) %>%
  summarise(n_species = n_distinct(Species), .groups = "drop") %>%
  mutate(Bucket = factor(Bucket, levels = c(
    "Invertebrates", "Plants", "Lichens, Fungi & others", "Vertebrates"
  ))) %>%
  arrange(Bucket) %>%
  mutate(
    fraction = n_species / sum(n_species),
    ymax = cumsum(fraction),
    ymin = c(0, head(ymax, -1)),
    legend_label = paste0(
      "<span style='font-size:22pt;font-weight:bold'>",
      percent(fraction, accuracy = 1),
      "</span><br>", Bucket
    )
  )

total_species <- sum(species_by_bucket$n_species)
taxon_pal <- c(
  "Invertebrates"           = col_teal,
  "Plants"                  = col_lime,
  "Lichens, Fungi & others" = col_purple,
  "Vertebrates"             = col_orange
)

# xmin sets the ring thickness against xlim(0, 4); 1.5 gives a ring about
# 62% of the radius
p1_donut <- ggplot(species_by_bucket,
                   aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 1.5, fill = Bucket)) +
  geom_rect(colour = "white", linewidth = 1.4, key_glyph = draw_key_rect) +
  coord_polar(theta = "y") +
  xlim(c(0, 4)) +
  scale_fill_manual(values = taxon_pal, breaks = species_by_bucket$Bucket,
                    labels = species_by_bucket$legend_label) +
  annotate("text", x = 0, y = 0,
           label = comma(total_species),
           family = "Adelle", fontface = "bold", size = 9, lineheight = 0.9,
           colour = "#1a1a1a") +
  theme_son_void()

ggsave(file.path(out_dir, "1_species_by_taxa_donut.png"), p1_donut,
       width = 9, height = 7, dpi = 300, bg = "white")

# Records by year ----

# Dates are dd/mm/yyyy or a range "dd/mm/yyyy to dd/mm/yyyy" - use the start year
get_year <- function(x) {
  x <- if_else(str_detect(x, " to "), str_split_i(x, " to ", 1), x)
  suppressWarnings(as.integer(str_split_i(x, "/", 3)))
}

yearly <- df %>%
  mutate(Year = get_year(Date)) %>%
  filter(Year >= 2015, Year <= 2025) %>%
  count(Year) %>%
  arrange(Year) %>%
  mutate(
    year_f = factor(Year),
    label_hjust = if_else(row_number() == 1, 0, 0.5)  # stop first label clipping on the axis
  )

p2_yearly <- ggplot(yearly, aes(x = year_f, y = n, group = 1)) +
  geom_area(fill = "#C2E6F9", alpha = 0.6) +
  geom_line(colour = "#1674BA", linewidth = 1.3) +
  geom_point(colour = "#1674BA", fill = "#1674BA",
             shape = 21, size = 3.5, stroke = 1.5) +
  geom_text(
    aes(label = comma(n), hjust = label_hjust), vjust = -1.4, size = 5,
    family = "Adelle", fontface = "bold", colour = "black"
  ) +
  scale_x_discrete(expand = expansion(add = c(0, 0.6))) +
  scale_y_continuous(name = "Records submitted", labels = comma,
                     expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL) +
  theme_son() +
  theme(axis.text = element_text(size = 18))

ggsave(file.path(out_dir, "2_records_by_year.png"), p2_yearly,
       width = 10, height = 5.5, dpi = 300, bg = "white")
