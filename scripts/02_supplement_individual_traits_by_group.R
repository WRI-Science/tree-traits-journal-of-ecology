#!/usr/bin/env Rscript
# 02 — Supplement S1: Individual trait values by emergent functional group
#
# Question: How do raw trait values distribute across species within each emergent group?
# Why: Complements Fig 1 with per-species bars (continuous) and a grid (binary traits).
# Inputs:  traits_95_west_conus.csv
#          OUT_ROOT/figure_01/species_functional_groups.csv (from 01)
# Outputs: OUT_ROOT/supplement_S1/continuous_traits_by_species.png
#          OUT_ROOT/supplement_S1/binary_traits_grid.png
#          OUT_ROOT/supplement_S1/figure_S1_composite.png
# Run:     Rscript scripts/02_supplement_individual_traits_by_group.R

# ============================================================
# 📦 Libraries ----
# ============================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)
library(scales)

# ============================================================
# ⚙️ Settings ----
# ============================================================
GROUP_COLOR_PALETTE <- c("#3a5311", "#728c69", "#028a04", "#74b72e", "#b2d3c2")
BINARY_TRAITS <- c("serotiny", "pruning", "resprout")
CONTINUOUS_TRAITS <- c("avg_bark_percent", "longevity_yrs", "seed_mass_mg", "height_m")
# Raw seed mass (mg) — no log transform for the S1 display.
SEED_MASS_LOG10 <- FALSE
FIG_WIDTH_IN <- 16
FIG_HEIGHT_COMPOSITE_IN <- 16
FIG_DPI <- 300
BASE_SIZE <- 24
SPECIES_LABEL_SIZE <- 16
STRIP_SIZE <- 24
AXIS_SIZE <- 20

# ============================================================
# 📁 File paths ----
# ============================================================
OUT_ROOT <- Sys.getenv(
  "TREE_TRAITS_OUT_ROOT",
  "/home/shares/wwri-wildfire/papers/tree_traits_manuscript/output/ba_manuscript"
)
SPECIES_CSV <- Sys.getenv(
  "TREE_TRAITS_SPECIES_CSV",
  "/home/shares/wwri-wildfire/papers/tree_traits/traits_95_west_conus.csv"
)
GROUPS_CSV <- file.path(OUT_ROOT, "figure_01", "species_functional_groups.csv")
OUTPUT_DIR <- file.path(OUT_ROOT, "supplement_S1")

# ============================================================
# 🔧 Helpers ----
# ============================================================
log_pt <- function(...) {
  message(
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Los_Angeles"),
    " ",
    paste0(...)
  )
}

theme_s1_bars <- function(show_species = FALSE) {
  theme_classic(base_size = BASE_SIZE) +
    theme(
      axis.text.x = if (show_species) {
        element_text(
          angle = 90, vjust = 0.5, hjust = 1,
          face = "italic", size = SPECIES_LABEL_SIZE, color = "gray20"
        )
      } else {
        element_blank()
      },
      axis.ticks.x = if (show_species) element_line() else element_blank(),
      # Room for the longest binary label ("f.) Self-pruning") at 2× fonts.
      axis.text.y = element_text(size = AXIS_SIZE, margin = margin(r = 6)),
      axis.title = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", hjust = 0, size = STRIP_SIZE),
      legend.position = "none",
      plot.margin = margin(4, 8, 4, 64)
    )
}

# ============================================================
# 1. 📥 Load traits + group assignments ----
# ============================================================
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(SPECIES_CSV)) {
  stop("Species CSV not found: ", SPECIES_CSV)
}
if (!file.exists(GROUPS_CSV)) {
  stop("Run 01_individual_trait_space.R first. Missing: ", GROUPS_CSV)
}

traits <- read.csv(SPECIES_CSV, stringsAsFactors = FALSE)
groups <- read.csv(GROUPS_CSV, stringsAsFactors = FALSE)
traits <- merge(
  traits,
  groups[, c("scientific_name", "emergent_group", "emergent_group_label")],
  by.x = "SCIENTIFIC_NAME",
  by.y = "scientific_name",
  all.x = TRUE
)
if (any(is.na(traits$emergent_group))) {
  stop("Some species lack emergent group assignments.")
}

n_groups <- max(groups$emergent_group, na.rm = TRUE)
group_levels <- groups %>%
  distinct(emergent_group, emergent_group_label) %>%
  arrange(emergent_group) %>%
  pull(emergent_group_label)
if (length(group_levels) != n_groups) {
  group_levels <- LETTERS[seq_len(n_groups)]
}
GROUP_COLORS <- GROUP_COLOR_PALETTE[seq_len(n_groups)]
names(GROUP_COLORS) <- group_levels

species_order <- traits %>%
  arrange(emergent_group, SCIENTIFIC_NAME) %>%
  pull(SCIENTIFIC_NAME) %>%
  unique()

traits$emergent_group <- factor(
  traits$emergent_group_label,
  levels = group_levels
)
traits$SCIENTIFIC_NAME <- factor(traits$SCIENTIFIC_NAME, levels = species_order)

seed_mass_label <- "c.) Seed mass (mg)"

TRAIT_LABELS <- c(
  avg_bark_percent = "a.) Bark (%)",
  longevity_yrs = "b.) Longevity (yrs)",
  seed_mass_mg = seed_mass_label,
  height_m = "d.) Height (m)",
  serotiny = "e.) Serotiny",
  pruning = "f.) Self-pruning",
  resprout = "g.) Resprout"
)
BINARY_TRAIT_LABELS <- unname(TRAIT_LABELS[BINARY_TRAITS])
CONTINUOUS_TRAIT_LABELS <- unname(TRAIT_LABELS[CONTINUOUS_TRAITS])

# ============================================================
# 2. 📊 Continuous + binary trait panels ----
# ============================================================
traits_long <- traits %>%
  select(SCIENTIFIC_NAME, emergent_group, all_of(c(CONTINUOUS_TRAITS, BINARY_TRAITS))) %>%
  pivot_longer(
    -c(SCIENTIFIC_NAME, emergent_group),
    names_to = "trait_key",
    values_to = "Value"
  ) %>%
  mutate(
    Trait = factor(
      dplyr::recode(trait_key, !!!TRAIT_LABELS),
      levels = unname(TRAIT_LABELS)
    ),
    # Display transform only for seed mass (axis label carries the units).
    # +1 so values < 1 mg don't go negative on the log axis.
    PlotValue = if_else(
      trait_key == "seed_mass_mg" & SEED_MASS_LOG10,
      log10(Value + 1),
      Value
    )
  )

p_cont <- traits_long %>%
  filter(Trait %in% CONTINUOUS_TRAIT_LABELS) %>%
  mutate(Trait = factor(as.character(Trait), levels = CONTINUOUS_TRAIT_LABELS)) %>%
  ggplot(aes(SCIENTIFIC_NAME, PlotValue, fill = emergent_group)) +
  geom_col(width = 0.78, color = NA) +
  facet_wrap(~Trait, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0.35)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08)), breaks = pretty_breaks(4)) +
  theme_s1_bars(show_species = FALSE) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "left",
    legend.text = element_text(size = AXIS_SIZE),
    legend.key.size = unit(0.9, "lines")
  )

# Binary presence/absence grid — outlined cells + star markers when present.
p_bin <- traits_long %>%
  filter(Trait %in% BINARY_TRAIT_LABELS) %>%
  mutate(
    Trait = factor(as.character(Trait), levels = BINARY_TRAIT_LABELS)
  ) %>%
  ggplot(aes(SCIENTIFIC_NAME, Trait)) +
  geom_tile(
    fill = "white",
    color = "gray70",
    linewidth = 0.3,
    width = 0.92,
    height = 0.86
  ) +
  geom_text(
    aes(
      label = ifelse(Value == 1, "\u2726", NA_character_),
      color = emergent_group
    ),
    size = 8.4,
    na.rm = TRUE
  ) +
  scale_color_manual(values = GROUP_COLORS, guide = "none") +
  scale_x_discrete(drop = FALSE, expand = expansion(add = 0.35)) +
  scale_y_discrete(limits = rev(BINARY_TRAIT_LABELS), drop = FALSE) +
  coord_cartesian(clip = "off") +
  theme_s1_bars(show_species = TRUE) +
  theme(
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    panel.background = element_blank()
  )

legend_theme <- theme(
  legend.position = "top",
  legend.direction = "horizontal",
  legend.justification = "left",
  legend.text = element_text(size = AXIS_SIZE),
  legend.key.size = unit(1.1, "lines"),
  # theme_classic draws a top spine that reads as a thick bar above panel a.
  axis.line.x.top = element_blank(),
  axis.ticks.x.top = element_blank()
)

p_cont <- p_cont + legend_theme
p_cont_standalone <- p_cont + theme_s1_bars(show_species = TRUE) + legend_theme

# Dedicated A–D key (avoids cowplot get_legend multi-guide warnings).
p_group_legend <- ggplot(
  data.frame(emergent_group = factor(group_levels, levels = group_levels)),
  aes(x = emergent_group, y = 1, fill = emergent_group)
) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = GROUP_COLORS, name = NULL) +
  guides(fill = guide_legend(nrow = 1, override.aes = list(color = NA))) +
  theme_void(base_size = BASE_SIZE) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "left",
    legend.text = element_text(size = AXIS_SIZE),
    legend.key.size = unit(1.2, "lines"),
    plot.margin = margin(0, 6, 0, 6)
  )
group_legend <- cowplot::get_legend(p_group_legend)

p_cont_comp <- p_cont + theme(legend.position = "none")

# ============================================================
# 3. 🧩 Composite (aligned species columns) + save ----
# ============================================================
composite <- plot_grid(
  group_legend,
  plot_grid(
    p_cont_comp,
    p_bin,
    ncol = 1,
    align = "v",
    axis = "lr",
    rel_heights = c(0.72, 0.28)
  ),
  ncol = 1,
  rel_heights = c(0.05, 0.95)
)

ggsave(
  file.path(OUTPUT_DIR, "continuous_traits_by_species.png"),
  p_cont_standalone,
  width = FIG_WIDTH_IN,
  height = 14,
  dpi = FIG_DPI
)
ggsave(
  file.path(OUTPUT_DIR, "binary_traits_grid.png"),
  p_bin,
  width = FIG_WIDTH_IN,
  height = 5.5,
  dpi = FIG_DPI
)
ggsave(
  file.path(OUTPUT_DIR, "figure_S1_composite.png"),
  composite,
  width = FIG_WIDTH_IN,
  height = FIG_HEIGHT_COMPOSITE_IN,
  dpi = FIG_DPI
)
log_pt("Wrote S1 panels + composite to ", OUTPUT_DIR)
