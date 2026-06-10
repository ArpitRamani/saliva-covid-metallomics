# Shared plot theme and palettes.
suppressPackageStartupMessages({
  library(ggplot2)
})

# COVID status
GROUP_COLS <- c(Positive = "#D55E00", Negative = "#0072B2")
GROUP_FILL <- GROUP_COLS

# transform states
STATE_COLS <- c(
  "Raw (ppb)"    = "#999999",
  "log10(raw)"   = "#56B4E9",
  "X / S"        = "#E69F00",
  "log10(X / S)" = "#009E73"
)

# element classes
CLASS_COLS <- c(
  essential_trace = "#009E73",
  macro           = "#56B4E9",
  toxic           = "#D55E00",
  nonessential    = "#CC79A7",
  normalizer      = "#000000"
)

theme_pub <- function(base_size = 11, base_family = "") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      plot.title       = element_text(face = "bold", size = rel(1.05), hjust = 0),
      plot.subtitle    = element_text(colour = "grey35", size = rel(0.85)),
      plot.caption     = element_text(colour = "grey45", size = rel(0.7), hjust = 1),
      axis.title       = element_text(face = "plain", colour = "grey20"),
      axis.text        = element_text(colour = "grey30"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
      strip.text       = element_text(face = "bold", size = rel(0.9), colour = "grey15"),
      strip.background = element_rect(fill = "grey96", colour = NA),
      legend.position  = "top",
      legend.title     = element_text(face = "bold", size = rel(0.85)),
      legend.key.size  = unit(0.9, "lines"),
      plot.margin      = margin(10, 14, 10, 12),
      plot.background  = element_rect(fill = "white", colour = NA)
    )
}

p_stars <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.001, "***",
  ifelse(p < 0.01,  "**",
  ifelse(p < 0.05,  "*",
  ifelse(p < 0.1,   ".", "ns")))))
}
