# Distribution diagnostics: histograms + boxplots of each metal in four states
# (raw, log10 raw, X/S, log10 X/S) with a Shapiro-Wilk p per panel.
# Writes diagnostics_all_metals.pdf (one page per metal) and the Cu hero figure.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork); library(scales)
})
if (!exists("ROOT")) ROOT <- "."
source(file.path(ROOT, "R", "theme_pub.R"))
source(file.path(ROOT, "R", "00_load.R"))

D <- load_saliva()
meta <- D$meta

STATE_LEVELS <- c("Raw (ppb)", "log10(raw)", "X / S", "log10(X / S)")

shapiro_p <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3 || length(x) > 5000 || sd(x) == 0) return(NA_real_)
  suppressWarnings(shapiro.test(x)$p.value)
}

# long table for one element across the 4 states
state_data <- function(sym) {
  d <- D$long %>% filter(element == sym, !excluded)
  bind_rows(
    transmute(d, group, state = "Raw (ppb)",    value = raw),
    transmute(d, group, state = "log10(raw)",   value = log_raw),
    transmute(d, group, state = "X / S",        value = ratio),
    transmute(d, group, state = "log10(X / S)", value = log_ratio)
  ) %>%
    mutate(state = factor(state, levels = STATE_LEVELS)) %>%
    filter(is.finite(value))
}

# histogram row (4 states) for one element
hist_row <- function(sd_long, sym) {
  ann <- sd_long %>% group_by(state) %>%
    summarise(p = shapiro_p(value),
              lab = paste0("Shapiro p = ", signif(p, 2),
                           "\nskew = ", signif(skewness(value), 2)),
              .groups = "drop")
  ggplot(sd_long, aes(value)) +
    geom_histogram(aes(y = after_stat(density), fill = state),
                   bins = 30, colour = "white", linewidth = 0.15, alpha = 0.85) +
    geom_density(colour = "grey20", linewidth = 0.4) +
    geom_text(data = ann, aes(label = lab), x = Inf, y = Inf,
              hjust = 1.03, vjust = 1.15, size = 2.5, colour = "grey25", lineheight = 0.95) +
    facet_wrap(~state, scales = "free", nrow = 1) +
    scale_fill_manual(values = STATE_COLS, guide = "none") +
    scale_x_continuous(labels = label_number(big.mark = ",", trim = TRUE)) +
    labs(x = NULL, y = "density") +
    theme_pub(base_size = 9)
}

# box/violin row by group (4 states)
box_row <- function(sd_long) {
  ggplot(sd_long, aes(group, value, fill = group)) +
    geom_violin(alpha = 0.25, colour = NA, scale = "width", width = 0.85) +
    geom_boxplot(width = 0.3, outlier.size = 0.6, outlier.alpha = 0.5,
                 linewidth = 0.35, colour = "grey20") +
    facet_wrap(~state, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = GROUP_FILL, guide = "none") +
    labs(x = NULL, y = "value") +
    theme_pub(base_size = 9)
}

metal_page <- function(sym) {
  sd_long <- state_data(sym)
  if (nrow(sd_long) == 0) return(NULL)
  cls <- as.character(meta$class[match(sym, meta$element)])
  ttl <- paste0(elem_label(sym, meta), "  —  ",
                meta$name[match(sym, meta$element)], "  (", cls, ")")
  (hist_row(sd_long, sym) / box_row(sd_long)) +
    plot_annotation(
      title = ttl,
      subtitle = "Distribution before vs after sulfur-normalisation and log10 transform (documented outliers excluded)",
      caption = "Top: histograms with kernel-density overlay + Shapiro-Wilk normality p. Bottom: by COVID status.",
      theme = theme_pub()
    )
}

# ---- all-metals multi-page PDF (ordered by isotope mass) ----
syms <- as.character(meta$element)
fig_all <- file.path(ROOT, "outputs/figures/diagnostics_all_metals.pdf")
pdf(fig_all, width = 12, height = 6.2, onefile = TRUE)
for (s in syms) { p <- metal_page(s); if (!is.null(p)) print(p) }
invisible(dev.off())
cat("wrote", fig_all, "\n")

# ---- Copper hero figure ----
cu <- state_data("Cu")
cu_hist <- hist_row(cu, "Cu") +
  labs(title = "Copper distribution across four data states",
       subtitle = "Raw salivary [Cu] is extremely right-skewed (SD ≈ 7× mean); sulfur-normalisation + log10 restores a near-normal distribution")
cu_box <- box_row(cu) +
  labs(title = "By SARS-CoV-2 status",
       subtitle = "The manuscript test is run on log10([Cu]/[S]) (right-most panel), not on raw ppb")
cu_hero <- (cu_hist / cu_box) + plot_layout(heights = c(1, 1)) +
  plot_annotation(theme = theme_pub(),
    caption = "Procedural blanks for Cu ≈ 0.001–0.006 ppb vs sample median ≈ 56 ppb: variability is biological (saliva dilution), not contamination.")
ggsave(file.path(ROOT, "outputs/figures/Cu_distribution_hero.pdf"), cu_hero, width = 12, height = 7)
ggsave(file.path(ROOT, "outputs/figures/Cu_distribution_hero.png"), cu_hero, width = 12, height = 7, dpi = 300)
cat("wrote Cu_distribution_hero.pdf/.png\n")
