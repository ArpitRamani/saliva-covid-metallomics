# Normality and skew per metal, raw ppb vs log10(X/S).
# Writes normality_by_metal.csv and a skew slope chart.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
})
if (!exists("ROOT")) ROOT <- "."
source(file.path(ROOT, "R", "theme_pub.R"))
source(file.path(ROOT, "R", "00_load.R"))

D <- load_saliva(); meta <- D$meta

shp <- function(x) { x <- x[is.finite(x)]
  if (length(x) < 3 || length(x) > 5000 || sd(x) == 0) return(NA_real_)
  suppressWarnings(shapiro.test(x)$p.value) }

tab <- D$long %>% filter(!excluded) %>%
  group_by(element, name, class) %>%
  summarise(
    n            = sum(is.finite(raw)),
    mean_raw     = mean(raw, na.rm = TRUE),
    sd_raw       = sd(raw,   na.rm = TRUE),
    cv_raw       = sd_raw / mean_raw,
    median_raw   = median(raw, na.rm = TRUE),
    skew_raw       = skewness(raw),
    shapiro_raw    = shp(raw),
    skew_logratio    = skewness(log_ratio),
    shapiro_logratio = shp(log_ratio),
    .groups = "drop"
  ) %>%
  arrange(match(element, meta$element[order(meta$isotope)]))

write.csv(tab, file.path(ROOT, "outputs/tables/normality_by_metal.csv"), row.names = FALSE)
cat("wrote normality_by_metal.csv\n")

# ---- slope chart: |skew| raw -> log10(X/S) ----
sl <- tab %>% filter(element != D$normalizer) %>%
  transmute(element, class,
            `Raw (ppb)` = abs(skew_raw),
            `log10(X/S)` = abs(skew_logratio)) %>%
  pivot_longer(c(`Raw (ppb)`, `log10(X/S)`), names_to = "state", values_to = "abs_skew") %>%
  mutate(state = factor(state, levels = c("Raw (ppb)", "log10(X/S)")))

p_slope <- ggplot(sl, aes(state, abs_skew, group = element, colour = class)) +
  geom_line(linewidth = 0.6, alpha = 0.7) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(
    data = dplyr::filter(sl, state == "log10(X/S)"),
    aes(label = element), size = 2.8, nudge_x = 0.15, segment.size = 0.2,
    max.overlaps = 30, direction = "y", hjust = 0) +
  scale_colour_manual(values = CLASS_COLS, name = "element class") +
  scale_y_continuous(trans = "sqrt") +
  labs(title = "Log-transform restores symmetry across the metal panel",
       subtitle = "Absolute skewness of each element: raw ppb → log10([X]/[S]). Lower is closer to normal.",
       x = NULL, y = "|skewness|  (sqrt scale)",
       caption = "Raw salivary metals are strongly right-skewed; the sulfur-normalised log transform collapses skew toward 0 for every element.") +
  theme_pub()

ggsave(file.path(ROOT, "outputs/figures/normality_summary.pdf"), p_slope, width = 8, height = 7)
ggsave(file.path(ROOT, "outputs/figures/normality_summary.png"), p_slope, width = 8, height = 7, dpi = 300)
cat("wrote normality_summary.pdf/.png\n")
