# Positive vs Negative on log10(X/S), unpaired Welch t-test, run under three
# sample-set definitions as a sensitivity analysis:
#   A. as-published    : the sulfur-normalized analysis sheet
#   B. documented-excl : master with the documented (RSD/dilution) exclusions removed
#   C. all samples     : master, nothing excluded
# Writes the comparison table and the Cu + all-metal effect figures.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
})
if (!exists("ROOT")) ROOT <- "."
source(file.path(ROOT, "R", "theme_pub.R"))
source(file.path(ROOT, "R", "00_load.R"))

D <- load_saliva(); meta <- D$meta
SET_LEVELS <- c("A. as-published", "B. documented-excl", "C. all samples")

# --- build a tidy (element, group, log_ratio) table for each sample-set ---
master_logratio <- function(drop_excluded) {
  D$long %>%
    { if (drop_excluded) dplyr::filter(., !excluded) else . } %>%
    filter(element != D$normalizer, is.finite(log_ratio)) %>%
    select(element, group, log_ratio)
}
# the lab's as-analysed sheet already holds X/S ratios
snorm <- read.csv(file.path(ROOT, "data", "saliva_SNorm_as_analyzed.csv"),
                  check.names = FALSE) %>%
  mutate(group = factor(group, levels = c("Negative", "Positive"))) %>%
  pivot_longer(-c(saliva_id, group, sex, age), names_to = "element", values_to = "ratio") %>%
  filter(element != D$normalizer, is.finite(ratio), ratio > 0) %>%
  transmute(element, group, log_ratio = log10(ratio))

SETS <- list("A. as-published"    = snorm,
             "B. documented-excl" = master_logratio(TRUE),
             "C. all samples"     = master_logratio(FALSE))

test_one <- function(df) {
  pos <- df$log_ratio[df$group == "Positive"]; pos <- pos[is.finite(pos)]
  neg <- df$log_ratio[df$group == "Negative"]; neg <- neg[is.finite(neg)]
  if (length(pos) < 3 || length(neg) < 3)
    return(tibble(n_pos=length(pos), n_neg=length(neg), mean_pos=NA, sd_pos=NA,
                  mean_neg=NA, sd_neg=NA, diff=NA, t=NA, p=NA))
  tt <- t.test(pos, neg)
  tibble(n_pos=length(pos), n_neg=length(neg),
         mean_pos=mean(pos), sd_pos=sd(pos), mean_neg=mean(neg), sd_neg=sd(neg),
         diff=mean(pos)-mean(neg), t=unname(tt$statistic), p=tt$p.value)
}

results <- purrr::imap_dfr(SETS, function(dat, set) {
  dat %>% group_by(element) %>% group_modify(~ test_one(.x)) %>% ungroup() %>%
    mutate(sample_set = set, p_adj = p.adjust(p, "BH"))
}) %>%
  left_join(select(meta, element, name, class, isotope), by = "element") %>%
  mutate(sample_set = factor(sample_set, levels = SET_LEVELS)) %>%
  arrange(sample_set, isotope)

write.csv(results, file.path(ROOT, "outputs/tables/group_comparison_sensitivity.csv"),
          row.names = FALSE)
cat("wrote group_comparison_sensitivity.csv\n")

# ---- copper across the three sample sets ----
cu_pts <- purrr::imap_dfr(SETS, ~ filter(.x, element == "Cu") %>% mutate(sample_set = .y)) %>%
  mutate(sample_set = factor(sample_set, levels = SET_LEVELS))
cu_stat <- results %>% filter(element == "Cu") %>%
  mutate(lab = sprintf("Δ=%+.3f\np=%.3f  (n=%d/%d)", diff, p, n_pos, n_neg))

p_cu <- ggplot(cu_pts, aes(group, log_ratio, fill = group)) +
  geom_violin(alpha = 0.22, colour = NA, scale = "width", width = 0.85) +
  geom_boxplot(width = 0.26, outlier.shape = NA, linewidth = 0.4, colour = "grey20") +
  geom_jitter(width = 0.09, size = 0.9, alpha = 0.4, colour = "grey25") +
  geom_text(data = cu_stat, aes(x = 1.5, y = Inf, label = lab),
            inherit.aes = FALSE, vjust = 1.1, size = 2.9, colour = "grey20", lineheight = 0.95) +
  facet_wrap(~sample_set, nrow = 1) +
  scale_fill_manual(values = GROUP_FILL, guide = "none") +
  labs(title = "Salivary copper, log10([Cu]/[S]) by SARS-CoV-2 status",
       subtitle = "Three sample-set definitions (sensitivity analysis)",
       x = NULL, y = "log10([Cu] / [S])",
       caption = "Unpaired Welch t-test per panel; mean difference and p annotated.") +
  theme_pub()
ggsave(file.path(ROOT, "outputs/figures/Cu_sample_set_sensitivity.pdf"), p_cu, width = 10, height = 5)
ggsave(file.path(ROOT, "outputs/figures/Cu_sample_set_sensitivity.png"), p_cu, width = 10, height = 5, dpi = 300)
cat("wrote Cu_sample_set_sensitivity.pdf/.png\n")

# ---- forest plot: Pos-Neg diff in log10(X/S) for all metals, three sets overlaid ----
fdat <- results %>%
  mutate(se = sqrt(sd_pos^2/n_pos + sd_neg^2/n_neg),
         lo = diff - 1.96*se, hi = diff + 1.96*se,
         element = factor(element, levels = rev(meta$element[order(meta$isotope)])),
         sig = !is.na(p) & p < 0.05)

p_forest <- ggplot(fdat, aes(diff, element, colour = sample_set)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.45,
                 position = position_dodge(width = 0.7)) +
  geom_point(aes(shape = sig), size = 1.8, position = position_dodge(width = 0.7)) +
  scale_shape_manual(values = c(`TRUE` = 19, `FALSE` = 1), name = "p < 0.05") +
  scale_colour_manual(values = c("A. as-published" = "#0072B2",
                                 "B. documented-excl" = "#009E73",
                                 "C. all samples" = "#D55E00"), name = "sample set") +
  labs(title = "SARS-CoV-2 effect on log10([X]/[S]) across sample-set definitions",
       subtitle = "Positive − Negative mean difference (95% CI). Filled = p < 0.05.",
       x = "Δ log10([X]/[S])  (Positive − Negative)", y = NULL) +
  theme_pub()
ggsave(file.path(ROOT, "outputs/figures/effect_forest_logXS.pdf"), p_forest, width = 9, height = 7)
ggsave(file.path(ROOT, "outputs/figures/effect_forest_logXS.png"), p_forest, width = 9, height = 7, dpi = 300)
cat("wrote effect_forest_logXS.pdf/.png\n")
