# Procedural blanks, limits of detection, and %<LOD per element.
# LOD = mean(blank) + 3*SD(blank). Writes the table and a blank-vs-signal figure.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
})
if (!exists("ROOT")) ROOT <- "."
source(file.path(ROOT, "R", "theme_pub.R"))
source(file.path(ROOT, "R", "00_load.R"))

D <- load_saliva(); meta <- D$meta

# Keep only true procedural blanks (no sample matrix, sulfur near zero); the
# high-matrix "Blank_N" carryover/calibration runs are not valid for an LOD.
blanks_wide <- read.csv(file.path(ROOT, "data", "blanks.csv"), check.names = FALSE)
MATRIX_S_PPB <- 100
procedural <- blanks_wide[blanks_wide$S < MATRIX_S_PPB & !is.na(blanks_wide$S), ]
cat(sprintf("procedural blanks kept: %d of %d worklist blanks (S < %d ppb)\n",
            nrow(procedural), nrow(blanks_wide), MATRIX_S_PPB))

blanks_proc <- procedural %>%
  pivot_longer(-sample_name, names_to = "element", values_to = "signal")

lod <- blanks_proc %>%
  group_by(element) %>%
  summarise(blank_mean = mean(signal, na.rm = TRUE),
            blank_sd   = sd(signal,   na.rm = TRUE),
            LOD        = mean(signal, na.rm = TRUE) + 3 * sd(signal, na.rm = TRUE),
            .groups = "drop")

sig <- D$long %>% filter(!excluded) %>%
  group_by(element) %>%
  summarise(median_signal = median(raw, na.rm = TRUE),
            n = sum(is.finite(raw)), .groups = "drop")

qc <- lod %>% left_join(sig, by = "element") %>%
  rowwise() %>%
  mutate(pct_below_LOD = {
    v <- D$long$raw[D$long$element == element & !D$long$excluded]
    100 * mean(v < LOD, na.rm = TRUE)
  }) %>% ungroup() %>%
  left_join(select(meta, element, name, class, isotope), by = "element") %>%
  arrange(isotope) %>%
  mutate(signal_to_LOD = median_signal / LOD)

write.csv(qc %>% select(element, name, class, blank_mean, blank_sd, LOD,
                        median_signal, signal_to_LOD, pct_below_LOD, n),
          file.path(ROOT, "outputs/tables/blanks_LOD_by_metal.csv"), row.names = FALSE)
cat("wrote blanks_LOD_by_metal.csv\n")

# ---- figure: blank vs sample-median signal (log10 ppb), LOD marked ----
pdat <- qc %>%
  mutate(element = factor(element, levels = rev(meta$element[order(meta$isotope)]))) %>%
  transmute(element, class,
            blank = pmax(blank_mean, 1e-4), LOD, median = median_signal)

p_qc <- ggplot(pdat, aes(y = element)) +
  geom_segment(aes(x = LOD, xend = median, yend = element), colour = "grey80", linewidth = 0.6) +
  geom_point(aes(x = LOD), shape = 124, size = 3, colour = "grey45") +
  geom_point(aes(x = median, colour = class), size = 2.6) +
  scale_x_log10(labels = label_log(), breaks = 10^(-3:7)) +
  annotation_logticks(sides = "b", colour = "grey70") +
  scale_colour_manual(values = CLASS_COLS, name = "element class") +
  labs(title = "Sample signal sits far above the limit of detection",
       subtitle = "Per element: LOD (tick) = mean(blank)+3·SD(blank) vs sample median (dot). Log10 ppb.",
       x = "concentration (ppb, log10)", y = NULL,
       caption = "Procedural blanks are near-zero for Cu and S; the large raw variance reflects biological dilution, not contamination.") +
  theme_pub()
ggsave(file.path(ROOT, "outputs/figures/blank_vs_signal.pdf"), p_qc, width = 8, height = 7)
ggsave(file.path(ROOT, "outputs/figures/blank_vs_signal.png"), p_qc, width = 8, height = 7, dpi = 300)
cat("wrote blank_vs_signal.pdf/.png\n")
