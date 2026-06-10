# Load and reshape the saliva metals data.
# Transform states per element X (S = sulfur, the normalizer):
#   raw = X ppb ; log_raw = log10(X) ; ratio = X/S ; log_ratio = log10(X/S)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(purrr)
})

if (!exists("ROOT")) ROOT <- "."

skewness <- function(x) {
  x <- x[is.finite(x)]; n <- length(x)
  if (n < 3) return(NA_real_)
  m <- mean(x); s <- sd(x)
  if (s == 0) return(NA_real_)
  (sum((x - m)^3) / n) / (s^3)
}

load_saliva <- function(root = ROOT) {
  dpath <- function(f) file.path(root, "data", f)

  meta   <- read.csv(dpath("metal_metadata.csv"), stringsAsFactors = FALSE)
  wide   <- read.csv(dpath("saliva_metals_per_sample.csv"), stringsAsFactors = FALSE,
                     check.names = FALSE)
  blanks <- read.csv(dpath("blanks.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  excl   <- read.csv(dpath("exclusions.csv"), stringsAsFactors = FALSE)

  elements   <- meta$element
  normalizer <- meta$element[meta$is_normalizer == "yes"][1]   # "S"
  excl_ids   <- unique(excl$saliva_id)

  wide <- wide %>%
    mutate(group    = factor(group, levels = c("Negative", "Positive")),
           excluded = saliva_id %in% excl_ids)

  S <- wide[[normalizer]]

  # long form with the four transform states
  long <- wide %>%
    select(saliva_id, group, sex, age, excluded, all_of(elements)) %>%
    pivot_longer(all_of(elements), names_to = "element", values_to = "raw") %>%
    left_join(select(meta, element, isotope, name, class, is_normalizer), by = "element") %>%
    group_by(saliva_id) %>%
    mutate(S = raw[element == normalizer][1]) %>%
    ungroup() %>%
    mutate(
      raw       = ifelse(raw <= 0, NA_real_, raw),
      ratio     = ifelse(is_normalizer == "yes", NA_real_, raw / S),
      log_raw   = ifelse(raw   > 0, log10(raw),   NA_real_),
      log_ratio = ifelse(!is.na(ratio) & ratio > 0, log10(ratio), NA_real_)
    )

  blanks_long <- blanks %>%
    pivot_longer(-sample_name, names_to = "element", values_to = "signal")

  # keep element ordering by isotope mass everywhere
  elem_order <- meta$element[order(meta$isotope)]
  long$element   <- factor(long$element,   levels = elem_order)
  blanks_long$element <- factor(blanks_long$element, levels = elem_order)
  meta$element   <- factor(meta$element,   levels = elem_order)

  list(wide = wide, long = long, meta = meta, blanks = blanks_long,
       elements = elements, normalizer = normalizer, excl_ids = excl_ids)
}

# quick label helper:  "Cu" -> "Cu (63)"
elem_label <- function(sym, meta) {
  iso <- meta$isotope[match(sym, meta$element)]
  ifelse(is.na(iso), as.character(sym), paste0(sym, " (", iso, ")"))
}
