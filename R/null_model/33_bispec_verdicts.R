# R/null_model/33_bispec_verdicts.R
# -----------------------------------------------------------------------------
# STEP 6 of the bispectrum baseline -- a verdict for every experimental core,
# set beside the verdicts of SPI, ER and IR.
#
# Two questions: of the cores the three direction parameters detect, does the
# bispectrum detect them too? Does the bispectrum detect cores the three
# parameters do not?
#
# VERDICT. Each EXP core has its 28 features computed by the same closed-form
# chain as the random cores (core_features() in bispec_common.R, from its own
# v_hat), and its Mahalanobis D^2 is taken about the mean and covariance of the
# random cores WITH ITS OWN SCAR COUNT (bispec_null_fits.rds, stage 32). D^2
# above the bound of that n is "detected". The percentile is the share of the
# 5000 random cores of that n whose D^2 is smaller than the core.
#
# THE THREE PARAMETERS, from results/verdicts/verdicts.csv (stage 14): a core
# is detected if ANY of SPI above its random interval, ER above, or IR
# below; ER below or IR above is not a detection. The three individual
# verdicts are kept. SPI counts on every core, peripheral ones included: there
# it registers a shared inward plunge rather than one direction, but a value
# above the interval is still non-random. n is the number of scars that
# entered the computation, the same for all four readings (checked).
#
# Input : data/raw/Scar_orientation_data.xlsx
#         results/null_model/bispec_null_fits.rds (32)
#         results/verdicts/verdicts.csv (14)
# Output: results/verdicts/bispectrum_verdicts.csv   per core
#         results/verdicts/bispectrum_by_type.csv    per type, plus All
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "bispec_common.R"))

t0 <- proc.time()[["elapsed"]]

CLASSES <- c("both", "bispectrum only", "parameters only", "neither")

fits <- readRDS(NULL_DIR("bispec_null_fits.rds"))
stopifnot(identical(fits$features, FEATURES))

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs),
                                   Typology = vapply(specs, function(s) s$Typology, "")))
ids  <- meta$ID
n_of <- vapply(ids, function(i) specs[[i]]$n_kept, 1L)
if (any(!as.character(n_of) %in% names(fits$fits)))
  stop("a core has a scar count outside the simulated 3..60")

sc <- t(vapply(seq_along(ids), function(r) {
  f  <- fits$fits[[as.character(n_of[[r]])]]
  x  <- core_features(specs[[ids[r]]]$v_hat, fits$weight)
  d2 <- mahal2(x, f)
  c(D2 = d2, bound = f$bound, pct = 100 * mean(f$d2_null < d2))
}, numeric(3)))

ver <- readr::read_csv(here::here("results", "verdicts", "verdicts.csv"),
                       show_col_types = FALSE)
l1 <- ver %>%
  filter(assemblage == "EXP", parameter %in% c("SPI", "ER", "IR")) %>%
  select(ID = specimen, parameter, verdict, n) %>%
  tidyr::pivot_wider(names_from = parameter, values_from = c(verdict, n))

out <- tibble::tibble(ID = ids, type = as.character(meta$Typology), n = n_of,
                      D2 = sc[, "D2"], bound = sc[, "bound"], pct = sc[, "pct"]) %>%
  mutate(bispectrum_detected = D2 > bound) %>%
  left_join(l1, by = "ID")
if (anyNA(out$verdict_SPI) || anyNA(out$verdict_ER) || anyNA(out$verdict_IR))
  stop("a core has no SPI / ER / IR verdict in verdicts.csv")
stopifnot(all(out$n_SPI == out$n), all(out$n_ER == out$n), all(out$n_IR == out$n))

out <- out %>%
  mutate(parameters_detected = verdict_SPI == "above" |
                               verdict_ER == "above" | verdict_IR == "below",
         class = dplyr::case_when(
           bispectrum_detected & parameters_detected  ~ CLASSES[1],
           bispectrum_detected & !parameters_detected ~ CLASSES[2],
           !bispectrum_detected & parameters_detected ~ CLASSES[3],
           TRUE                                       ~ CLASSES[4])) %>%
  select(ID, type, n, D2, bound, pct, bispectrum_detected,
         SPI = verdict_SPI, ER = verdict_ER, IR = verdict_IR,
         parameters_detected, class) %>%
  arrange(factor(type, levels = TYPOLOGY_ORDER), ID)

by_type <- out %>%
  mutate(type = factor(type, levels = TYPOLOGY_ORDER)) %>%
  group_by(type) %>%
  summarise(cores = dplyr::n(),
            bispectrum_detected = sum(bispectrum_detected),
            parameters_detected = sum(parameters_detected),
            both = sum(class == CLASSES[1]),
            bispectrum_only = sum(class == CLASSES[2]),
            parameters_only = sum(class == CLASSES[3]),
            neither = sum(class == CLASSES[4]), .groups = "drop") %>%
  mutate(type = as.character(type))
by_type <- dplyr::bind_rows(by_type, by_type %>% select(-type) %>%
  summarise(dplyr::across(dplyr::everything(), sum)) %>%
  mutate(type = "All", .before = 1))

vdir <- here::here("results", "verdicts")
dir.create(vdir, showWarnings = FALSE, recursive = TRUE)
readr::write_csv(out,     file.path(vdir, "bispectrum_verdicts.csv"))
readr::write_csv(by_type, file.path(vdir, "bispectrum_by_type.csv"))

cat("=== STEP 6  bispectrum verdicts, 58 EXP cores, beside SPI / ER / IR ===\n")
print(as.data.frame(by_type), row.names = FALSE)
cat("\n  bispectrum only:\n")
print(as.data.frame(out %>% filter(class == CLASSES[2]) %>%
                      select(ID, type, n, D2, bound, pct, SPI, ER, IR)),
      row.names = FALSE, digits = 4)
cat("\n  parameters only:\n")
print(as.data.frame(out %>% filter(class == CLASSES[3]) %>%
                      select(ID, type, n, D2, bound, pct, SPI, ER, IR)),
      row.names = FALSE, digits = 4)
cat(sprintf("  wrote %s\n  wrote %s\n", fs_rel(file.path(vdir, "bispectrum_verdicts.csv")),
            fs_rel(file.path(vdir, "bispectrum_by_type.csv"))))
cat(sprintf("  33 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
