# sh_false_pos.R -- false positives of the F2 group test when two groups are
# knapped identically but differ in scar count. One data set: a template drawn
# at random from the 58 EXP cores; m cores per group (m = 10, 20); one core: n
# drawn uniformly from 3..30 (group A) or 20..40 (group B), n (start, direction)
# pairs drawn with replacement from the template (unit start vector r_hat,
# unit direction v_hat), each given its own vMF perturbation (kappa = KAPPA),
# the whole core turned by one random rotation. F2 = power spectrum of the
# directions and of the start vectors, z against random cores of the same n,
# signed log. W*d with Freedman-Lane, 999 permutations, designs: none; n;
# n + SPI + ER + IR. 1000 data sets per m.
#
# Input : data/raw/Scar_orientation_data.xlsx, results/sh_null_norm/power_null_fits.rds
# Output: results/sh_false_pos/f2_null_rates.csv
# Seed  : PROJECT_SEED + 1500000 + 10000 x m index + data set

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(parallel))
OUT <- "sh_false_pos"

SEED_PF <- PROJECT_SEED + 1500000L
D_SETS <- 1000L; B <- 999L; MS <- c(10L, 20L); RANGES <- list(c(3L, 30L), c(20L, 40L))
WORKERS <- 14L

specs <- specimen_vectors(read_scar_orientation())
meta  <- filter_exp(tibble::tibble(ID = names(specs), Typology = vapply(specs, `[[`, "", "Typology")))
TV <- lapply(meta$ID, function(i) specs[[i]]$v_hat)
TP <- lapply(meta$ID, function(i) specs[[i]]$r_hat)
stopifnot(all(vapply(TP, function(x) !anyNA(x), TRUE)))
pnul <- readRDS(here::here("results", "sh_null_norm", "power_null_fits.rds"))
WEIGHT <- pnul$weight

one_dataset <- function(im, d) {
  m <- MS[im]
  set.seed(SEED_PF + 10000L * im + d)
  t <- sample.int(length(TV), 1L)
  ns <- c(sample(seq(RANGES[[1]][1], RANGES[[1]][2]), m, TRUE), sample(seq(RANGES[[2]][1], RANGES[[2]][2]), m, TRUE))
  V <- vector("list", 2L * m); P <- V
  for (k in seq_len(2L * m)) {
    ix <- sample.int(nrow(TV[[t]]), ns[k], TRUE)
    v <- rvmf_about(TV[[t]][ix, , drop = FALSE], KAPPA)
    p <- rvmf_about(TP[[t]][ix, , drop = FALSE], KAPPA)
    R <- rand_rotation()
    V[[k]] <- v %*% t(R); P[[k]] <- p %*% t(R)
  }
  perms <- replicate(B, sample.int(2L * m))
  Sv <- slog_z(power_rows(sh_coef_list(V, WEIGHT)), ns, pnul$MU, pnul$SD)
  Sp <- slog_z(power_rows(sh_coef_list(P, WEIGHT)), ns, pnul$MU, pnul$SD)
  fab <- t(vapply(V, par_fabric, numeric(3)))
  g1 <- rep(c(TRUE, FALSE), each = m)
  DS <- list(none = matrix(1, 2L * m, 1), n = cbind(1, ns), n_SPI_ER_IR = cbind(1, ns, fab))
  X <- cbind(Sv, Sp)
  out <- vapply(DS, function(D) fl_p(X, D, g1, perms)[["p"]], 1)
  names(out) <- paste("F2", names(DS), sep = ".")
  c(m = m, d = d, template = t, out)
}

cl <- parallel::makeCluster(WORKERS)
invisible(parallel::clusterEvalQ(cl, suppressMessages(source(here::here("analysis", "scripts", "setup.R")))))
jobs <- expand.grid(d = seq_len(D_SETS), im = seq_along(MS))
parallel::clusterExport(cl, c("TV", "TP", "WEIGHT", "pnul", "SEED_PF", "MS", "RANGES", "B", "one_dataset", "jobs"))
P <- do.call(rbind, parallel::parLapplyLB(cl, seq_len(nrow(jobs)), function(r) one_dataset(jobs$im[r], jobs$d[r]),
                                          chunk.size = 25L))
parallel::stopCluster(cl)
P <- as.data.frame(P)

cols <- grep("^F2[.]", names(P), value = TRUE)
rates <- do.call(rbind, lapply(MS, function(m) do.call(rbind, lapply(cols, function(cn) {
  p <- P[[cn]][P$m == m]; r <- mean(p <= 0.05)
  sp <- strsplit(cn, ".", fixed = TRUE)[[1]]
  data.frame(m = m, features = sp[1], covariates = sp[2], rate = r,
             mc_se = sqrt(r * (1 - r) / length(p)), datasets = length(p), permutations = B)
}))))
rates$covariates <- c(none = "none", n = "n", n_SPI_ER_IR = "n + SPI + ER + IR")[rates$covariates]
utils::write.csv(rates, file.path(results_dir(OUT), "f2_null_rates.csv"), row.names = FALSE)
print(rates, digits = 3, row.names = FALSE)
