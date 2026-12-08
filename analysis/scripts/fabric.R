# fabric.R -- SPI, ER and IR of every specimen, read off its unit removal
# directions, with the eigenvalues of the orientation tensor behind ER and IR.
# The values come from par_fabric() (R/null_model.R: the arithmetic of
# compute_spi() and compute_ei() of spharmlithic 0.1.0, with which the formal
# results were made); compute_spi() and compute_ei() of the installed
# spharmlithic (0.2.1) only check them.
#
#   SPI = |mean(v_hat)|      ER = 1 - lam2 / lam1      IR = lam3 / lam1
#
# Input : data/raw/Scar_orientation_data.xlsx
# Output: results/fabric/fabric.csv
# Seed  : none

source("analysis/scripts/setup.R")
suppressPackageStartupMessages(library(spharmlithic))

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# one specimen -> the three parameters and the eigenvalues behind two of them;
# a specimen needs at least one usable direction (with one or two, ER and IR
# come from the same arithmetic, as in the old pipeline)
fabric_of <- function(sp) {
  out <- c(SPI = NA_real_, ER = NA_real_, IR = NA_real_,
           lam1 = NA_real_, lam2 = NA_real_, lam3 = NA_real_)
  if (sp$n_kept < 1) return(out)
  V   <- sp$v_hat
  lam <- pmax(sort(eigen((t(V) %*% V) / nrow(V), symmetric = TRUE)$values,
                   decreasing = TRUE), 0)                 # as par_fabric()
  c(par_fabric(V), lam1 = lam[1], lam2 = lam[2], lam3 = lam[3])
}

tbl <- bind_rows(lapply(specs, function(sp) {
  v <- fabric_of(sp)
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_kept,
                 SPI = v[["SPI"]], ER = v[["ER"]], IR = v[["IR"]],
                 lam1 = v[["lam1"]], lam2 = v[["lam2"]], lam3 = v[["lam3"]])
}))

# check against the package: the raw values of compute_spi() and compute_ei()
# (no rarefied values, no random interval). spharmlithic 0.2.0 normalises the
# input vectors again, so the last bits may differ: tolerance 1e-12. It returns
# NA for ER and IR below three directions; such specimens (values as in the old
# pipeline, see fabric_of()) are left out of the check.
PKG_TOL <- 1e-12
pkg_chk <- bind_rows(lapply(specs, function(sp) {
  if (sp$n_kept < 3) return(NULL)
  V  <- sp$v_hat
  v  <- fabric_of(sp)
  ps <- compute_spi(V[, 1], V[, 2], V[, 3], rarefied = FALSE, random_interval = FALSE)
  pe <- compute_ei(V[, 1], V[, 2], V[, 3], rarefied = FALSE, random_interval = FALSE)
  tibble::tibble(ID = sp$ID,
                 SPI  = ps$SPI_raw - v[["SPI"]],  ER   = pe$ER_raw - v[["ER"]],
                 IR   = pe$IR_raw - v[["IR"]],    lam1 = pe$lambda1 - v[["lam1"]],
                 lam2 = pe$lambda2 - v[["lam2"]], lam3 = pe$lambda3 - v[["lam3"]])
}))
pkg_maxdiff <- vapply(pkg_chk[, -1], function(x) max(abs(x)), numeric(1))
n_below3 <- sum(tbl$n_used < 3)
stopifnot(nrow(pkg_chk) == sum(tbl$n_used >= 3), !anyNA(pkg_maxdiff),
          all(pkg_maxdiff <= PKG_TOL))

# --- console report -----------------------------------------------------------

PARAMS <- c(SPI   = "|mean(v_hat)|, polar concentration",
            ER = "1 - lam2/lam1, axial concentration on one axis",
            IR   = "lam3/lam1, axial fill of the sphere")

cat("=== Removal-direction fabric (par_fabric), checked against spharmlithic ",
    as.character(utils::packageVersion("spharmlithic")), " ===\n", sep = "")
cat(sprintf("  %d specimens (%s); %d scars read, %d dropped as zero-length\n",
            nrow(tbl),
            paste(sprintf("%s %d", names(table(tbl$block)), table(tbl$block)),
                  collapse = ", "),
            sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))
for (nm in names(PARAMS)) cat(sprintf("  %-5s  %s\n", nm, PARAMS[[nm]]))
cat(sprintf("  package check (raw compute_spi/compute_ei), %d specimens with >= 3 directions, max |diff|: %s\n",
            nrow(pkg_chk), paste(sprintf("%s %.2g", names(pkg_maxdiff), pkg_maxdiff), collapse = ", ")))
cat(sprintf("  specimens with fewer than 3 directions (not checked): %d\n", n_below3))

save_result(tbl, "fabric.csv", "fabric")

exp_tbl <- filter_exp(tbl)

cat(sprintf("\n  EXP by core type (n = %d), median [IQR]:\n", nrow(exp_tbl)))
exp_tbl %>%
  group_by(Typology) %>%
  summarise(n = n(),
            SPI_median   = median(SPI),   SPI_IQR   = IQR(SPI),
            ER_median = median(ER), ER_IQR = IQR(ER),
            IR_median   = median(IR),   IR_IQR   = IQR(IR),
            .groups = "drop") %>%
  as.data.frame() %>%
  print(row.names = FALSE, digits = 4)

cat("\n  Kruskal-Wallis, parameter ~ Typology over the EXP sample:\n")
kw_tbl <- bind_rows(lapply(names(PARAMS), function(nm) {
  kw <- kruskal.test(exp_tbl[[nm]], exp_tbl$Typology)
  tibble::tibble(parameter = nm, chi2 = as.numeric(kw$statistic),
                 df = as.integer(kw$parameter), p = kw$p.value)
}))
print(as.data.frame(kw_tbl), row.names = FALSE, digits = 4)

cat("\n  Spearman between the three, EXP sample:\n")
print(round(cor(exp_tbl[, c("SPI", "ER", "IR")],
                method = "spearman"), 3))
