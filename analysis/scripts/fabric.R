# fabric.R -- SPI, ER and IR of every specimen, read off its unit removal
# directions (spharmlithic::compute_spi and compute_ei), with the eigenvalues
# of the orientation tensor behind ER and IR.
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
# a specimen needs at least one usable direction
fabric_of <- function(sp) {
  out <- c(SPI = NA_real_, ER = NA_real_, IR = NA_real_,
           lam1 = NA_real_, lam2 = NA_real_, lam3 = NA_real_)
  if (sp$n_kept < 1) return(out)
  V  <- sp$v_hat
  ei <- compute_ei(V[, 1], V[, 2], V[, 3])
  c(SPI   = compute_spi(V[, 1], V[, 2], V[, 3]),
    ER = ei$E,
    IR   = ei$I,
    lam1  = ei$lambda1, lam2 = ei$lambda2, lam3 = ei$lambda3)
}

tbl <- bind_rows(lapply(specs, function(sp) {
  v <- fabric_of(sp)
  tibble::tibble(ID = sp$ID, block = sp$block, Typology = sp$Typology,
                 n_scar = sp$n_scar, n_used = sp$n_kept,
                 SPI = v[["SPI"]], ER = v[["ER"]], IR = v[["IR"]],
                 lam1 = v[["lam1"]], lam2 = v[["lam2"]], lam3 = v[["lam3"]])
}))

# par_fabric() (R/null_model.R), which reads the random cores, gives the same
# numbers to the bit
for (sp in specs) if (sp$n_kept >= 1)
  stopifnot(identical(unname(par_fabric(sp$v_hat)), unname(fabric_of(sp)[1:3])))

# --- console report -----------------------------------------------------------

PARAMS <- c(SPI   = "|mean(v_hat)|, polar concentration",
            ER = "1 - lam2/lam1, axial concentration on one axis",
            IR   = "lam3/lam1, axial fill of the sphere")

cat("=== Removal-direction fabric, via spharmlithic ",
    as.character(utils::packageVersion("spharmlithic")), " ===\n", sep = "")
cat(sprintf("  %d specimens (%s); %d scars read, %d dropped as zero-length\n",
            nrow(tbl),
            paste(sprintf("%s %d", names(table(tbl$block)), table(tbl$block)),
                  collapse = ", "),
            sum(tbl$n_scar), sum(tbl$n_scar - tbl$n_used)))
for (nm in names(PARAMS)) cat(sprintf("  %-5s  %s\n", nm, PARAMS[[nm]]))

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
