# R/rarefied/00_check_rarefied_indices.R
# -----------------------------------------------------------------------------
# Checks rarefied_indices() against the project's own code path.
#
#   1. m = n reproduces the raw values of every specimen in the workbook, as
#      fabric.R (spharmlithic) computes them.
#   2. The vectorised per-combination arithmetic equals a plain loop over the
#      combinations through spharmlithic::compute_SPI / compute_EI, for
#      m = 3, 4, 5.
#   3. The closed-form 3 x 3 eigenvalues equal eigen().
#   4. The combination draw, in both of its sampling regimes (the default
#      m = 3 lists every combination and keeps max_comb of them; m = 5 on the
#      largest core draws random subsets): max_comb distinct rows, the same
#      result under the same seed, and the caller's random stream left
#      untouched.
#   5. n < m gives NA and no combinations.
#   6. The interface: the default m is 3, the result is one row with exactly
#      rarefied_SPI, rarefied_ER, rarefied_IR, n_scar, n_comb, enumerated, and
#      the old name m_scar_values() is an alias of the same function.
#
# Output: results/rarefied/check_rarefied_indices.csv
# -----------------------------------------------------------------------------

source(here::here("R", "utils", "utils.R"))
source(here::here("R", "rarefied", "rarefied_indices.R"))

suppressPackageStartupMessages(library(spharmlithic))

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

checks <- list()
add_check <- function(name, value, tol) {
  checks[[length(checks) + 1L]] <<- tibble::tibble(
    check = name, value = value, tolerance = tol, pass = value <= tol)
}

PAR3 <- c("SPI", "ER", "IR")
RCOL <- stats::setNames(paste0("rarefied_", PAR3), PAR3)   # output column of each

# project code path, one set of scars
raw_of <- function(V) {
  ei <- compute_EI(V[, 1], V[, 2], V[, 3])
  c(SPI = compute_SPI(V[, 1], V[, 2], V[, 3]), ER = ei$E, IR = ei$I)
}

# ---- 1. m = n is the raw value, all specimens, from the scar table itself ------
d1 <- do.call(rbind, lapply(specs, function(sp) {
  g <- raw[raw$ID == sp$ID, , drop = FALSE]
  a <- stats::setNames(unlist(rarefied_indices(g, m = sp$n_kept)[RCOL]), PAR3)
  b <- raw_of(sp$v_hat)
  abs(a - b)
}))
cat(sprintf("1. m = n against the raw value, %d specimens (n = %d..%d):\n",
            length(specs), min(sapply(specs, `[[`, "n_kept")),
            max(sapply(specs, `[[`, "n_kept"))))
print(signif(apply(d1, 2, max, na.rm = TRUE), 3))
for (p in colnames(d1))
  add_check(paste0("m = n equals raw, ", p), max(d1[, p], na.rm = TRUE), 1e-12)

# the same through the stored tables, in case the scripts have moved since
fab <- readr::read_csv(here::here("results", "params", "fabric.csv"), show_col_types = FALSE)
mn <- do.call(rbind, lapply(specs, function(sp)
  rarefied_indices(sp, m = sp$n_kept)))
mn <- data.frame(ID = names(specs), mn[RCOL], check.names = FALSE)
names(mn)[-1] <- PAR3
j <- merge(mn, fab[, c("ID", "SPI", "ER", "IR")], by = "ID",
           suffixes = c("", ".tab"))
d1t <- c(SPI = max(abs(j$SPI - j$SPI.tab)), ER = max(abs(j$ER - j$ER.tab)),
         IR = max(abs(j$IR - j$IR.tab)))
cat(sprintf("   against results/params/fabric.csv (%d matched):\n", nrow(j)))
print(signif(d1t, 3))
for (p in names(d1t))
  add_check(paste0("m = n equals stored table, ", p), d1t[[p]], 1e-9)

# ---- 2. the vectorised arithmetic against a loop over combinations -------------
pick_ids <- names(specs)[sapply(specs, `[[`, "n_kept") %in% 8:14][1:6]
d2 <- do.call(rbind, lapply(pick_ids, function(id) {
  sp <- specs[[id]]
  do.call(rbind, lapply(3:5, function(m) {
    K <- utils::combn(sp$n_kept, m)
    loop <- colMeans(t(apply(K, 2, function(k)
      raw_of(sp$v_hat[k, , drop = FALSE]))))
    abs(stats::setNames(unlist(rarefied_indices(sp, m = m, max_comb = ncol(K))[RCOL]), PAR3) - loop)
  }))
}))
cat(sprintf("\n2. vectorised against a loop, %d specimens x m = 3, 4, 5, every combination:\n",
            length(pick_ids)))
print(signif(apply(d2, 2, max), 3))
for (p in colnames(d2))
  add_check(paste0("vectorised equals loop, ", p), max(d2[, p]), 1e-12)

# ---- 3. closed-form eigenvalues ---------------------------------------------------
set.seed(PROJECT_SEED)
ev <- replicate(20000, {
  U <- matrix(rnorm(3 * sample(3:8, 1)), ncol = 3)
  U <- U / sqrt(rowSums(U^2))
  TT <- crossprod(U) / nrow(U)
  a <- .sym3_eigenvalues(TT[1, 1], TT[2, 2], TT[3, 3], TT[1, 2], TT[1, 3], TT[2, 3])
  max(abs(a - eigen(TT, symmetric = TRUE)$values))
})
cat(sprintf("\n3. closed-form eigenvalues against eigen(), 20000 tensors: max |diff| = %.2e\n",
            max(ev)))
add_check("closed-form eigenvalues equal eigen()", max(ev), 1e-12)

# ---- 4. the draw, both regimes -------------------------------------------------------
big <- specs[[which.max(sapply(specs, `[[`, "n_kept"))]]
for (m in c(3L, 5L)) {
  set.seed(PROJECT_SEED); before <- .Random.seed
  a1 <- rarefied_indices(big, m = m)
  untouched <- identical(before, .Random.seed)
  a2 <- rarefied_indices(big, m = m)
  a3 <- rarefied_indices(big, m = m, seed = PROJECT_SEED + 1L)   # another seed
  cmb <- local({ set.seed(RAREFIED_SEED); .rarefied_combinations(big$n_kept, m, 2000L) })
  dup <- sum(duplicated(do.call(paste, as.data.frame(cmb$idx))))
  cat(sprintf(paste0("\n4. draw on %s (n = %d, m = %d, C(n,m) = %s): %d combinations, %d duplicated;\n",
                     "   same seed identical: %s; caller's stream untouched: %s;\n",
                     "   another seed moves SPI by %.4f\n"),
              big$ID, big$n_kept, m, format(choose(big$n_kept, m), big.mark = ","),
              a1$n_comb, dup, identical(a1, a2), untouched,
              abs(a1$rarefied_SPI - a3$rarefied_SPI)))
  add_check(sprintf("draw m = %d: combinations used = max_comb", m), abs(a1$n_comb - 2000), 0)
  add_check(sprintf("draw m = %d: duplicated combinations", m), dup, 0)
  add_check(sprintf("draw m = %d: same seed, same result", m), as.numeric(!identical(a1, a2)), 0)
  add_check(sprintf("draw m = %d: caller's random stream untouched", m), as.numeric(!untouched), 0)
}

# ---- 5. n < m --------------------------------------------------------------------
small <- rarefied_indices(list(v_hat = diag(3)[c(1, 2), ]))
cat(sprintf("\n5. n = 2, default m: %s\n", paste(format(small), collapse = " ")))
add_check("n < m gives NA and no combinations",
          as.numeric(!(all(is.na(unlist(small[RCOL]))) && small$n_comb == 0L)), 0)

# ---- 6. the interface -------------------------------------------------------------
one <- rarefied_indices(specs[[1]])
cat(sprintf("\n6. default m = %s; columns: %s\n", formals(rarefied_indices)$m,
            paste(names(one), collapse = ", ")))
add_check("default m is 3", abs(eval(formals(rarefied_indices)$m) - 3), 0)
add_check("one row, columns rarefied_SPI rarefied_ER rarefied_IR n_scar n_comb enumerated",
          as.numeric(!(nrow(one) == 1L && identical(names(one),
            c("rarefied_SPI", "rarefied_ER", "rarefied_IR",
              "n_scar", "n_comb", "enumerated")))), 0)
add_check("old name m_scar_values() is an alias of rarefied_indices()",
          as.numeric(!(identical(m_scar_values, rarefied_indices) &&
                       identical(m_scar_values(specs[[1]]), one))), 0)

tbl <- dplyr::bind_rows(checks)
cat("\n")
print(as.data.frame(tbl), row.names = FALSE, digits = 3)
cat(sprintf("\n  %d of %d checks pass\n", sum(tbl$pass), nrow(tbl)))
save_result(tbl, "check_rarefied_indices.csv", "rarefied")
