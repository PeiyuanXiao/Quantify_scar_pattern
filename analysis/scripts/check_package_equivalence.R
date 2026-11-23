# check_package_equivalence.R -- consistency check (plan A): can the results of
# the paper be reproduced with the exported functions of spharmlithic 0.2.0
# (b420411)?
#
# Not a pipeline unit: not registered in _targets.R or R/tar_pipeline.R.
# paper/_analysis.R reads its si_repro_table.csv for the reproduction table of
# the supplementary material (tbl-repro). Run from the project root:
#
#   Rscript analysis/scripts/check_package_equivalence.R
#
# The baseline and the package under test:
#   * the baseline is the formal output in results/ (BASE below): every
#     project value is read from it, or from the stored analysis_values
#     target. On 2026-11-22 these outputs were checked to be byte-identical
#     under spharmlithic 4103282 (0.1.0) and 0.2.0; that comparison used
#     results_before_v020/, a copy of results/ made before the switch;
#   * the package under test is spharmlithic 0.2.0 (b420411) in the main
#     library, attached in this session; every package value below comes from
#     it. Its R/ code is that of 12ffd30, which an earlier run checked;
#   * where the baseline holds no such value (per-core rarefied indices of the
#     experimental cores, rarefied indices at a full enumeration, the 22
#     SP-SPHARM features, the outline loops and their planes, the raw SPI of
#     the Liang Bua cores), it is computed by the project's own code in a
#     separate R process. That code calls no spharmlithic function
#     (par_fabric() in R/null_model.R carries the arithmetic of compute_spi()
#     and compute_ei() of 0.1.0), and each such block is checked against a
#     file of the baseline before it is used.
#
# Input : data/raw/ (the scar workbook and outlines.csv), results/
#         (fabric, sandinggai_summary, ideal_models, liangbua_vectors,
#         liangbua_groups, liangbua_subsets, liangbua_sh_test, fig_archaeo,
#         baseline, verdicts, scar_angles, angle_summary, sh_type_test),
#         _targets/ (analysis_values)
# Output: results/check_package_equivalence/*.csv, among them si_repro_table.csv,
#         read by paper/_analysis.R for tbl-repro of supplementary_1.qmd
# Seed  : the seed arguments of the package functions: 2226 (their default)
#         or the seed of the formal unit being repeated, named at each call

MAIN_LIB <- "F:/R/R-4.6.1/library"
NEW_LIB  <- MAIN_LIB                  # one library: the package under test is the installed one
NEW_VERSION <- "0.2.0"
NEW_SHA  <- "b420411"
OLD_SHA  <- NEW_SHA                   # the project process sees the same library; its code calls no spharmlithic function
BASE     <- "results"                 # the baseline: the formal outputs (byte-identical under 4103282 and 0.2.0, checked 2026-11-22)
NEED_FUN <- c("spi_ei_batch", "random_interval", "fit_intersection_plane",
              "cpi_pra_batch", "cpi_pra_per_scar", "spharm_spatiodirection",
              "compare_groups", "compare_indices")

# ---- 0. the package and the environment -------------------------------------------
suppressPackageStartupMessages(library(spharmlithic, lib.loc = NEW_LIB))
pd_new <- utils::packageDescription("spharmlithic", lib.loc = NEW_LIB)
pd_old <- utils::packageDescription("spharmlithic", lib.loc = MAIN_LIB)
stopifnot(
  pd_new$Version == NEW_VERSION, startsWith(pd_new$RemoteSha, NEW_SHA),
  normalizePath(find.package("spharmlithic"), winslash = "/") ==
    normalizePath(file.path(NEW_LIB, "spharmlithic"), winslash = "/"),
  normalizePath(getNamespaceInfo("spharmlithic", "path"), winslash = "/") ==
    normalizePath(file.path(NEW_LIB, "spharmlithic"), winslash = "/"),
  all(NEED_FUN %in% getNamespaceExports("spharmlithic")),
  startsWith(pd_old$RemoteSha, OLD_SHA))

source("analysis/scripts/setup.R")      # project readers, filters, constants, f/fp/pc
OUT <- "check_package_equivalence"
stopifnot(dir.exists(here::here(BASE)))
TOL <- 1e-8
ROOT <- normalizePath(here::here(), winslash = "/")

save_out <- function(df, name) {
  p <- file.path(results_dir(OUT), name)
  readr::write_csv(df, p, na = "NA")
  cat(sprintf("  wrote %s (%d rows)\n", fs_rel(p), nrow(df)))
  invisible(df)
}
maxabs <- function(x) if (!length(x) || all(is.na(x))) NA_real_ else max(abs(x), na.rm = TRUE)
na_mismatch <- function(a, b) sum(xor(is.na(a), is.na(b)))

# messages and warnings of every package call, kept for the record
PKG_NOTES <- list()
quietly <- function(label, expr) {
  msgs <- character(0); warns <- character(0)
  val <- withCallingHandlers(expr,
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (length(msgs) || length(warns))
    PKG_NOTES[[length(PKG_NOTES) + 1L]] <<- data.frame(
      call = label, kind = c(rep("message", length(msgs)), rep("warning", length(warns))),
      text = trimws(c(msgs, warns)), stringsAsFactors = FALSE)
  val
}

# one row of the overall summary per comparison
SUMMARY <- list()
add_summary <- function(section, item, n, maxdiff, mc_possible, decision_change, note = "") {
  SUMMARY[[length(SUMMARY) + 1L]] <<- data.frame(
    section = section, item = item, n_compared = n, max_abs_diff = maxdiff,
    mc_possible = mc_possible, decision_change = decision_change, note = note,
    stringsAsFactors = FALSE)
}

env <- data.frame(
  quantity = c("spharmlithic (checked) version", "spharmlithic (checked) RemoteSha",
               "spharmlithic (checked) library", "spharmlithic (checked) built",
               "spharmlithic (project process library) version", "spharmlithic (project process) RemoteSha",
               "spharmlithic (project process) library", "spharmlithic (project process) built",
               "R version", "platform", "baseline (project values)"),
  value = c(pd_new$Version, pd_new$RemoteSha, NEW_LIB, pd_new$Built,
            pd_old$Version, pd_old$RemoteSha, MAIN_LIB, pd_old$Built,
            R.version.string, R.version$platform, BASE), stringsAsFactors = FALSE)
cat("=== Package equivalence check ===\n")
print(env, row.names = FALSE, right = FALSE)
save_out(env, "env.csv")

# ---- 1. inputs ---------------------------------------------------------------------
raw  <- read_scar_orientation()                      # the scar coordinates of the workbook
fabric <- readr::read_csv(here::here(BASE, "fabric", "fabric.csv"), show_col_types = FALSE)
fabric_s <- filter_sdg(fabric)                       # EXP, IM, the 49 SDG cores
exp58 <- filter_exp(fabric)$ID
sdg49 <- sdg_sample()$ID
im_ids <- fabric$ID[fabric$block == "IM"]
stopifnot(length(exp58) == 58L, length(sdg49) == 49L, all(sdg49 %in% fabric$ID))

PKG_COLS <- c("ID", COORD_COLS)
scar_tab <- function(d, ids) {
  out <- as.data.frame(d[d$ID %in% ids, PKG_COLS, drop = FALSE])
  rownames(out) <- NULL
  out
}
all_ids <- fabric_s$ID                               # every specimen the formal tables read
grp_of <- function(id) ifelse(id %in% exp58, "EXP (58)",
                       ifelse(block_of(id) == "EXP", "EXP (other)",
                       ifelse(block_of(id) == "SDG", "SDG (49)", "IM")))

# Liang Bua: the formal reader output and liangbua_select() (lines >= LB_CUTOFF_MM)
lb_scars <- readr::read_csv(here::here(BASE, "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
lb_cores <- readr::read_csv(here::here(BASE, "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)
lb_sel <- liangbua_select(lb_scars, LB_CUTOFF_MM, FALSE)
lb_tab <- data.frame(ID = lb_sel$core, lb_sel[, COORD_COLS], stringsAsFactors = FALSE)
lb_tab <- lb_tab[order(match(lb_tab$ID, lb_cores$core)), ]
lb_group <- group_factor(lb_cores$group)             # levels: H. floresiensis, H. sapiens

# min_length. The project has no length cut-off for EXP, SDG and IM (only the
# zero-length test L > SCAR_LEN_MIN = 1e-10, as the package's .SCAR_LEN_MIN),
# so min_length = 0 there. Liang Bua keeps NURBS lines with L >= 5 mm, L the
# straight start-to-end distance -- the package's length. Check that the
# package's min_length = 5 on all NURBS lines keeps the same scars.
lb_lines <- lb_scars[lb_scars$kind == "nurbs_line", ]
lb_lines_tab <- data.frame(ID = lb_lines$core, lb_lines[, COORD_COLS], stringsAsFactors = FALSE)
n_ml <- quietly("spi_ei_batch LB min_length", spharmlithic::spi_ei_batch(
  lb_lines_tab, min_length = LB_CUTOFF_MM, rarefied = FALSE, random_interval = FALSE))
n_sel <- table(factor(lb_sel$core, levels = lb_cores$core))
len_check <- data.frame(core = lb_cores$core, project_n = as.integer(n_sel),
                        package_n_min_length = n_ml$n_scar[match(lb_cores$core, n_ml$ID)],
                        lines_total = as.integer(table(factor(lb_lines$core, levels = lb_cores$core))))
len_check$diff <- len_check$package_n_min_length - len_check$project_n
save_out(len_check, "1_lb_min_length_counts.csv")
add_summary("1", "Liang Bua scars kept: liangbua_select() vs min_length = 5",
            nrow(len_check), maxabs(len_check$diff), FALSE, any(len_check$diff != 0))

# ---- the project side computed by the project code, in its own process --------------
project_side <- function(root, old_sha, per_ids, base) {
  setwd(root)
  pd <- utils::packageDescription("spharmlithic")
  if (!startsWith(pd$RemoteSha, old_sha))
    stop("the project process did not load spharmlithic ", old_sha, ": ", pd$RemoteSha)
  source("analysis/scripts/setup.R")
  raw <- read_scar_orientation()
  specs <- specimen_vectors(raw)

  # SPI, ER, IR and the eigenvalues as fabric.R: par_fabric() (the arithmetic of
  # compute_spi() / compute_ei() of spharmlithic 0.1.0) and the tensor eigenvalues
  old <- do.call(rbind, lapply(names(specs), function(id) {
    V <- specs[[id]]$v_hat
    if (nrow(V) < 1L) return(NULL)
    fb <- par_fabric(V)
    lam <- pmax(sort(eigen((t(V) %*% V) / nrow(V), symmetric = TRUE)$values, decreasing = TRUE), 0)
    data.frame(ID = id, n = nrow(V), SPI = fb[["SPI"]], ER = fb[["ER"]], IR = fb[["IR"]],
               lam1 = lam[1], lam2 = lam[2], lam3 = lam[3])
  }))

  # rarefied indices: the formal rule (max_comb 2000, seed 2226) and every combination
  rar <- do.call(rbind, lapply(names(specs), function(id) {
    V <- specs[[id]]$v_hat
    if (nrow(V) < 3L) return(NULL)
    a <- rarefied_indices(list(v_hat = V))
    b <- rarefied_indices(list(v_hat = V), max_comb = choose(nrow(V), 3))
    data.frame(ID = id, n = nrow(V), n_comb = a$n_comb, enumerated = a$enumerated,
               rSPI = a$rarefied_SPI, rER = a$rarefied_ER, rIR = a$rarefied_IR,
               full_enumerated = b$enumerated,
               fSPI = b$rarefied_SPI, fER = b$rarefied_ER, fIR = b$rarefied_IR)
  }))

  # Liang Bua: raw indices as liangbua_groups.R (par_fabric: SPI by the old
  # compute_spi), rarefied at k = 3..6 with every combination
  scars <- readr::read_csv(file.path(base, "liangbua_vectors", "lb_scars.csv"), show_col_types = FALSE)
  cores <- readr::read_csv(file.path(base, "liangbua_vectors", "lb_cores.csv"), show_col_types = FALSE)
  sel <- liangbua_select(scars, LB_CUTOFF_MM, FALSE)
  lb <- do.call(rbind, lapply(cores$core, function(cc) {
    U <- liangbua_vhat(sel[sel$core == cc, ])
    fb <- par_fabric(U)
    row <- data.frame(core = cc, group = cores$group[cores$core == cc], n = nrow(U),
                      SPI = fb[["SPI"]], ER = fb[["ER"]], IR = fb[["IR"]])
    for (k in 3:6) {
      r <- rarefied_indices(list(v_hat = U), m = k, max_comb = choose(nrow(U), k))
      row[[paste0("full_SPI_k", k)]] <- r$rarefied_SPI
      row[[paste0("full_ER_k", k)]] <- r$rarefied_ER
      row[[paste0("full_IR_k", k)]] <- r$rarefied_IR
    }
    row
  }))

  # SP-SPHARM features: sh_type_test.R (EXP) and liangbua_sh_test.R (LB)
  meta <- filter_exp(tibble::tibble(ID = names(specs),
                                    Typology = vapply(specs, function(s) s$Typology, "")))
  ids <- meta$ID
  X <- t(vapply(ids, function(i) pair_mean_features(specs[[i]][c("v_hat", "r_hat")]),
                numeric(length(PM_FEATURES))))
  colnames(X) <- PM_FEATURES
  typ <- droplevels(meta$Typology)
  set.seed(1L)
  wd_exp <- as.numeric(WdStar::WdS.test(stats::dist(X), typ, nrep = 9)$statistic)
  dv <- lapply(cores$core, function(cc) derive_scar_vectors(as.data.frame(sel[sel$core == cc, ])))
  X_lb <- t(vapply(dv, function(x) pair_mean_features(x[c("v_hat", "r_hat")]),
                   numeric(length(PM_FEATURES))))
  colnames(X_lb) <- PM_FEATURES
  rownames(X_lb) <- cores$core
  wd_lb <- as.numeric(WdStar::WdS.test(stats::dist(X_lb), group_factor(cores$group),
                                       nrep = 9)$statistic)

  # the planes of the peripheral cores as the formal analysis computes them
  # from data/raw/outlines.csv (outline_basis, K = 64) and the frame checks
  bases <- do.call(rbind, lapply(per_ids, function(id) {
    ob <- outline_basis(id, 64L)
    data.frame(ID = id, nx = ob$normal[1], ny = ob$normal[2], nz = ob$normal[3],
               cx = ob$centroid_area[1], cy = ob$centroid_area[2], cz = ob$centroid_area[3],
               flatness = ob$flatness, n_points = nrow(ob$loop))
  }))
  frames <- as.data.frame(outline_frame_check(per_ids, raw = raw))

  list(sha = pd$RemoteSha, lib = find.package("spharmlithic"), old = old, rar = rar,
       lb = lb, X = X, typ = as.character(typ), wd_exp = wd_exp, X_lb = X_lb, wd_lb = wd_lb,
       bases = bases, frames = frames)
}

cpi_desc <- readr::read_csv(here::here(BASE, "angle_summary", "cpi_pra_descriptive.csv"),
                            show_col_types = FALSE)
per_exp <- cpi_desc$ID[cpi_desc$assemblage == "EXP"]
per_sdg <- cpi_desc$ID[cpi_desc$assemblage == "SDG"]
stopifnot(length(per_exp) == 26L, length(per_sdg) == 18L)

cat("\n  project side: running the project code in a separate process ...\n")
proj <- callr::r(project_side, args = list(root = ROOT, old_sha = OLD_SHA,
                                            per_ids = c(per_exp, per_sdg), base = BASE),
                 libpath = MAIN_LIB, show = FALSE)
stopifnot(startsWith(proj$sha, OLD_SHA))
cat("  project process used spharmlithic", proj$sha, "from", proj$lib, "\n")

# validate the recomputed project blocks against saved formal outputs
v_old <- merge(fabric[, c("ID", "SPI", "ER", "IR", "lam1", "lam2", "lam3")], proj$old, by = "ID",
               suffixes = c("", ".re"))
sdg_cores <- readr::read_csv(here::here(BASE, "sandinggai_summary", "sdg_cores.csv"), show_col_types = FALSE)
im_rar <- readr::read_csv(here::here(BASE, "ideal_models", "ideal_models_rarefied.csv"), show_col_types = FALSE)
lb_k <- readr::read_csv(here::here(BASE, "liangbua_subsets", "lb_subset_cores.csv"), show_col_types = FALSE)
lb_fig <- readr::read_csv(here::here(BASE, "fig_archaeo", "fig_archaeo_values.csv"), show_col_types = FALSE)
# fig_archaeo_values.csv is one long table (kind = point, slope, box, box_point,
# d); the raw IR and ER of each core are its points with k = "Raw". One row per
# core: core, n, raw_IR, raw_ER
lb_fig <- local({
  p <- lb_fig[lb_fig$kind == "point" & lb_fig$k == "Raw", ]
  ir <- p[p$variable == "IR", ]; er <- p[p$variable == "ER", ]
  j <- match(ir$core, er$core)
  stopifnot(nrow(ir) == nrow(lb_cores), nrow(er) == nrow(lb_cores), !anyDuplicated(ir$core),
            !anyNA(j), all(ir$n == er$n[j]), setequal(ir$core, lb_cores$core))
  data.frame(core = ir$core, n = ir$n, raw_IR = ir$value, raw_ER = er$value[j])
})
pm_type <- readr::read_csv(here::here(BASE, "sh_type_test", "pm_type_test.csv"), show_col_types = FALSE)
pm_pw <- readr::read_csv(here::here(BASE, "sh_type_test", "pm_type_pairwise.csv"), show_col_types = FALSE)
pm_lb <- readr::read_csv(here::here(BASE, "liangbua_sh_test", "pm_lb_tests.csv"), show_col_types = FALSE)
r_sdg <- proj$rar[match(sdg_cores$ID, proj$rar$ID), ]
r_im <- proj$rar[match(im_rar$ID, proj$rar$ID), ]
lb3 <- lb_k[lb_k$k == 3, ]
validation <- data.frame(
  block = c("par_fabric() + tensor eigenvalues (project code) vs results/fabric/fabric.csv",
            "rarefied (project code) vs results/sandinggai_summary/sdg_cores.csv",
            "rarefied (project code) vs results/ideal_models/ideal_models_rarefied.csv",
            "LB raw IR, ER (project code) vs results/fig_archaeo/fig_archaeo_values.csv",
            "LB rarefied k = 3 full enumeration vs lb_subset_cores.csv (all enumerated)",
            "EXP 22 features: W*d statistic vs results/sh_type_test/pm_type_test.csv",
            "LB 22 features: W*d statistic vs results/liangbua_sh_test/pm_lb_tests.csv"),
  max_abs_diff = c(
    maxabs(unlist(v_old[, c("SPI", "ER", "IR", "lam1", "lam2", "lam3")] -
                  v_old[, paste0(c("SPI", "ER", "IR", "lam1", "lam2", "lam3"), ".re")])),
    maxabs(c(r_sdg$rSPI - sdg_cores$rarefied_SPI, r_sdg$rER - sdg_cores$rarefied_ER,
             r_sdg$rIR - sdg_cores$rarefied_IR)),
    maxabs(c(r_im$rSPI - im_rar$rarefied_SPI, r_im$rER - im_rar$rarefied_ER,
             r_im$rIR - im_rar$rarefied_IR)),
    maxabs(c(proj$lb$IR[match(lb_fig$core, proj$lb$core)] - lb_fig$raw_IR,
             proj$lb$ER[match(lb_fig$core, proj$lb$core)] - lb_fig$raw_ER)),
    maxabs(c(proj$lb$full_IR_k3[match(lb3$core, proj$lb$core)] - lb3$rarefied_IR,
             proj$lb$full_ER_k3[match(lb3$core, proj$lb$core)] - lb3$rarefied_ER,
             proj$lb$full_SPI_k3[match(lb3$core, proj$lb$core)] - lb3$rarefied_SPI)),
    abs(proj$wd_exp - pm_type$value[pm_type$quantity == "W*d Typology alone, statistic"]),
    abs(proj$wd_lb - pm_lb$statistic)))
validation$ok <- validation$max_abs_diff < TOL
print(validation, row.names = FALSE, digits = 3)
save_out(validation, "0_project_side_validation.csv")
stopifnot(all(validation$ok), all(lb3$enumerated))

# ---- 2.1 raw and rarefied SPI, ER, IR -------------------------------------------------
cat("\n=== 2.1 raw and rarefied SPI, ER, IR ===\n")
pk <- quietly("spi_ei_batch EXP/SDG/IM m = 3", spharmlithic::spi_ei_batch(
  scar_tab(raw, all_ids), m = 3, max_comb = 2000, seed = 2226))
stopifnot(setequal(pk$ID, all_ids))
pk <- pk[match(all_ids, pk$ID), ]

proj_rar <- proj$rar
proj_rar$rSPI_formal <- proj_rar$rSPI; proj_rar$rER_formal <- proj_rar$rER; proj_rar$rIR_formal <- proj_rar$rIR
# formal outputs where they exist: SDG and IM; EXP from the project code (no saved per-core value)
i <- match(sdg_cores$ID, proj_rar$ID)
proj_rar[i, c("rSPI_formal", "rER_formal", "rIR_formal")] <- sdg_cores[, c("rarefied_SPI", "rarefied_ER", "rarefied_IR")]
i <- match(im_rar$ID, proj_rar$ID)
proj_rar[i, c("rSPI_formal", "rER_formal", "rIR_formal")] <- im_rar[, c("rarefied_SPI", "rarefied_ER", "rarefied_IR")]
proj_rar$source <- ifelse(proj_rar$ID %in% sdg_cores$ID, "results/sandinggai_summary/sdg_cores.csv",
                   ifelse(proj_rar$ID %in% im_rar$ID, "results/ideal_models/ideal_models_rarefied.csv",
                          "project rarefied_indices() (project process; not saved in results/)"))

long_idx <- function() {
  rows <- list()
  for (p in c("SPI", "ER", "IR")) {
    f_i <- match(all_ids, fabric$ID)
    rows[[length(rows) + 1L]] <- data.frame(
      group = grp_of(all_ids), ID = all_ids, n = pk$n_scar, n_project = fabric$n_used[f_i],
      index = p, reading = "raw",
      enumerated = NA, project = fabric[[p]][f_i], package = pk[[paste0(p, "_raw")]],
      project_source = "results/fabric/fabric.csv", stringsAsFactors = FALSE)
    r_i <- match(all_ids, proj_rar$ID)
    rows[[length(rows) + 1L]] <- data.frame(
      group = grp_of(all_ids), ID = all_ids, n = pk$n_scar, n_project = proj_rar$n[r_i],
      index = p, reading = "rarefied m = 3",
      enumerated = choose(pk$n_scar, 3) <= 2000,
      project = proj_rar[[paste0("r", p, "_formal")]][r_i], package = pk[[paste0(p, "_rarefied")]],
      project_source = proj_rar$source[r_i], stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}
d21 <- long_idx()
d21$diff <- d21$package - d21$project
stopifnot(all(d21$n == d21$n_project, na.rm = TRUE))

# Liang Bua
pk_lb <- quietly("spi_ei_batch LB m = 3", spharmlithic::spi_ei_batch(lb_tab, m = 3, max_comb = 2000, seed = 2226))
pk_lb <- pk_lb[match(lb_cores$core, pk_lb$ID), ]
pl <- proj$lb[match(lb_cores$core, proj$lb$core), ]
lf <- lb_fig[match(lb_cores$core, lb_fig$core), ]
l3 <- lb3[match(lb_cores$core, lb3$core), ]
d21_lb <- rbind(
  data.frame(group = "LB", ID = lb_cores$core, n = pk_lb$n_scar, n_project = pl$n, index = "SPI",
             reading = "raw", enumerated = NA, project = pl$SPI, package = pk_lb$SPI_raw,
             project_source = "project par_fabric() (project process; not saved in results/)"),
  data.frame(group = "LB", ID = lb_cores$core, n = pk_lb$n_scar, n_project = lf$n, index = "ER",
             reading = "raw", enumerated = NA, project = lf$raw_ER, package = pk_lb$ER_raw,
             project_source = "results/fig_archaeo/fig_archaeo_values.csv"),
  data.frame(group = "LB", ID = lb_cores$core, n = pk_lb$n_scar, n_project = lf$n, index = "IR",
             reading = "raw", enumerated = NA, project = lf$raw_IR, package = pk_lb$IR_raw,
             project_source = "results/fig_archaeo/fig_archaeo_values.csv"),
  do.call(rbind, lapply(c("SPI", "ER", "IR"), function(p) data.frame(
    group = "LB", ID = lb_cores$core, n = pk_lb$n_scar, n_project = l3$n, index = p,
    reading = "rarefied m = 3", enumerated = choose(pk_lb$n_scar, 3) <= 2000,
    project = l3[[paste0("rarefied_", p)]], package = pk_lb[[paste0(p, "_rarefied")]],
    project_source = "results/liangbua_subsets/lb_subset_cores.csv (k = 3)"))))
d21_lb$diff <- d21_lb$package - d21_lb$project
d21 <- rbind(d21, d21_lb)
save_out(d21, "2_1_indices_raw_rarefied.csv")

for (g in unique(d21$group)) for (rd in c("raw", "rarefied m = 3")) {
  s <- d21[d21$group == g & d21$reading == rd, ]
  if (rd == "raw") {
    add_summary("2.1", sprintf("%s raw SPI/ER/IR", g), nrow(s), maxabs(s$diff), FALSE,
                na_mismatch(s$project, s$package) > 0)
  } else {
    for (en in c(TRUE, FALSE)) {
      ss <- s[s$enumerated == en, ]
      if (!nrow(ss)) next
      add_summary("2.1", sprintf("%s rarefied m = 3, %s", g,
                                 if (en) "C(n,3) <= 2000: every combination" else "C(n,3) > 2000: 2000 drawn"),
                  nrow(ss), maxabs(ss$diff), !en, na_mismatch(ss$project, ss$package) > 0,
                  sprintf("%d cores", length(unique(ss$ID))))
    }
  }
}

# full enumeration on both sides for the cores with more than 2000 combinations
mc_ids <- unique(d21$ID[d21$reading == "rarefied m = 3" & d21$enumerated %in% FALSE & d21$group != "LB"])
full_max <- max(choose(pk$n_scar, 3))
pk_full <- quietly("spi_ei_batch full enumeration", spharmlithic::spi_ei_batch(
  scar_tab(raw, mc_ids), m = 3, max_comb = full_max, seed = 2226, raw = FALSE, random_interval = FALSE))
pr_full <- proj$rar[match(pk_full$ID, proj$rar$ID), ]
stopifnot(all(pr_full$full_enumerated))
d21_full <- do.call(rbind, lapply(c("SPI", "ER", "IR"), function(p) {
  s2000 <- d21[d21$reading == "rarefied m = 3" & d21$index == p, ]
  s2000 <- s2000[match(pk_full$ID, s2000$ID), ]
  data.frame(group = grp_of(pk_full$ID), ID = pk_full$ID, n = pk_full$n_scar,
             n_comb_total = choose(pk_full$n_scar, 3), index = p,
             project_full = pr_full[[paste0("f", p)]], package_full = pk_full[[paste0(p, "_rarefied")]],
             project_2000 = s2000$project, package_2000 = s2000$package)
}))
d21_full$diff_full <- d21_full$package_full - d21_full$project_full
d21_full$project_2000_minus_full <- d21_full$project_2000 - d21_full$project_full
d21_full$package_2000_minus_full <- d21_full$package_2000 - d21_full$package_full
save_out(d21_full, "2_1_rarefied_full_enumeration.csv")
add_summary("2.1", "rarefied m = 3 at full enumeration, cores with C(n,3) > 2000 (both sides)",
            nrow(d21_full), maxabs(d21_full$diff_full), FALSE, FALSE,
            sprintf("%d cores; max |2000-draw minus full| project %.2g, package %.2g", length(mc_ids),
                    maxabs(d21_full$project_2000_minus_full), maxabs(d21_full$package_2000_minus_full)))

# Liang Bua k = 4..6 (the formal values: max_comb 2000, seed 2226), and at full enumeration
d21_k <- do.call(rbind, lapply(4:6, function(k) {
  pkk <- quietly(sprintf("spi_ei_batch LB m = %d", k), spharmlithic::spi_ei_batch(
    lb_tab, m = k, max_comb = 2000, seed = 2226, raw = FALSE, random_interval = FALSE))
  pkk <- pkk[match(lb_cores$core, pkk$ID), ]
  pkf <- quietly(sprintf("spi_ei_batch LB m = %d full", k), spharmlithic::spi_ei_batch(
    lb_tab, m = k, max_comb = max(choose(pkk$n_scar, k)), seed = 2226, raw = FALSE,
    random_interval = FALSE))
  pkf <- pkf[match(lb_cores$core, pkf$ID), ]
  lk <- lb_k[lb_k$k == k, ][match(lb_cores$core, lb_k$core[lb_k$k == k]), ]
  do.call(rbind, lapply(c("SPI", "ER", "IR"), function(p) data.frame(
    k = k, ID = lb_cores$core, n = pkk$n_scar, enumerated = choose(pkk$n_scar, k) <= 2000,
    index = p, project = lk[[paste0("rarefied_", p)]], package = pkk[[paste0(p, "_rarefied")]],
    project_full = pl[[paste0("full_", p, "_k", k)]], package_full = pkf[[paste0(p, "_rarefied")]])))
}))
d21_k$diff <- d21_k$package - d21_k$project
d21_k$diff_full <- d21_k$package_full - d21_k$project_full
save_out(d21_k, "2_1_lb_k4_k6.csv")
for (en in c(TRUE, FALSE)) {
  s <- d21_k[d21_k$enumerated == en, ]
  if (nrow(s)) add_summary("2.1", sprintf("LB rarefied k = 4-6, %s", if (en) "every combination" else "2000 drawn"),
                           nrow(s), maxabs(s$diff), !en, FALSE, sprintf("%d core x k cells", nrow(s) / 3))
}
add_summary("2.1", "LB rarefied k = 4-6 at full enumeration (both sides)", nrow(d21_k),
            maxabs(d21_k$diff_full), FALSE, FALSE)

# old compute_spi()/compute_ei() (= results/fabric) against the new raw columns
spec_v <- specimen_vectors(raw)
d21_old <- do.call(rbind, lapply(fabric$ID, function(id) {
  V <- spec_v[[id]]$v_hat
  if (nrow(V) < 3L) return(NULL)
  s <- quietly("compute_spi raw", spharmlithic::compute_spi(V[, 1], V[, 2], V[, 3], rarefied = FALSE,
                                                             random_interval = FALSE))
  e <- quietly("compute_ei raw", spharmlithic::compute_ei(V[, 1], V[, 2], V[, 3], rarefied = FALSE,
                                                           random_interval = FALSE))
  fr <- fabric[fabric$ID == id, ]
  data.frame(ID = id, block = fr$block, n = nrow(V),
             quantity = c("SPI", "ER", "IR", "lambda1", "lambda2", "lambda3"),
             old_formal = c(fr$SPI, fr$ER, fr$IR, fr$lam1, fr$lam2, fr$lam3),
             new_raw = c(s$SPI_raw, e$ER_raw, e$IR_raw, e$lambda1, e$lambda2, e$lambda3))
}))
d21_old$diff <- d21_old$new_raw - d21_old$old_formal
d21_old$identical_bits <- d21_old$new_raw == d21_old$old_formal
save_out(d21_old, "2_1_old_vs_new_compute_spi_ei.csv")
add_summary("2.1", "old compute_spi/compute_ei (fabric.csv) vs new $SPI_raw, $ER_raw, $IR_raw, lambdas",
            nrow(d21_old), maxabs(d21_old$diff), FALSE, FALSE,
            sprintf("%d specimens; %d of %d values identical to the bit", length(unique(d21_old$ID)),
                    sum(d21_old$identical_bits), nrow(d21_old)))

# ---- 2.2 random intervals -------------------------------------------------------------
cat("\n=== 2.2 random intervals ===\n")
N_MAX <- max(c(pk$n_scar, pk_lb$n_scar))
fine <- utils::read.csv(here::here(BASE, "baseline", "baseline_quantiles_fine.csv"), stringsAsFactors = FALSE)
fine <- fine[fine$null == "isotropic", ]
btab <- utils::read.csv(here::here(BASE, "baseline", "baseline_table.csv"), comment.char = "#",
                        stringsAsFactors = FALSE)
q_of <- function(par, n, p) fine$q[fine$parameter == par & fine$n == n & abs(fine$prob - p) < 1e-9]
ri <- spharmlithic::random_interval(c("SPI", "ER", "IR"), n = 3:200)
ri$project_lower <- mapply(q_of, ri$parameter, ri$n, 0.025)
ri$project_upper <- mapply(q_of, ri$parameter, ri$n, 0.975)
bi <- match(paste(ri$parameter, ri$n), paste(btab$parameter, btab$n))
ri$table_lower <- btab$null_lower05[bi]
ri$table_upper <- btab$null_upper95[bi]
ri$diff_lower <- ri$lower - ri$project_lower
ri$diff_upper <- ri$upper - ri$project_upper
ri$in_use <- ri$n <= N_MAX
save_out(as.data.frame(ri), "2_2_random_interval.csv")
for (p in c("SPI", "ER", "IR")) {
  s <- ri[ri$parameter == p & ri$in_use, ]
  add_summary("2.2", sprintf("random interval %s, n = 3..%d (bounds)", p, N_MAX), 2 * nrow(s),
              maxabs(c(s$diff_lower, s$diff_upper)), p != "SPI", FALSE,
              sprintf("n = 3..200: max |diff| %.2g; vs baseline_table.csv (n <= 60) %.2g",
                      maxabs(c(ri$diff_lower[ri$parameter == p], ri$diff_upper[ri$parameter == p])),
                      maxabs(c(ri$lower - ri$table_lower, ri$upper - ri$table_upper)[c(ri$parameter, ri$parameter) == p])))
}

# verdicts: the package's raw value and interval against results/verdicts/verdicts.csv
verd <- readr::read_csv(here::here(BASE, "verdicts", "verdicts.csv"), show_col_types = FALSE)
side <- c(SPI = "above", ER = "above", IR = "below")
d22 <- do.call(rbind, lapply(c("SPI", "ER", "IR"), function(p) {
  v <- pk[[paste0(p, "_raw")]]; lo <- pk[[paste0(p, "_lower")]]; hi <- pk[[paste0(p, "_upper")]]
  three <- ifelse(v > hi, "above", ifelse(v < lo, "below", "indistinguishable"))
  data.frame(specimen = pk$ID, parameter = p, n = pk$n_scar, package_value = v,
             package_lower = lo, package_upper = hi, package_vs_random = pk[[paste0(p, "_vs_random")]],
             package_verdict = three, package_is_signal = three == side[[p]])
}))
d22 <- merge(verd[, c("specimen", "assemblage", "type", "parameter", "n", "value", "band_lower95",
                      "band_upper95", "verdict", "is_signal")],
             d22, by = c("specimen", "parameter"), all.x = TRUE, suffixes = c("_project", "_package"))
d22$verdict_changed <- d22$verdict != d22$package_verdict
d22$signal_changed <- d22$is_signal != d22$package_is_signal
d22$diff_lower <- d22$package_lower - d22$band_lower95
d22$diff_upper <- d22$package_upper - d22$band_upper95
d22$in_exp58 <- d22$specimen %in% exp58
save_out(d22, "2_2_verdicts.csv")
stopifnot(!anyNA(d22$verdict), !anyNA(d22$package_verdict))
add_summary("2.2", "verdict per specimen x index (EXP all, SDG 49, IM): changed calls",
            nrow(d22), sum(d22$verdict_changed), FALSE, any(d22$verdict_changed),
            sprintf("max |bound diff| %.2g; signal changes %d", maxabs(c(d22$diff_lower, d22$diff_upper)),
                    sum(d22$signal_changed)))
save_out(d22[d22$verdict_changed | d22$signal_changed, ], "2_2_verdicts_changed.csv")

# tbl-s5-exp from the package verdicts
av <- targets::tar_read(analysis_values, store = here::here("_targets"))
s5_pkg <- do.call(rbind, lapply(TYPOLOGY_ORDER, function(ty) {
  d <- d22[d22$in_exp58 & d22$type == ty, ]
  data.frame(type = ty, cores = length(unique(d$specimen)),
             SPI = sum(d$package_is_signal[d$parameter == "SPI"]),
             ER = sum(d$package_is_signal[d$parameter == "ER"]),
             IR = sum(d$package_is_signal[d$parameter == "IR"]),
             any = sum(tapply(d$package_is_signal, d$specimen, any)))
}))
s5_pkg <- rbind(s5_pkg, data.frame(type = "All", t(colSums(s5_pkg[, -1])), check.names = FALSE))
s5_proj <- as.data.frame(av$si_tbl_s5_exp)
s5 <- merge(s5_proj, s5_pkg, by = "type", suffixes = c("_project", "_package"), sort = FALSE)
save_out(s5, "2_2_tbl_s5_exp.csv")
s5_d <- unlist(s5[, paste0(c("cores", "SPI", "ER", "IR", "any"), "_package")] -
               s5[, paste0(c("cores", "SPI", "ER", "IR", "any"), "_project")])
add_summary("2.2", "tbl-s5-exp counts (incl. Discoid any = 0/5)", length(s5_d), maxabs(s5_d), FALSE,
            any(s5_d != 0), sprintf("Discoid any: project %d, package %d",
                                    s5$any_project[s5$type == "Discoid"], s5$any_package[s5$type == "Discoid"]))

# ---- 2.3 CPI and PRA -------------------------------------------------------------------
cat("\n=== 2.3 CPI and PRA ===\n")
per_ids <- c(per_exp, per_sdg)
frame_admitted <- eval(parse(text = sub("^FRAME_ADMITTED *<- *", "",
  grep("^FRAME_ADMITTED", readLines(here::here("analysis", "scripts", "scar_angles.R")), value = TRUE))))
asm_of <- function(id) ifelse(id %in% per_exp, "EXP", "SDG")

# (a) the scars of the workbook with data/raw/outlines.csv, read as a package
# user reads them (the points in order, the first point not repeated)
pub <- readr::read_csv(here::here("data", "raw", "outlines.csv"), show_col_types = FALSE,
                       col_types = readr::cols(ID = "c", point = "i", X = "d", Y = "d", Z = "d"))
loops <- lapply(split(pub, factor(pub$ID, levels = unique(pub$ID))), function(d) {
  d <- d[order(d$point), ]
  stopifnot(identical(d$point, seq_len(nrow(d))))
  as.matrix(d[, c("X", "Y", "Z")])
})
stopifnot(all(per_ids %in% names(loops)))
loops <- loops[per_ids]
planes <- lapply(per_ids, function(id) quietly(paste("fit_intersection_plane", id),
                                                spharmlithic::fit_intersection_plane(loops[[id]])))
names(planes) <- per_ids
b <- proj$bases[match(per_ids, proj$bases$ID), ]
d23_plane <- do.call(rbind, lapply(seq_along(per_ids), function(i) {
  pl <- planes[[i]]
  n_p <- c(b$nx[i], b$ny[i], b$nz[i]); c_p <- c(b$cx[i], b$cy[i], b$cz[i])
  dt <- sum(pl$normal * n_p)
  # atan2(|a x b|, |a . b|): acos() of a dot product near 1 turns a rounding
  # error of 1e-16 into an angle of about 1e-6 degrees
  data.frame(ID = per_ids[i], assemblage = asm_of(per_ids[i]),
             normal_dot = dt,
             normal_angle_deg = atan2(sqrt(sum(cross3(pl$normal, n_p)^2)), abs(dt)) * 180 / pi,
             normal_max_component_diff = max(abs(pl$normal - sign(dt) * n_p)),
             normal_same_sign = dt > 0,
             centre_dist_mm = sqrt(sum((pl$centre - c_p)^2)),
             flatness_diff = pl$flatness - b$flatness[i],
             loop_points = nrow(pl$loop), project_loop_points = b$n_points[i])
}))
save_out(d23_plane, "2_3a_planes.csv")
add_summary("2.3a", "plane normal angle (deg), outlines.csv", nrow(d23_plane),
            maxabs(d23_plane$normal_angle_deg), FALSE, FALSE,
            sprintf("normal sign identical in %d of %d", sum(d23_plane$normal_same_sign), nrow(d23_plane)))
add_summary("2.3a", "plane centre distance (mm), outlines.csv", nrow(d23_plane),
            maxabs(d23_plane$centre_dist_mm), FALSE, FALSE)

# per scar
ps_exp <- readr::read_csv(here::here(BASE, "scar_angles", "cpi_per_scar.csv"), show_col_types = FALSE)
ps_sdg <- readr::read_csv(here::here(BASE, "scar_angles", "sdg_cpi_pra_per_scar.csv"), show_col_types = FALSE)
ps_proj <- rbind(ps_exp[ps_exp$block == "EXP", c("ID", "scar", "CPI", "PRA")],
                 ps_sdg[, c("ID", "scar", "CPI", "PRA")])
d23_scar <- do.call(rbind, lapply(per_ids, function(id) {
  pkps <- quietly(paste("cpi_pra_per_scar", id), spharmlithic::cpi_pra_per_scar(
    scar_tab(raw, id)[, COORD_COLS], loops[[id]]))
  pr <- ps_proj[ps_proj$ID == id, ]
  stopifnot(nrow(pr) == nrow(pkps))
  data.frame(ID = id, assemblage = asm_of(id), scar = pr$scar, package_row = pkps$scar,
             CPI_project = pr$CPI, CPI_package = pkps$CPI, PRA_project = pr$PRA, PRA_package = pkps$PRA,
             dist_to_outline = pkps$dist_to_outline)
}))
d23_scar$CPI_diff <- d23_scar$CPI_package - d23_scar$CPI_project
d23_scar$PRA_diff <- d23_scar$PRA_package - d23_scar$PRA_project
save_out(d23_scar, "2_3a_per_scar.csv")
add_summary("2.3a", "per-scar CPI (deg), outlines.csv", nrow(d23_scar), maxabs(d23_scar$CPI_diff),
            FALSE, na_mismatch(d23_scar$CPI_project, d23_scar$CPI_package) > 0)
add_summary("2.3a", "per-scar PRA (deg), outlines.csv", nrow(d23_scar), maxabs(d23_scar$PRA_diff),
            FALSE, FALSE)

# per core
core_cmp <- function(pkb, label) {
  pc_ <- cpi_desc[match(pkb$ID, cpi_desc$ID), ]
  out <- data.frame(ID = pkb$ID, assemblage = pc_$assemblage, class = pc_$class, n_scar = pkb$n_scar,
                    frame_ok = pkb$frame_ok, start_dist = pkb$start_dist)
  for (cc in c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD", "n_cpi")) {
    out[[paste0(cc, "_project")]] <- pc_[[cc]]
    out[[paste0(cc, "_package")]] <- pkb[[cc]]
    out[[paste0(cc, "_diff")]] <- pkb[[cc]] - pc_[[cc]]
  }
  out$scenario <- label
  out
}
pk_cpi_a <- quietly("cpi_pra_batch (a)", spharmlithic::cpi_pra_batch(scar_tab(raw, per_ids), loops))
pk_cpi_a <- pk_cpi_a[match(per_ids, pk_cpi_a$ID), ]
d23_core <- core_cmp(pk_cpi_a, "(a) outlines.csv + workbook scars")
save_out(d23_core, "2_3a_per_core.csv")
for (cc in c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD", "n_cpi"))
  add_summary("2.3a", sprintf("per-core %s, outlines.csv", cc), nrow(d23_core),
              maxabs(d23_core[[paste0(cc, "_diff")]]), FALSE, FALSE)

fr <- proj$frames[match(per_ids, proj$frames$ID), ]
d23_frame <- data.frame(ID = per_ids, assemblage = asm_of(per_ids),
                        project_resid_frac = fr$resid_frac, project_in_frame = fr$in_frame,
                        project_admitted = per_ids %in% frame_admitted,
                        project_used = fr$in_frame | per_ids %in% frame_admitted,
                        package_start_dist = pk_cpi_a$start_dist, package_frame_ok = pk_cpi_a$frame_ok)
d23_frame$start_dist_diff <- d23_frame$package_start_dist - d23_frame$project_resid_frac
d23_frame$frame_call_differs <- d23_frame$package_frame_ok != d23_frame$project_in_frame
save_out(d23_frame, "2_3a_frame_check.csv")
add_summary("2.3a", "frame check: package start_dist vs project resid_frac", nrow(d23_frame),
            maxabs(d23_frame$start_dist_diff), FALSE, any(d23_frame$frame_call_differs),
            sprintf("package frame_ok FALSE: %s; project admitted: %s",
                    paste(d23_frame$ID[!d23_frame$package_frame_ok], collapse = ", "),
                    paste(frame_admitted, collapse = ", ")))

# ---- 2.4 SP-SPHARM features -------------------------------------------------------------
cat("\n=== 2.4 SP-SPHARM features ===\n")
FEAT <- colnames(proj$X)
blk <- function(f) sub("_[0-9]+$", "", f)
pk_sd <- quietly("spharm_spatiodirection EXP", spharmlithic::spharm_spatiodirection(scar_tab(raw, exp58)))
pk_sd <- pk_sd[match(rownames(proj$X), pk_sd$ID), ]
stopifnot(identical(as.character(pk_sd$ID), rownames(proj$X)), identical(attr(pk_sd, "features"), FEAT) ||
            identical(FEAT, setdiff(names(pk_sd), c("ID", "n_scar"))))
pk_sd_lb <- quietly("spharm_spatiodirection LB", spharmlithic::spharm_spatiodirection(lb_tab))
pk_sd_lb <- pk_sd_lb[match(rownames(proj$X_lb), pk_sd_lb$ID), ]
feat_long <- function(Xp, Xk, ids, sample) {
  do.call(rbind, lapply(FEAT, function(ft) data.frame(
    sample = sample, ID = ids, feature = ft, block = blk(ft),
    project = Xp[, ft], package = Xk[[ft]], diff = Xk[[ft]] - Xp[, ft],
    ratio = Xk[[ft]] / Xp[, ft])))
}
d24 <- rbind(feat_long(proj$X, pk_sd, rownames(proj$X), "EXP (58)"),
             feat_long(proj$X_lb, pk_sd_lb, rownames(proj$X_lb), "LB (21)"))
save_out(d24, "2_4_features_per_core.csv")
d24_f <- do.call(rbind, lapply(split(d24, list(d24$sample, d24$feature), drop = TRUE), function(s)
  data.frame(sample = s$sample[1], feature = s$feature[1], block = s$block[1], n = nrow(s),
             max_abs_diff = maxabs(s$diff), mean_diff = mean(s$diff),
             ratio_median = stats::median(s$ratio), ratio_sd = stats::sd(s$ratio))))
d24_f <- d24_f[order(d24_f$sample, match(d24_f$feature, FEAT)), ]
save_out(d24_f, "2_4_features_by_feature.csv")
for (sm in unique(d24$sample)) for (bk in c("dir", "start", "same", "diff")) {
  s <- d24[d24$sample == sm & d24$block == bk, ]
  add_summary("2.4", sprintf("%s features, block %s", sm, bk), nrow(s), maxabs(s$diff), FALSE, FALSE)
}

# ---- 2.5 group tests ------------------------------------------------------------------
cat("\n=== 2.5 group tests ===\n")
typ <- factor(proj$typ, levels = TYPOLOGY_ORDER)
typ <- droplevels(typ)
SEED_T <- SEED + 3500L
cg <- quietly("compare_groups EXP, seed SEED + 3500", spharmlithic::compare_groups(
  pk_sd, group = typ, features = FEAT, permutations = N_PERM, seed = SEED_T))
wd_o <- cg$overall[cg$overall$test == "W*d", ]
pw <- as.data.frame(cg$pairwise)
pw$pair <- paste(pw$group1, "-", pw$group2)
pw <- pw[match(pm_pw$pair, pw$pair), ]
# the same pairs, one call per pair with the formal per-pair seed SEED + 3600 + k
pw_seed <- do.call(rbind, lapply(seq_len(nrow(pm_pw)), function(k) {
  ab <- strsplit(pm_pw$pair[k], " - ", fixed = TRUE)[[1]]
  sel <- typ %in% ab
  r <- quietly(sprintf("compare_groups pair %d", k), spharmlithic::compare_groups(
    pk_sd[sel, ], group = droplevels(factor(typ[sel], levels = ab)), features = FEAT,
    permutations = N_PERM, seed = SEED + 3600L + k))
  o <- r$overall[r$overall$test == "W*d", ]
  data.frame(pair = pm_pw$pair[k], Wd_pairseed = o$statistic, Wd_p_pairseed = o$p)
}))
pw_seed$Wd_p_adj_pairseed <- stats::p.adjust(pw_seed$Wd_p_pairseed, "holm")
d25_pw <- data.frame(pair = pm_pw$pair, n_a = pm_pw$n_a, n_b = pm_pw$n_b,
                     stat_project = pm_pw$stat, stat_package = pw$Wd, stat_diff = pw$Wd - pm_pw$stat,
                     p_project = pm_pw$p, p_package = pw$Wd_p, p_holm_project = pm_pw$p_holm,
                     p_holm_package = pw$Wd_p_adj, p_package_pairseed = pw_seed$Wd_p_pairseed,
                     p_holm_package_pairseed = pw_seed$Wd_p_adj_pairseed,
                     stat_diff_pairseed = pw_seed$Wd_pairseed - pm_pw$stat,
                     PERMANOVA_p_adj = pw$PERMANOVA_p_adj, PERMDISP_p_adj = pw$PERMDISP_p_adj, note = pw$note)
d25_pw$sig_project <- d25_pw$p_holm_project <= 0.05
d25_pw$sig_package <- d25_pw$p_holm_package <= 0.05
d25_pw$sig_package_pairseed <- d25_pw$p_holm_package_pairseed <= 0.05
save_out(d25_pw, "2_5_compare_groups_pairwise.csv")

cg_lb <- quietly("compare_groups LB, seed SEED_LB + 10", spharmlithic::compare_groups(
  pk_sd_lb, group = lb_group, features = FEAT, permutations = N_PERM, seed = SEED_LB + 10L))
wd_lb <- cg_lb$overall[cg_lb$overall$test == "W*d", ]
d25_ov <- data.frame(
  test = c("EXP five types, overall W*d", "LB two groups, W*d"),
  stat_project = c(pm_type$value[pm_type$quantity == "W*d Typology alone, statistic"], pm_lb$statistic),
  stat_package = c(wd_o$statistic, wd_lb$statistic),
  p_project = c(pm_type$value[pm_type$quantity == "W*d Typology alone, p"], pm_lb$p),
  p_package = c(wd_o$p, wd_lb$p),
  seed = c(SEED_T, SEED_LB + 10L),
  project_routine = "WdStar::WdS.test")
d25_ov$stat_diff <- d25_ov$stat_package - d25_ov$stat_project
d25_ov$p_diff <- d25_ov$p_package - d25_ov$p_project
save_out(d25_ov, "2_5_compare_groups_overall.csv")
save_out(as.data.frame(cg$overall), "2_5_compare_groups_exp_package_overall_all_tests.csv")

add_summary("2.5", "compare_groups W*d statistic (EXP overall, 10 pairs, LB)", 12,
            maxabs(c(d25_ov$stat_diff, d25_pw$stat_diff, d25_pw$stat_diff_pairseed)), FALSE, FALSE)
add_summary("2.5", "compare_groups W*d p (EXP overall, LB)", 2, maxabs(d25_ov$p_diff), TRUE,
            any((d25_ov$p_package <= 0.05) != (d25_ov$p_project <= 0.05)))
add_summary("2.5", "compare_groups pairwise W*d p and Holm p (one call, seed SEED + 3500)", 20,
            maxabs(c(d25_pw$p_package - d25_pw$p_project, d25_pw$p_holm_package - d25_pw$p_holm_project)),
            TRUE, any(d25_pw$sig_package != d25_pw$sig_project),
            sprintf("Holm p <= 0.05: project %d/10, package %d/10", sum(d25_pw$sig_project), sum(d25_pw$sig_package)))
add_summary("2.5", "compare_groups pairwise W*d p and Holm p (per-pair seeds SEED + 3600 + k)", 20,
            maxabs(c(d25_pw$p_package_pairseed - d25_pw$p_project,
                     d25_pw$p_holm_package_pairseed - d25_pw$p_holm_project)),
            TRUE, any(d25_pw$sig_package_pairseed != d25_pw$sig_project),
            sprintf("Holm p <= 0.05: package %d/10", sum(d25_pw$sig_package_pairseed)))

# compare_indices, Liang Bua
lb_gt <- readr::read_csv(here::here(BASE, "liangbua_groups", "lb_group_tests.csv"), show_col_types = FALSE)
lb_dci <- readr::read_csv(here::here(BASE, "liangbua_groups", "lb_d_ci.csv"), show_col_types = FALSE)
lb_kt <- readr::read_csv(here::here(BASE, "liangbua_subsets", "lb_subset_tests.csv"), show_col_types = FALSE)
lb_dat <- data.frame(ID = pk_lb$ID, group = lb_group, IR_raw = pk_lb$IR_raw, ER_raw = pk_lb$ER_raw,
                     IR_rarefied = pk_lb$IR_rarefied, ER_rarefied = pk_lb$ER_rarefied)
for (k in 4:6) {
  kk <- d21_k[d21_k$k == k, ]
  lb_dat[[paste0("IR_rarefied_k", k)]] <- kk$package[kk$index == "IR"][match(lb_dat$ID, kk$ID[kk$index == "IR"])]
  lb_dat[[paste0("ER_rarefied_k", k)]] <- kk$package[kk$index == "ER"][match(lb_dat$ID, kk$ID[kk$index == "ER"])]
}
CI_COLS <- c("IR_raw", "ER_raw", "IR_rarefied", "ER_rarefied", paste0(rep(c("IR", "ER"), 3), "_rarefied_k",
                                                                     rep(4:6, each = 2)))
proj_of <- function(col) {
  if (col %in% c("IR_raw", "ER_raw", "IR_rarefied", "ER_rarefied")) {
    v <- c(IR_raw = "IR", ER_raw = "ER", IR_rarefied = "rarefied_IR", ER_rarefied = "rarefied_ER")[[col]]
    g <- lb_gt[lb_gt$variable == v, ]; dc <- lb_dci[lb_dci$variable == v, ]
    c(mean1 = g$mean_Hf, mean2 = g$mean_Hs, p = g$p_welch, smd = dc$d, lo = dc$ci_lo, hi = dc$ci_hi)
  } else {
    k <- as.integer(sub(".*_k", "", col)); v <- paste0("rarefied_", substr(col, 1, 2))
    r <- lb_kt[lb_kt$variable == v & lb_kt$k == k, ]
    c(mean1 = r$mean_Hf, mean2 = r$mean_Hs, p = r$p_welch, smd = r$d_signed, lo = r$ci_lo, hi = r$ci_hi)
  }
}
ci_run <- function(seed) {
  r <- quietly(sprintf("compare_indices LB seed %d", seed), spharmlithic::compare_indices(
    lb_dat, cols = CI_COLS, group = lb_dat$group, boot = 9999, seed = seed))
  as.data.frame(r$pairwise)
}
ci_proj_seed <- ci_run(SEED_LB + 20L)
ci_def_seed <- ci_run(2226L)
d25_ci <- do.call(rbind, lapply(CI_COLS, function(cc) {
  pr <- proj_of(cc)
  a <- ci_proj_seed[ci_proj_seed$index == cc, ]; b2 <- ci_def_seed[ci_def_seed$index == cc, ]
  data.frame(index = cc, group1 = a$group1, group2 = a$group2,
             mean1_project = pr[["mean1"]], mean1_package = a$mean1,
             mean2_project = pr[["mean2"]], mean2_package = a$mean2,
             p_project = pr[["p"]], p_package = a$p,
             smd_project = pr[["smd"]], smd_package = a$smd,
             ci_lo_project = pr[["lo"]], ci_lo_package_seed_formal = a$smd_lower, ci_lo_package_seed_2226 = b2$smd_lower,
             ci_hi_project = pr[["hi"]], ci_hi_package_seed_formal = a$smd_upper, ci_hi_package_seed_2226 = b2$smd_upper)
}))
# d signed on both sides: H. floresiensis minus H. sapiens (group1 minus group2)
stopifnot(all(d25_ci$group1 == "H. floresiensis"), all(d25_ci$group2 == "H. sapiens"))
d25_ci$diff_p <- d25_ci$p_package - d25_ci$p_project
d25_ci$diff_smd <- d25_ci$smd_package - d25_ci$smd_project
d25_ci$diff_ci_formal_seed <- pmax(abs(d25_ci$ci_lo_package_seed_formal - d25_ci$ci_lo_project),
                                   abs(d25_ci$ci_hi_package_seed_formal - d25_ci$ci_hi_project))
d25_ci$diff_ci_seed_2226 <- pmax(abs(d25_ci$ci_lo_package_seed_2226 - d25_ci$ci_lo_project),
                                 abs(d25_ci$ci_hi_package_seed_2226 - d25_ci$ci_hi_project))
save_out(d25_ci, "2_5_compare_indices_lb.csv")
add_summary("2.5", "compare_indices LB: Welch p, means, SMD (raw, k = 3..6)", 4 * nrow(d25_ci),
            maxabs(c(d25_ci$diff_p, d25_ci$diff_smd, d25_ci$mean1_package - d25_ci$mean1_project,
                     d25_ci$mean2_package - d25_ci$mean2_project)), FALSE, FALSE)
add_summary("2.5", "compare_indices LB: SMD 95% CI, seed = formal SEED_LB + 20", 2 * nrow(d25_ci),
            maxabs(d25_ci$diff_ci_formal_seed), FALSE, FALSE)
add_summary("2.5", "compare_indices LB: SMD 95% CI, package default seed 2226", 2 * nrow(d25_ci),
            maxabs(d25_ci$diff_ci_seed_2226), TRUE,
            any(sign(d25_ci$ci_lo_package_seed_2226) != sign(d25_ci$ci_lo_project) |
                sign(d25_ci$ci_hi_package_seed_2226) != sign(d25_ci$ci_hi_project)))

# compare_indices, EXP Levallois vs Discoid on the CPI/PRA summaries of 2.3 (a)
ang_dat <- data.frame(ID = pk_cpi_a$ID, class = factor(d23_core$class, levels = c("Levallois", "Discoid")),
                      pk_cpi_a[, c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")])
ang_dat <- ang_dat[d23_core$assemblage == "EXP", ]
ci_ang <- quietly("compare_indices EXP Lev vs Disc", spharmlithic::compare_indices(
  ang_dat, cols = c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD"), group = ang_dat$class, boot = 9999))
cia <- as.data.frame(ci_ang$pairwise)
d25_ang <- data.frame(index = cia$index, n1 = cia$n1, n2 = cia$n2,
                      mean_lev_project = unlist(av[c("cpi_mean_lev", "cpi_gmd_lev", "pra_mean_lev", "pra_gmd_lev")]),
                      mean_lev_package = cia$mean1,
                      mean_disc_project = unlist(av[c("cpi_mean_disc", "cpi_gmd_disc", "pra_mean_disc", "pra_gmd_disc")]),
                      mean_disc_package = cia$mean2,
                      p_project = unlist(av[c("cpi_mean_p", "cpi_gmd_p", "pra_mean_p", "pra_gmd_p")]),
                      p_package = cia$p, smd_package = cia$smd, smd_lower = cia$smd_lower, smd_upper = cia$smd_upper)
d25_ang$diff_p <- d25_ang$p_package - d25_ang$p_project
save_out(d25_ang, "2_5_compare_indices_exp_cpi_pra.csv")
add_summary("2.5", "compare_indices EXP Levallois vs Discoid: Welch p and means (CPI/PRA mean, GMD)",
            3 * nrow(d25_ang), maxabs(c(d25_ang$diff_p, d25_ang$mean_lev_package - d25_ang$mean_lev_project,
                                        d25_ang$mean_disc_package - d25_ang$mean_disc_project)), FALSE,
            any((d25_ang$p_package <= 0.05) != (d25_ang$p_project <= 0.05)))

# ---- 5. text values that would change ------------------------------------------------------
cat("\n=== text values ===\n")
fmt <- function(x, how) switch(how, f0 = f(x, 0), f1 = f(x, 1), f2 = f(x, 2), f3 = f(x, 3),
                               fp = fp(x), pc0 = pc(x, 0), int = as.character(x))
# the package values of a Liang Bua column; d and its interval signed, as the
# text values lb_d_* (H. floresiensis minus H. sapiens; group1 of compare_indices)
lbv <- function(cc, what, seed = "formal") {
  r <- d25_ci[d25_ci$index == cc, ]
  stopifnot(nrow(r) == 1L, r$group1 == "H. floresiensis", r$group2 == "H. sapiens")
  lo <- if (seed == "formal") r$ci_lo_package_seed_formal else r$ci_lo_package_seed_2226
  hi <- if (seed == "formal") r$ci_hi_package_seed_formal else r$ci_hi_package_seed_2226
  switch(what, d = r$smd_package, lo = lo, hi = hi, p = r$p_package,
         m1 = r$mean1_package, m2 = r$mean2_package)
}
tt_ang <- function(col) {
  a <- ang_dat[[col]][ang_dat$class == "Levallois"]; b2 <- ang_dat[[col]][ang_dat$class == "Discoid"]
  t <- stats::t.test(a, b2)
  c(diff = unname(t$estimate[1] - t$estimate[2]), lo = t$conf.int[1], hi = t$conf.int[2], p = t$p.value)
}
sdg_a <- pk_cpi_a[pk_cpi_a$ID %in% per_sdg, ]
disc_a <- pk_cpi_a[pk_cpi_a$ID %in% cpi_desc$ID[cpi_desc$assemblage == "EXP" & cpi_desc$class == "Discoid"], ]
rgv <- function(x) c(min(x), max(x))
tv <- list(
  list("lb_ir_hf", "f2", av$lb_ir_hf, lbv("IR_raw", "m1")),
  list("lb_ir_hs", "f2", av$lb_ir_hs, lbv("IR_raw", "m2")),
  list("lb_rir_hf", "f3", av$lb_rir_hf, lbv("IR_rarefied", "m1")),
  list("lb_rir_hs", "f3", av$lb_rir_hs, lbv("IR_rarefied", "m2")),
  list("lb_d_ir_rar / lb_d_ir_raw", "pc0", av$lb_d_ir_rar / av$lb_d_ir_raw, lbv("IR_rarefied", "d") / lbv("IR_raw", "d")),
  list("lb_d_ir_k6 / lb_d_ir_raw", "pc0", av$lb_d_ir_k6 / av$lb_d_ir_raw, lbv("IR_rarefied_k6", "d") / lbv("IR_raw", "d")),
  list("180 - cpi_mean_disc", "f0", 180 - av$cpi_mean_disc, 180 - mean(disc_a$CPI_mean)),
  list("pra_gmd_diff", "f1", av$pra_gmd_diff, tt_ang("PRA_GMD")[["diff"]]),
  list("pra_gmd_ci_lo", "f1", av$pra_gmd_ci_lo, tt_ang("PRA_GMD")[["lo"]]),
  list("pra_gmd_ci_hi", "f1", av$pra_gmd_ci_hi, tt_ang("PRA_GMD")[["hi"]]),
  list("pra_gmd_p", "fp", av$pra_gmd_p, tt_ang("PRA_GMD")[["p"]]),
  list("cpi_mean_p (fig-angles)", "fp", av$cpi_mean_p, tt_ang("CPI_mean")[["p"]]),
  list("cpi_gmd_p (fig-angles)", "fp", av$cpi_gmd_p, tt_ang("CPI_GMD")[["p"]]),
  list("pra_mean_p (fig-angles)", "fp", av$pra_mean_p, tt_ang("PRA_mean")[["p"]]),
  list("pm_type_p_alone", "fp", av$pm_type_p_alone, wd_o$p),
  list("pm_pairs_sig (seed SEED + 3500, one call)", "int", av$pm_pairs_sig, sum(d25_pw$sig_package)),
  list("pm_pairs_sig (per-pair seeds)", "int", av$pm_pairs_sig, sum(d25_pw$sig_package_pairseed)),
  list("pm_lb_p (_analysis.R only)", "fp", av$pm_lb_p, wd_lb$p))
for (nm in c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD")) {
  pv <- rgv(cpi_desc[[nm]][cpi_desc$assemblage == "SDG"]); kv <- rgv(sdg_a[[nm]])
  tv[[length(tv) + 1L]] <- list(sprintf("SDG range of %s (min)", nm), "f0", pv[1], kv[1])
  tv[[length(tv) + 1L]] <- list(sprintf("SDG range of %s (max)", nm), "f0", pv[2], kv[2])
}
pv <- rgv(cpi_desc$CPI_mean[cpi_desc$assemblage == "EXP" & cpi_desc$class == "Discoid"])
tv[[length(tv) + 1L]] <- list("EXP Discoid range of CPI_mean (min)", "f0", pv[1], min(disc_a$CPI_mean))
tv[[length(tv) + 1L]] <- list("EXP Discoid range of CPI_mean (max)", "f0", pv[2], max(disc_a$CPI_mean))
# tbl-liangbua cells
tbl_lb <- list(IR = c("IR_raw", "IR_rarefied", paste0("IR_rarefied_k", 4:6)),
               ER = c("ER_raw", "ER_rarefied", paste0("ER_rarefied_k", 4:6)))
nm_lb <- list(IR = list(d = c("lb_d_ir_raw", "lb_d_ir_rar", "lb_d_ir_k4", "lb_d_ir_k5", "lb_d_ir_k6"),
                        p = c("lb_ir_p_welch", "lb_rir_p", "lb_rir_p_k4", "lb_rir_p_k5", "lb_rir_p_k6")),
              ER = list(d = c("lb_d_er_raw", "lb_d_er_rar", "lb_d_er_k4", "lb_d_er_k5", "lb_d_er_k6"),
                        p = c("lb_er_p_welch", "lb_rer_p", "lb_rer_p_k4", "lb_rer_p_k5", "lb_rer_p_k6")))
for (ix in c("IR", "ER")) for (j in 1:5) {
  cc <- tbl_lb[[ix]][j]; dn <- nm_lb[[ix]]$d[j]; pn <- nm_lb[[ix]]$p[j]
  tv[[length(tv) + 1L]] <- list(paste0(dn, " (tbl-liangbua)"), "f2", av[[dn]], lbv(cc, "d"))
  tv[[length(tv) + 1L]] <- list(paste0(dn, "_lo (tbl-liangbua, formal seed)"), "f2", av[[paste0(dn, "_lo")]], lbv(cc, "lo"))
  tv[[length(tv) + 1L]] <- list(paste0(dn, "_hi (tbl-liangbua, formal seed)"), "f2", av[[paste0(dn, "_hi")]], lbv(cc, "hi"))
  tv[[length(tv) + 1L]] <- list(paste0(dn, "_lo (tbl-liangbua, seed 2226)"), "f2", av[[paste0(dn, "_lo")]], lbv(cc, "lo", "2226"))
  tv[[length(tv) + 1L]] <- list(paste0(dn, "_hi (tbl-liangbua, seed 2226)"), "f2", av[[paste0(dn, "_hi")]], lbv(cc, "hi", "2226"))
  tv[[length(tv) + 1L]] <- list(paste0(pn, " (tbl-liangbua)"), "fp", av[[pn]], lbv(cc, "p"))
}
# tbl-s5-exp cells
for (ty in s5$type) for (cc in c("cores", "SPI", "ER", "IR", "any"))
  tv[[length(tv) + 1L]] <- list(sprintf("tbl-s5-exp %s %s", ty, cc), "int",
                                s5[[paste0(cc, "_project")]][s5$type == ty], s5[[paste0(cc, "_package")]][s5$type == ty])
d5 <- do.call(rbind, lapply(tv, function(x) {
  stopifnot(length(x[[3]]) == 1L, length(x[[4]]) == 1L)
  data.frame(variable = x[[1]], format = x[[2]], project_value = x[[3]], package_value = x[[4]],
             diff = x[[4]] - x[[3]], project_text = fmt(x[[3]], x[[2]]), package_text = fmt(x[[4]], x[[2]]),
             stringsAsFactors = FALSE)
}))
d5$text_changes <- d5$project_text != d5$package_text
save_out(d5, "5_text_values.csv")
print(d5[d5$text_changes, c("variable", "project_text", "package_text")], row.names = FALSE)


# ---- 3. summary and classification ------------------------------------------------------
# items whose decision depends on the rounded text values of section 5
.txt_chg <- function(pattern) any(d5$text_changes[grepl(pattern, d5$variable)])
SUMMARY <- lapply(SUMMARY, function(r) {
  if (r$item == "compare_indices LB: SMD 95% CI, package default seed 2226" && .txt_chg("seed 2226")) {
    r$decision_change <- TRUE
    r$note <- sprintf("%d of %d tbl-liangbua CI cells change at 2 dp; cause: seed only (identical with SEED_LB + 20)",
                      sum(d5$text_changes[grepl("seed 2226", d5$variable)]), sum(grepl("seed 2226", d5$variable)))
  }
  if (grepl("^compare_groups pairwise", r$item) && .txt_chg("^pm_"))
    r$decision_change <- TRUE
  r
})
sm <- do.call(rbind, SUMMARY)
sm$class <- ifelse(!is.na(sm$max_abs_diff) & sm$max_abs_diff < TOL & !sm$decision_change, "consistent",
            ifelse(sm$mc_possible & !sm$decision_change, "Monte Carlo difference", "substantive difference"))
save_out(sm, "3_summary.csv")
notes <- if (length(PKG_NOTES)) do.call(rbind, PKG_NOTES) else
  data.frame(call = character(0), kind = character(0), text = character(0))
save_out(notes, "package_messages.csv")
cat("\n=== summary ===\n")
print(sm[, c("section", "item", "n_compared", "max_abs_diff", "class")], row.names = FALSE, digits = 3, right = FALSE)

# ---- the reproduction table of supplementary_1.qmd S7.1 (tbl-repro) ------------------------
# One row per table row; paper/_analysis.R builds the text of the table from it.
# Rows 1-3 and 5-7 summarise the comparisons above (row 7 with the bootstrap
# seed of the formal analysis; row 6 pairwise p with the formal per-pair seeds).
# Row 4 (CPI and PRA) is 2.3 (a): the scars of the workbook with
# data/raw/outlines.csv, per scar and per core.
.and <- function(x) if (length(x) < 2L) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
.grp_lab <- c("EXP (58)" = "experimental", "SDG (49)" = "Sandinggai", "IM" = "idealised", "LB" = "Liang Bua")
.cores_of <- function(ids, grp) {
  k <- vapply(names(.grp_lab), function(g) length(unique(ids[grp == g])), 0L)
  k <- k[k > 0]
  .and(paste(k, .grp_lab[names(k)]))
}
.sig <- function(ids, grp) paste(sort(unique(paste(grp, ids))), collapse = "|")
.r1 <- d21[d21$reading == "raw" & d21$group %in% names(.grp_lab), ]
.r2 <- d21[d21$reading == "rarefied m = 3" & d21$group %in% names(.grp_lab), ]
.r2f <- d21_full[d21_full$group %in% names(.grp_lab), ]
.r2_ids <- c(.r2$ID, d21_k$ID); .r2_grp <- c(.r2$group, rep("LB", nrow(d21_k)))
.v3 <- d22[d22$in_exp58 | d22$assemblage %in% c("SDG", "IM"), ]
.v3_grp <- c(EXP = "EXP (58)", SDG = "SDG (49)", IM = "IM")[.v3$assemblage]
.ri3 <- ri[ri$in_use, ]
.r4 <- data.frame(
  n_exp = sum(d23_core$assemblage == "EXP"), n_sdg = sum(d23_core$assemblage == "SDG"),
  n_scars = nrow(d23_scar),
  max_abs_diff = maxabs(c(d23_scar$CPI_diff, d23_scar$PRA_diff,
                          unlist(d23_core[, paste0(c("CPI_mean", "CPI_GMD", "PRA_mean", "PRA_GMD", "n_cpi"),
                                                   "_diff")]))))
.d24_grp <- c("EXP (58)" = "EXP (58)", "LB (21)" = "LB")[d24$sample]
.text1 <- .cores_of(.r1$ID, .r1$group)
.text2 <- if (.sig(.r2_ids, .r2_grp) == .sig(.r1$ID, .r1$group)) "as above" else .cores_of(.r2_ids, .r2_grp)
.text3 <- if (.sig(.v3$specimen, .v3_grp) == .sig(.r2_ids, .r2_grp)) "as above" else .cores_of(.v3$specimen, .v3_grp)
si_repro <- data.frame(
  row = 1:7,
  n_cores_text = c(
    .text1, .text2, .text3,
    sprintf("%s peripherally exploited cores (%d scars)",
            .and(c(paste(.r4$n_exp, "experimental"), paste(.r4$n_sdg, "Sandinggai"))), .r4$n_scars),
    .cores_of(d24$ID, .d24_grp),
    .and(c(paste(length(typ), "experimental"), paste(nrow(pk_sd_lb), "Liang Bua"))),
    sprintf("%d Liang Bua and %d experimental peripherally exploited cores", nrow(lb_dat), nrow(ang_dat))),
  max_abs_diff = c(
    maxabs(.r1$diff),
    maxabs(c(.r2$diff, .r2f$diff_full, d21_k$diff, d21_k$diff_full)),
    maxabs(c(.ri3$diff_lower, .ri3$diff_upper, .v3$diff_lower, .v3$diff_upper)),
    .r4$max_abs_diff,
    maxabs(d24$diff),
    maxabs(c(d25_ov$stat_diff, d25_pw$stat_diff, d25_pw$stat_diff_pairseed, d25_ov$p_diff)),
    maxabs(c(d25_ci$diff_p, d25_ci$diff_smd, d25_ci$mean1_package - d25_ci$mean1_project,
             d25_ci$mean2_package - d25_ci$mean2_project, d25_ci$diff_ci_formal_seed, d25_ang$diff_p,
             d25_ang$mean_lev_package - d25_ang$mean_lev_project,
             d25_ang$mean_disc_package - d25_ang$mean_disc_project))),
  p_pair_max_diff = c(rep(NA_real_, 5),
                      maxabs(c(d25_pw$p_package_pairseed - d25_pw$p_project,
                               d25_pw$p_holm_package_pairseed - d25_pw$p_holm_project)), NA_real_),
  n_sig_project = c(rep(NA_integer_, 5), sum(d25_pw$sig_project), NA_integer_),
  n_sig_package = c(rep(NA_integer_, 5), sum(d25_pw$sig_package_pairseed), NA_integer_),
  n_calls_changed = c(NA_integer_, NA_integer_, sum(.v3$verdict_changed), rep(NA_integer_, 4)),
  stringsAsFactors = FALSE)
stopifnot(!anyNA(si_repro$max_abs_diff), !anyNA(si_repro$n_cores_text))
save_out(si_repro, "si_repro_table.csv")
print(si_repro, row.names = FALSE, digits = 3, right = FALSE)
