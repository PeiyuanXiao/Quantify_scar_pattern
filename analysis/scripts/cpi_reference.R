# cpi_reference.R -- a random reference for mean CPI, core by core, and the
# concentration of scar starting points around the outline.
#
# 1. Random inward reference for mean CPI. CPI has no fixed random value: a
#    scar that starts on the rim can only travel into the core, so the set of
#    possible directions depends on where its start sits on the outline. The
#    reference keeps every scar's observed starting point and redraws its
#    plan-view direction uniformly from the directions that enter the core,
#    i.e. those for which the point a step of INWARD_STEP x (mean outline
#    radius) away lies inside the outline projected onto its fitted plane.
#    The directions are read on a grid of N_DIR angles. A start whose grid has
#    no entering direction (none in the present sample) is drawn from the full
#    circle and counted in n_open. Mean CPI is recomputed over the core's scars
#    N_PERM times; the 2.5 % and 97.5 % quantiles give the reference interval,
#    and p_upper = (1 + #{null >= observed}) / (N_PERM + 1). The step is varied
#    over INWARD_STEP_SENS as a check. Starts that lie inboard of the rim
#    admit directions that point away from the centre (share_entering > 0.5);
#    because such starts are often rim starts displaced inward when the true
#    initiation point is covered (see R/outlines.R), a stricter variant also
#    restricts every scar to centre-facing directions (CPI >= 90 deg):
#    ref_*_cf and beyond_cf.
#
# 2. Start-point concentration. The azimuth of each starting point around the
#    outline centroid, in the plane of the outline, is summarised by the mean of
#    cos(azimuth_i - azimuth_j) over all distinct pairs of scars. This is the
#    U-statistic of the squared mean resultant length of the azimuths, so its
#    expectation does not depend on scar count: about 0 for starts spread evenly
#    round the whole outline, 0.41 for starts spread evenly over one half, and
#    1 for starts at one point. It is compared with rarefied SPI (computed here
#    on the same scars) by Spearman's rank correlation.
#
# Samples: the 26 EXP peripheral cores (Discoid and Levallois) and the 13
# Sandinggai cores classified as centripetal, read in the frames of scar_angles.R.
# ("SDG peripheral" and "SDG centripetal" hold the same 13 cores since 2026-12-04.)
#
# Input : data/raw/Scar_orientation_data.xlsx, data/raw/outlines.csv,
#         data/raw/SDG_core_metric.xlsx; results/scar_angles/cpi_per_scar.csv,
#         sdg_cpi_pra_per_scar.csv (to check the CPI recomputed here)
# Output: results/cpi_reference/cpi_reference.csv (one row per core),
#         cpi_reference_summary.csv (counts and correlations by sample)
# Seed  : PROJECT_SEED + 2200000 + position of the core in the table

source("analysis/scripts/setup.R")
OUT <- "cpi_reference"

SEED_CR          <- PROJECT_SEED + 2200000L
INWARD_STEP      <- 0.10                 # fraction of the mean outline radius
INWARD_STEP_SENS <- c(0.05, 0.25)
N_DIR            <- 720L                 # direction grid, 0.5 deg

raw   <- read_scar_orientation()
specs <- specimen_vectors(raw)

# ---- the sample, as in scar_angles.R ------------------------------------------
cpi_exp <- readr::read_csv(here::here("results", "scar_angles", "cpi_per_scar.csv"),
                           show_col_types = FALSE) %>% filter(block == "EXP")
cpi_sdg <- filter_sdg(readr::read_csv(here::here("results", "scar_angles",
                                                 "sdg_cpi_pra_per_scar.csv"),
                                      show_col_types = FALSE))
sdg_types <- sdg_sample()
cores <- bind_rows(
  cpi_exp %>% distinct(ID, class = as.character(cls)) %>% mutate(assemblage = "EXP"),
  cpi_sdg %>% distinct(ID) %>%
    mutate(class = sdg_types$core_type[match(ID, sdg_types$ID)], assemblage = "SDG")
) %>% select(assemblage, ID, class)
stopifnot(sum(cores$assemblage == "EXP") == 26L, sum(cores$assemblage == "SDG") == 13L)
obs_cpi <- bind_rows(cpi_exp %>% select(ID, scar, CPI), cpi_sdg %>% select(ID, scar, CPI))

# ---- geometry in the plane of the outline -------------------------------------
# even-odd rule; poly is a K x 2 matrix, the first point not repeated
inside_polygon <- function(x, y, poly) {
  px <- poly[, 1]; py <- poly[, 2]
  qx <- c(px[-1], px[1]); qy <- c(py[-1], py[1])
  vapply(seq_along(x), function(i) {
    cross <- (py > y[i]) != (qy > y[i])
    xint <- px + (y[i] - py) / (qy - py) * (qx - px)
    sum(cross & x[i] < xint) %% 2L == 1L
  }, logical(1))
}

plan_frame <- function(id) {
  ob <- outline_basis(id, 64L)
  B  <- ob$plane$basis
  to_uv <- function(M) sweep(M, 2, ob$centroid_area) %*% t(B[1:2, , drop = FALSE])
  loop <- to_uv(ob$loop[-nrow(ob$loop), , drop = FALSE])
  list(ob = ob, to_uv = to_uv, poly = loop,
       radius = mean(sqrt(rowSums(to_uv(ob$landmarks)^2))))
}

theta <- seq(0, 2 * pi, length.out = N_DIR + 1L)[seq_len(N_DIR)]
U <- cbind(cos(theta), sin(theta))

# for every scar of a core: CPI of each grid direction, and which directions enter
direction_sets <- function(fr, s_uv, step) {
  az <- atan2(s_uv[, 2], s_uv[, 1])
  lapply(seq_len(nrow(s_uv)), function(j) {
    cpi_grid <- acos(pmin(pmax(cos(theta - az[j]), -1), 1)) * 180 / pi
    tip <- sweep(step * fr$radius * U, 2, -s_uv[j, ])
    enter <- inside_polygon(tip[, 1], tip[, 2], fr$poly)
    open <- !any(enter)
    cf <- enter & cpi_grid >= 90
    list(cpi = if (open) cpi_grid else cpi_grid[enter], open = open,
         cpi_cf = if (any(cf)) cpi_grid[cf] else cpi_grid[cpi_grid >= 90],
         share = mean(enter))
  })
}

null_means <- function(sets, n_rep, what = "cpi") {
  draws <- vapply(sets, function(s) s[[what]][sample.int(length(s[[what]]), n_rep, TRUE)],
                  numeric(n_rep))
  if (is.null(dim(draws))) draws <- matrix(draws, nrow = n_rep)
  rowMeans(draws)
}

pair_cos_mean <- function(az) {
  n <- length(az)
  if (n < 2L) return(NA_real_)
  (sum(cos(az))^2 + sum(sin(az))^2 - n) / (n * (n - 1))
}

rows <- lapply(seq_len(nrow(cores)), function(i) {
  id <- cores$ID[i]
  sp <- specs[[id]]
  fr <- plan_frame(id)
  a  <- ring_angles(sp$S, sp$v_hat, fr$ob$centroid_area, fr$ob$normal)
  o  <- obs_cpi[obs_cpi$ID == id, ]
  stopifnot(length(a$cpi) == nrow(o),
            isTRUE(all.equal(a$cpi, o$CPI[order(o$scar)], tolerance = 1e-8)))
  def  <- !is.na(a$cpi)
  s_uv <- fr$to_uv(sp$S[def, , drop = FALSE])
  obs  <- mean(a$cpi[def])

  set.seed(SEED_CR + i)
  sets <- direction_sets(fr, s_uv, INWARD_STEP)
  nm   <- null_means(sets, N_PERM)
  sens <- vapply(INWARD_STEP_SENS, function(st) {
    unname(quantile(null_means(direction_sets(fr, s_uv, st), N_PERM), 0.975))
  }, numeric(1))
  nm_cf <- null_means(sets, N_PERM, "cpi_cf")
  hi_cf <- unname(quantile(nm_cf, 0.975))

  az_all <- atan2(fr$to_uv(sp$S)[, 2], fr$to_uv(sp$S)[, 1])
  tibble::tibble(
    assemblage = cores$assemblage[i], ID = id, class = cores$class[i],
    n_cpi = sum(def), CPI_mean = obs,
    ref_mean = mean(nm),
    ref_lo = unname(quantile(nm, 0.025)), ref_hi = unname(quantile(nm, 0.975)),
    p_upper = (1 + sum(nm >= obs)) / (N_PERM + 1),
    beyond = obs > unname(quantile(nm, 0.975)),
    ref_hi_step05 = sens[1], ref_hi_step25 = sens[2],
    beyond_step05 = obs > sens[1], beyond_step25 = obs > sens[2],
    ref_mean_cf = mean(nm_cf), ref_hi_cf = hi_cf, beyond_cf = obs > hi_cf,
    share_entering = mean(vapply(sets, `[[`, numeric(1), "share")),
    n_open = sum(vapply(sets, `[[`, logical(1), "open")),
    n_start = nrow(sp$S),
    start_conc = pair_cos_mean(az_all),
    rarefied_SPI = rarefied_indices(list(v_hat = sp$v_hat))$rarefied_SPI)
})
ref <- bind_rows(rows)

# the rarefied SPI here must be the one the paper reports for Sandinggai
sdg_rar <- readr::read_csv(here::here("results", "sandinggai_summary", "sdg_cores.csv"),
                           show_col_types = FALSE)
chk <- ref %>% filter(assemblage == "SDG") %>%
  left_join(sdg_rar %>% select(ID, rar_paper = rarefied_SPI), by = "ID")
stopifnot(isTRUE(all.equal(chk$rarefied_SPI, chk$rar_paper, tolerance = 1e-8)))
save_result(ref, "cpi_reference.csv", OUT)

# ---- summaries ---------------------------------------------------------------------
grp <- function(d, label) {
  ct <- suppressWarnings(cor.test(d$start_conc, d$rarefied_SPI, method = "spearman",
                                  exact = FALSE))
  tibble::tibble(sample = label, cores = nrow(d), beyond = sum(d$beyond),
                 beyond_step05 = sum(d$beyond_step05), beyond_step25 = sum(d$beyond_step25),
                 beyond_cf = sum(d$beyond_cf), above_ref = sum(d$CPI_mean > d$ref_mean),
                 above_ref_cf = sum(d$CPI_mean > d$ref_mean_cf),
                 n_cpi = sum(d$n_cpi),
                 ref_mean_min = min(d$ref_mean), ref_mean_max = max(d$ref_mean),
                 ref_hi_min = min(d$ref_hi), ref_hi_max = max(d$ref_hi),
                 n_open = sum(d$n_open),
                 start_conc_min = min(d$start_conc), start_conc_max = max(d$start_conc),
                 rho_conc_spi = unname(ct$estimate), p_conc_spi = ct$p.value,
                 inward_step = INWARD_STEP, step_lo = min(INWARD_STEP_SENS),
                 step_hi = max(INWARD_STEP_SENS), n_dir = N_DIR, n_rep = N_PERM)
}
summ <- bind_rows(
  grp(ref %>% filter(assemblage == "EXP", class == "Discoid"), "EXP Discoid"),
  grp(ref %>% filter(assemblage == "EXP", class == "Levallois"), "EXP Levallois"),
  grp(ref %>% filter(assemblage == "SDG"), "SDG peripheral"),
  grp(ref %>% filter(assemblage == "SDG", class != "Core_on_flake"), "SDG centripetal"))
save_result(summ, "cpi_reference_summary.csv", OUT)

print(summ, width = Inf)
