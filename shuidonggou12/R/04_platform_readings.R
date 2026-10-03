# shuidonggou12/R/04_platform_readings.R
# -----------------------------------------------------------------------------
# The scar-to-core readings of the framework, with the platform in place of the
# outline (00: platform_frame(); cores whose frame is usable).
#
# PRA, SIGNED: the plunge of a scar on the platform plane, asin(v_hat . n_hat),
#   n_hat pointing away from the core body; + = struck upwards (towards the
#   platform: the keel / basal edge), - = struck downwards from the platform.
#   This is Cao et al.'s plunge angle (Fig. 3C, 6A). PRA of the main project is
#   its absolute value.
#     body scars       per core: share struck upwards, median plunge of the
#                      downward and of the upward scars
#     microblade scars per core: median |plunge| of the microblades of the
#                      platform = the angle between the microblades and the
#                      platform (90 = perpendicular)
#
# CPI on the platform: per platform scar, the angle between its removal
#   direction and the radius from the platform centre to its start, both in
#   the platform plane; 180 = struck from the edge towards the centre, 90 =
#   along the edge (the formula of R/utils/geometry.R ring_angles()).
#   Per core: median, share > 135 deg.
#
# AIM ON THE PLATFORM (a reading the microblade core makes possible): per
#   platform scar, the angle between its in-plane direction and the direction
#   from the working face to the back of the platform. The working face is
#   where the microblades of the platform start: front = in-plane direction
#   from the platform centre to the mean start of those microblades.
#   0 = struck from the working face towards the back, 90 = from a side,
#   180 = from the back towards the face. Zones: face < 45, side 45-135,
#   back > 135; random in-plane directions put 25 / 50 / 25% in them. The start
#   point of each platform scar along the front axis (-1 back edge, +1 face
#   edge) checks the convention that the first landmark is the point of
#   percussion: a scar struck from the face must start at the face.
#
# MICROBLADE REGULARITY (Cao et al.: "lower uniformity across the microblade
#   products, as reflected by the less controlled microblade scars on chert
#   cores"): per core, the median angle of the microblade scars to their common
#   axis (unsigned, deg), and the coefficient of variation of their lengths.
#   The rarefied ER of the microblade scars is in 03.
#
# POOLED SCARS AGAINST CORES. Fig. 6A pools every scar of a material. Scars of
#   one core are not independent, so a scar-level test reads between-core
#   differences as material differences. Calibrated here by permuting the
#   material labels over cores (scars travel with their core; N_PERM, seed
#   SEED_S12 + 40): the share of permutations in which the scar-level test
#   gives p < 0.05 (or < 0.01, the paper's alpha) is its false-positive rate on
#   these data, and the share of permuted statistics at least as large as the
#   observed one is the valid p of the pooled statistic.
#
# Output: shuidonggou12/results/sdg12_platform_scars.csv   one row per scar
#         shuidonggou12/results/sdg12_platform_cores.csv   one row per core
#         shuidonggou12/results/sdg12_platform_tests.csv   dolomite vs chert
#         shuidonggou12/results/sdg12_pooled_calibration.csv
#         shuidonggou12/results/sdg12_aim_zones.csv
# -----------------------------------------------------------------------------

source(here::here("shuidonggou12", "R", "00_common.R"))

scars <- read_s12_scars()
cores <- read_s12_cores() %>% filter(has_vectors)

proj_unit <- function(M, n) {
  P <- M - outer(as.vector(M %*% n), n)
  P / sqrt(rowSums(P^2))
}

srows <- list(); crows <- list()
for (cc in cores$core) {
  g  <- scars[scars$core == cc, ]
  fr <- platform_frame(g)
  mat <- cores$material[cores$core == cc]
  cr <- tibble::tibble(core = cc, material = mat, frame = !is.null(fr) && fr$usable)
  if (!cr$frame) { crows[[length(crows) + 1L]] <- cr; next }
  n <- fr$normal; ctr <- fr$centre
  # body scars
  b <- g[g$class == "b", , drop = FALSE]
  if (nrow(b)) {
    a <- signed_plunge(unit_dirs(b), n)
    srows[[length(srows) + 1L]] <- tibble::tibble(core = cc, material = mat, class = "body",
                                                  scar = b$scar, plunge = a)
    cr$n_body <- nrow(b); cr$share_up <- mean(a > 0); cr$n_up <- sum(a > 0)
    cr$plunge_down_median <- if (any(a < 0)) stats::median(a[a < 0]) else NA_real_
    cr$plunge_up_median <- if (any(a > 0)) stats::median(a[a > 0]) else NA_real_
  }
  # microblades of this platform
  f <- g[g$class == "f", , drop = FALSE]
  if (nrow(f)) {
    a  <- signed_plunge(unit_dirs(f), n)
    ff <- f[a < 0, , drop = FALSE]; af <- a[a < 0]
    cr$n_microblade_platform <- nrow(ff)
    if (nrow(ff)) {
      cr$microblade_angle_median <- stats::median(abs(af))
      Uf <- unit_dirs(ff)
      if (nrow(ff) >= 2L) {
        ax <- eigen(crossprod(Uf), symmetric = TRUE)$vectors[, 1]
        cr$microblade_axis_dev_median <- stats::median(deg(acos(pmin(1, abs(as.vector(Uf %*% ax))))))
        cr$microblade_length_cv <- stats::sd(ff$L) / mean(ff$L)
      }
      srows[[length(srows) + 1L]] <- tibble::tibble(core = cc, material = mat, class = "microblade",
                                                    scar = ff$scar, plunge = af)
    }
  } else cr$n_microblade_platform <- 0L
  # platform scars: CPI and aim
  p <- g[g$class == "p", , drop = FALSE]
  if (nrow(p) && isTRUE(cr$n_microblade_platform > 0)) {
    front <- colMeans(pts_start(ff)) - ctr
    front <- front - sum(front * n) * n; front <- front / sqrt(sum(front^2))
    vp  <- proj_unit(unit_dirs(p), n)
    aim <- deg(acos(pmin(1, pmax(-1, as.vector(vp %*% (-front))))))
    ra  <- ring_angles(pts_start(p), unit_dirs(p), ctr, n)
    Q   <- rbind(pts_start(p), pts_end(p))
    half <- max(abs(sweep(Q, 2, ctr) %*% front))
    pos <- as.vector(sweep(pts_start(p), 2, ctr) %*% front) / half
    zone <- cut(aim, c(-1, 45, 135, 181), labels = c("face", "side", "back"))
    srows[[length(srows) + 1L]] <- tibble::tibble(core = cc, material = mat, class = "platform",
                                                  scar = p$scar, aim = aim, zone = as.character(zone),
                                                  start_pos = pos, cpi = ra$cpi, pra = ra$pra, L = p$L)
    cr$n_platform <- nrow(p)
    cr$aim_median <- stats::median(aim)
    cr$share_face <- mean(zone == "face"); cr$share_side <- mean(zone == "side")
    cr$share_back <- mean(zone == "back")
    cr$cpi_median <- stats::median(ra$cpi, na.rm = TRUE)
    cr$cpi_share_gt135 <- mean(ra$cpi > 135, na.rm = TRUE)
    cr$platform_pra_median <- stats::median(ra$pra)
    # dominant aim: direction of the mean in-plane platform scar direction
    mv <- colMeans(vp)
    cr$aim_resultant <- sqrt(sum(mv^2))
    cr$aim_of_mean <- deg(acos(pmin(1, pmax(-1, sum(mv / sqrt(sum(mv^2)) * (-front))))))
  }
  crows[[length(crows) + 1L]] <- cr
}
sc <- dplyr::bind_rows(srows)
cr <- dplyr::bind_rows(crows)

# --- dolomite against chert, one value per core ----------------------------------------------
VARS <- c(share_up = "body scars: share struck upwards",
          plunge_down_median = "body scars: median plunge of the downward scars",
          plunge_up_median = "body scars: median plunge of the upward scars",
          microblade_angle_median = "microblades: angle to the platform",
          microblade_axis_dev_median = "microblades: median angle to their common axis",
          microblade_length_cv = "microblades: CV of length",
          aim_median = "platform scars: median aim (0 = from the face)",
          share_face = "platform scars: share struck from the working face",
          share_side = "platform scars: share struck from a side",
          share_back = "platform scars: share struck from the back",
          cpi_median = "platform scars: median CPI on the platform",
          cpi_share_gt135 = "platform scars: share CPI > 135")
tests <- dplyr::bind_rows(lapply(names(VARS), function(v) welch_mat(cr, v, VARS[[v]])))

# --- pooled scars: the test of the figure, and its calibration -------------------------------
pooled_stats <- function(lab) {
  # lab: material per core (named by core); returns the scar-level statistics and their p
  out <- list()
  bs <- sc %>% filter(class == "body") %>% mutate(m = lab[core]) %>% filter(!is.na(m))
  tab <- table(bs$m, bs$plunge > 0)
  ch <- suppressWarnings(stats::chisq.test(tab, correct = FALSE))
  tt <- stats::t.test(plunge ~ m, bs)
  ps <- sc %>% filter(class == "platform") %>% mutate(m = lab[core]) %>% filter(!is.na(m))
  tz <- table(ps$m, ps$zone)
  cz <- suppressWarnings(stats::chisq.test(tz, correct = FALSE))
  ta <- stats::t.test(aim ~ m, ps)
  list(stat = c(body_up_chisq = unname(ch$statistic), body_plunge_t = abs(unname(tt$statistic)),
                platform_zone_chisq = unname(cz$statistic), platform_aim_t = abs(unname(ta$statistic))),
       p = c(body_up_chisq = ch$p.value, body_plunge_t = tt$p.value,
             platform_zone_chisq = cz$p.value, platform_aim_t = ta$p.value))
}
lab0 <- stats::setNames(cr$material, cr$core)
obs <- pooled_stats(lab0)
ok  <- !is.na(lab0)
set.seed(SEED_S12 + 40L)
perm <- lapply(seq_len(N_PERM), function(i) {
  l <- lab0; l[ok] <- sample(lab0[ok]); pooled_stats(l) })
P_perm <- do.call(rbind, lapply(perm, `[[`, "p"))
S_perm <- do.call(rbind, lapply(perm, `[[`, "stat"))
core_level <- c(body_up_chisq = "share_up", body_plunge_t = "share_up",
                platform_zone_chisq = "share_face", platform_aim_t = "aim_median")
calib <- tibble::tibble(
  test = c("body scars: up vs down by material, chi-square on pooled scars",
           "body scars: plunge by material, t test on pooled scars",
           "platform scars: face / side / back by material, chi-square on pooled scars",
           "platform scars: aim by material, t test on pooled scars"),
  key = names(obs$p),
  scars = c(sum(sc$class == "body" & !is.na(sc$material)), sum(sc$class == "body" & !is.na(sc$material)),
            sum(sc$class == "platform" & !is.na(sc$material)), sum(sc$class == "platform" & !is.na(sc$material))),
  p_scar_level = obs$p,
  false_positive_rate_05 = colMeans(P_perm < 0.05),
  false_positive_rate_01 = colMeans(P_perm < 0.01),
  p_core_permutation = (1 + colSums(sweep(S_perm, 2, obs$stat, ">="))) / (N_PERM + 1),
  core_level_variable = core_level[names(obs$p)],
  p_core_level_welch = tests$p_welch[match(core_level[names(obs$p)], tests$variable)])

# --- the aim zones and the start convention ----------------------------------------------------
zones <- sc %>% filter(class == "platform") %>%
  mutate(material = ifelse(is.na(material), "other", material)) %>%
  group_by(material, zone) %>%
  summarise(scars = dplyr::n(), start_pos_median = stats::median(start_pos),
            length_median = stats::median(L), .groups = "drop_last") %>%
  mutate(share = scars / sum(scars)) %>% ungroup()
zones <- dplyr::bind_rows(zones, sc %>% filter(class == "platform") %>% group_by(zone) %>%
  summarise(scars = dplyr::n(), start_pos_median = stats::median(start_pos),
            length_median = stats::median(L), .groups = "drop") %>%
  mutate(share = scars / sum(scars), material = "all", .before = 1))
cr <- cr %>% left_join(cores %>% select(core, opposed_microblades), by = "core")

s12_write(sc, "sdg12_platform_scars.csv")
s12_write(cr, "sdg12_platform_cores.csv")
s12_write(tests, "sdg12_platform_tests.csv")
s12_write(calib, "sdg12_pooled_calibration.csv")
s12_write(zones, "sdg12_aim_zones.csv")

cat("\n=== 04  readings on the platform ===\n")
cat(sprintf("  cores with a usable platform frame: %d (%d dolomite, %d chert)\n", sum(cr$frame),
            sum(cr$frame & cr$material %in% "dolomite"), sum(cr$frame & cr$material %in% "chert")))
print(as.data.frame(tests %>% transmute(reading, n_dolomite, n_chert, mean_dolomite, mean_chert,
                                        median_dolomite, median_chert, p_welch, p_perm)),
      row.names = FALSE, digits = 3)
cat("\n  pooled scars against cores:\n")
print(as.data.frame(calib %>% select(-key)), row.names = FALSE, digits = 3)
cat("\n  platform scars by aim zone (start_pos: -1 back edge, +1 face edge):\n")
print(as.data.frame(zones), row.names = FALSE, digits = 3)
