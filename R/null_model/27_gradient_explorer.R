# R/null_model/27_gradient_explorer.R
# -----------------------------------------------------------------------------
# gradient_explorer.html -- step through each synthetic gradient and watch the
# scars change.
#
# ONE SET OF RANDOM DRAWS, HELD FIXED ALONG THE GRADIENT. A set calls
# generate_gradient() at all 21 positions with the SAME seed, so the random
# numbers behind every scar are shared and only the gradient variable moves:
# polarity flips one more scar per step and keeps the ones already flipped, and
# every other family changes smoothly. Each frame is still an honest draw from
# its position's rule. It is NOT the realisation the simulation stored --
# 22_gradients_simulate.R seeds every position independently, which is right for
# the statistics and unreadable as an animation. The page says so.
#
# THE x = 0 NUDGE. runif(n, 0, 0) returns 0 without consuming the random stream,
# so at the first position of dispersion and filling every later draw would come
# off a shifted stream and the scars would jump ~90 deg against the second
# position. Positions at exactly 0 are generated at X_ZERO_GEN instead and shown
# as 0. Fixing this inside gradient_generator.R would change its md5 and force 22
# to resimulate; section 2 checks the result instead.
#
# R COMPUTES, THE PAGE DRAWS. Every number on the page -- the six parameters of
# the displayed scars, their reading against the baseline, the simulation curves
# -- comes from the project's own functions (generate_gradient(),
# gradient_params(), band_at()) and is embedded as JSON. The JavaScript formats
# and plots those numbers; it derives none.
#
# Scar counts: 20 (the default, as in the strips and the response matrix) and 40.
# The 20 are one fixed random subset of the 40, the same at every position, so
# the animation stays continuous at either count.
#
# Page source: R/null_model/explorer/template.html and explorer.js. plotly.js is
# inlined from the installed plotly R package, so the file works offline.
#
# Input : results/gradients/gradient_sim.rds       (via gradient_plot_common.R)
#         results/baseline/{baseline_table,cpi_pra_reference}.csv
# Output: results/gradients/gradient_explorer.html
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_plot_common.R"))

suppressPackageStartupMessages(library(jsonlite))

t0 <- proc.time()[["elapsed"]]

N_SETS      <- 10L           # random sets per gradient; the page opens on one at random
N_SHOW      <- c(20L, 40L)   # first is the default
X_ZERO_GEN  <- 1e-9
ARROW_LEN   <- c(plan = 0.30, side = 0.34)   # PLAN_L / SIDE_L of 23_fig_gradient_strips.R
SUBSET_SALT <- 500000L       # subset stream offset; family seeds sit 1e6 apart

EXPLORER_SRC <- function(...) here::here("R", "null_model", "explorer", ...)

# a stream of its own, clear of the four gradient_seed() streams (1e8 .. 4e8)
explorer_seed <- function(family, k)
  as.integer(GRADIENT_SEED + 5e8 + match(family, gradient_families()) * 1e6 + k)

step_text <- function(fam, x) switch(fam,
  polarity   = sprintf("%g%% of scars flipped to the opposite pole", 100 * x),
  dispersion = sprintf("in-plane spread ±%g°", x),
  filling    = sprintf("out-of-plane spread ±%g°", x),
  start_org  = sprintf("starts on an arc of ±%g°", x),
  radial     = sprintf("%g° between removal and outward radial", x),
  plunge     = sprintf("plunge %g° below the junction plane", x))

# three-way, as in 14_verdicts.R
reading_of <- function(par, value, n) {
  b <- band_at(par, n)
  if (is.na(value)) NA_character_
  else if (value > b$upper) "above"
  else if (value < b$lower) "below"
  else "within"
}

# ==============================================================================
# 1. The sets
# ==============================================================================

build_set <- function(fam, k) {
  seed <- explorer_seed(fam, k)
  set.seed(seed + SUBSET_SALT)
  sub <- sort(sample.int(GRADIENT_N, N_SHOW[1]))

  frames <- lapply(gradient_steps(fam), function(x) {
    g <- generate_gradient(fam, if (x == 0) X_ZERO_GEN else x, GRADIENT_N, seed = seed)
    by_n <- lapply(N_SHOW, function(n) {
      i <- if (n == GRADIENT_N) seq_len(GRADIENT_N) else sub
      p <- gradient_params(g$S[i, , drop = FALSE], g$V[i, , drop = FALSE])
      list(value   = as.list(signif(p, 6)),
           reading = as.list(vapply(names(p), function(q) reading_of(q, p[[q]], n),
                                    character(1))))
    })
    names(by_n) <- N_SHOW
    list(S = round(as.vector(t(g$S)), 3),   # row-major: x1 y1 z1 x2 ...
         V = round(as.vector(t(g$V)), 3),
         params = by_n,
         .S = g$S, .V = g$V)                # full precision, for the check; dropped below
  })
  list(seed = seed, subset = sub - 1L, frames = frames)
}

sets <- stats::setNames(lapply(FAMILY_ORDER, function(f)
  lapply(seq_len(N_SETS), function(k) build_set(f, k))), FAMILY_ORDER)

# ==============================================================================
# 2. Is every set continuous along its gradient?
# ==============================================================================
# The whole point of holding the seed is that consecutive frames differ only by
# the gradient step. Starts may move by at most one step's worth of arc, and the
# median scar may turn by little more than one step of the gradient itself
# (9 deg on direction-radial, the largest). A jump means the random stream was
# not shared -- the x = 0 case above, or a change to the generator.

JUMP_MAX_DEG <- 30

for (f in FAMILY_ORDER) for (k in seq_len(N_SETS)) {
  fr <- sets[[f]][[k]]$frames
  turn <- vapply(2:length(fr), function(i) {
    c1 <- pmin(1, pmax(-1, rowSums(fr[[i]]$.V * fr[[i - 1]]$.V)))
    stats::median(acos(c1)) * 180 / pi
  }, numeric(1))
  if (any(turn > JUMP_MAX_DEG)) {
    stop(sprintf("%s set %d jumps %.0f deg between positions %d and %d; the frames ",
                 f, k, max(turn), which.max(turn), which.max(turn) + 1L),
         "do not share their random draws", call. = FALSE)
  }
}

for (f in FAMILY_ORDER) for (k in seq_len(N_SETS)) {
  sets[[f]][[k]]$frames <- lapply(sets[[f]][[k]]$frames,
                                  function(fr) fr[c("S", "V", "params")])
}

# ==============================================================================
# 3. Curves, baseline, metadata
# ==============================================================================

cur <- SIM$curves %>% filter(method == "subsample", n %in% N_SHOW)

curves_for <- function(fam) {
  out <- lapply(N_SHOW, function(nn) {
    stats::setNames(lapply(PARAMS, function(p) {
      e <- cur %>% filter(family == fam, n == nn, parameter == p) %>% arrange(step)
      if (nrow(e) != length(gradient_steps(fam)))
        stop("gradient_sim.rds has ", nrow(e), " steps for ", fam, " / ", p,
             " at n = ", nn, "; rerun 22_gradients_simulate.R", call. = FALSE)
      list(median = signif(e$median, 5), q25 = signif(e$q25, 5), q75 = signif(e$q75, 5))
    }), PARAMS)
  })
  stats::setNames(out, N_SHOW)
}

baseline <- stats::setNames(lapply(N_SHOW, function(nn)
  stats::setNames(lapply(PARAMS, function(p) {
    b <- band_at(p, nn)
    list(lower = signif(b$lower, 5), upper = signif(b$upper, 5),
         median = signif(b$median, 5))
  }), PARAMS)), N_SHOW)

family_entry <- function(fam) {
  G  <- GRADIENTS[[fam]]
  xs <- gradient_steps(fam)
  list(id = fam, label = G$label, target = G$target, from = G$from, to = G$to,
       axis_label = G$axis_label,
       view = if (G$kind == "plunge") "side" else "plan",
       reversed = reversed_axis(fam),
       x = xs, x_display = G$display(xs),
       step_text = vapply(xs, function(x) step_text(fam, x), character(1)),
       curves = curves_for(fam),
       sets = sets[[fam]])
}

data <- list(
  meta = list(
    params = PARAMS,
    param_limits = PAR_LIMITS,
    organised_side = as.list(SIGNAL),
    n_options = N_SHOW, default_n = N_SHOW[1],
    n_sets = N_SETS, n_positions = length(gradient_steps(FAMILY_ORDER[1])),
    scars_per_model = GRADIENT_N, models_per_position = R_REAL,
    draws_per_n = D_DRAWS,
    arrow_len = as.list(ARROW_LEN),
    x_zero_gen = X_ZERO_GEN,
    generated = format(Sys.Date())),
  baseline = baseline,
  families = lapply(FAMILY_ORDER, family_entry))

# ==============================================================================
# 4. Assemble the page
# ==============================================================================

# Read as bytes, not lines. plotly.min.js holds a raw Ctrl-Z (the PNG signature
# "\r\n\x1a\n"), and a text-mode read on Windows silently drops the rest of that
# line -- the page then fails with a syntax error deep inside plotly.js.
read_utf8 <- function(p) {
  s <- rawToChar(readBin(p, "raw", file.size(p)))
  Encoding(s) <- "UTF-8"
  s
}

# splice by position, not by regex: plotly.js is full of backslashes and `$`
inject <- function(page, key, content) {
  pos <- regexpr(key, page, fixed = TRUE)
  if (pos < 0) stop("placeholder ", key, " not found in the template", call. = FALSE)
  paste0(substr(page, 1L, pos - 1L), content,
         substr(page, pos + attr(pos, "match.length"), nchar(page)))
}

json <- as.character(jsonlite::toJSON(data, auto_unbox = TRUE, digits = NA, na = "null"))
stopifnot(!grepl("</", json, fixed = TRUE))   # would close the <script> it sits in

plotly_js <- system.file("htmlwidgets", "lib", "plotlyjs", "plotly-latest.min.js",
                         package = "plotly")
if (!nzchar(plotly_js))
  stop("plotly.js not found: install the plotly R package, which ships it", call. = FALSE)

page <- read_utf8(EXPLORER_SRC("template.html"))
page <- inject(page, "@@DATA@@", json)
page <- inject(page, "@@EXPLORER_JS@@", read_utf8(EXPLORER_SRC("explorer.js")))
page <- inject(page, "@@PLOTLY_JS@@", read_utf8(plotly_js))   # last: largest

# written as bytes too, so nothing is re-encoded or given CRLF line endings
OUT <- GRAD_DIR("gradient_explorer.html")
writeBin(charToRaw(enc2utf8(page)), OUT)

# the inlined plotly.js must be the shipped file, byte for byte
local({
  got <- readBin(OUT, "raw", file.size(OUT))
  want <- readBin(plotly_js, "raw", file.size(plotly_js))
  hit <- grepRaw(want[1:200], got, fixed = TRUE)
  if (!length(hit) || !identical(got[hit:(hit + length(want) - 1L)], want))
    stop("plotly.js was altered while being inlined", call. = FALSE)
})

cat(sprintf("  wrote %s (%.1f MB)\n", fs_rel(OUT), file.size(OUT) / 2^20))
cat(sprintf("  27 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
