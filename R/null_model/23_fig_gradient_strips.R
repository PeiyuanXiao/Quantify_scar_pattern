# R/null_model/23_fig_gradient_strips.R
# -----------------------------------------------------------------------------
# The gradient strips -- what the scar pattern looks like, what the parameter
# reads, and whether it clears its baseline.
#
# One row per gradient: arrow thumbnails left to right, the parameter's value
# curve beneath them, connected. Two figures, so the thumbnails stay legible:
#   fig_gradient_strips_direction.png   polarity, angular dispersion, filling
#   fig_gradient_strips_position.png    start-point organisation, direction-
#                                       radial, plunge
#
# THE ARROWS ARE THE GENERATED VECTORS. Each thumbnail is one real draw: the
# first 40-scar realisation at that step, cut to a random 20 scars (n = 20, as in
# the curve and the response matrix). Nothing is tidied, idealised or chosen for
# looking typical; the draw's own parameter value and its own verdict are printed
# above it, and they will not always match the curve's median. That mismatch is
# the point of a baseline.
#
# ARROW LENGTH. Every arrow is the unit vector times one fixed display length --
# nothing is scaled by scar size or anything else. A view is a PROJECTION,
# though, so a scar that leaves the plane of the view draws shorter: in plan
# view a short arrow is a steep scar, in side view a short arrow is a scar
# running along the line of sight. Drawing every arrow at full length instead
# would hide exactly the out-of-plane component Iso and PRA measure, and would
# show the reader something other than what the parameter is given.
#
# VIEWS. Plan view looks down the junction-plane normal. The plunge row is a
# side view: a section through the core, looking along y, with the junction
# plane dashed. Viewpoint, scale and orientation are identical across every
# thumbnail of the same view.
#
# NODES. Not evenly spaced. At n = 20 the median curve is tested against the
# bound at every step, and the nodes bracket the place it stops clearing: the
# two ends, the last step that clears, the first that does not, and one more on
# the long side. The clearing node next to the threshold is marked. PRA has two
# thresholds (too flat, and too steep, both clear) and its nodes bracket both.
#
# Output: figures/gradients/fig_gradient_strips_direction.png
#         figures/gradients/fig_gradient_strips_position.png
#         results/gradients/strip_nodes.csv
# -----------------------------------------------------------------------------

source(here::here("R", "null_model", "gradient_plot_common.R"))

t0 <- proc.time()[["elapsed"]]

cur20 <- SIM$curves %>% filter(method == "subsample", n == N_MATRIX)
PLAN_L <- 0.30
SIDE_L <- 0.34
LIM    <- 1.40
DEG    <- "°"
circle <- tibble::tibble(t = seq(0, 2 * pi, length.out = 241), x = cos(t), y = sin(t))

node_text <- function(fam, x) switch(fam,
  polarity   = sprintf("%.0f%% flipped", 100 * x),
  dispersion = sprintf("in-plane spread ±%.0f%s", x, DEG),
  filling    = sprintf("out-of-plane spread ±%.0f%s", x, DEG),
  start_org  = sprintf("start arc ±%.0f%s", x, DEG),
  radial     = sprintf("%.0f%s to outward radial", x, DEG),
  plunge     = sprintf("plunge %.0f%s", x, DEG))

# ---- node choice ------------------------------------------------------------------

pick_nodes <- function(fam) {
  par <- GRADIENTS[[fam]]$target
  c1 <- cur20 %>% filter(family == fam, parameter == par) %>% arrange(step)
  S <- nrow(c1)
  b <- band_at(par, N_MATRIX)
  marks <- tibble::tibble(step = integer(), mark = character())

  if (par == "PRA") {
    lo <- c1$median < b$lower; hi <- c1$median > b$upper
    a1 <- if (any(lo)) max(which(lo)) else NA
    a2 <- if (any(hi)) min(which(hi)) else NA
    mid <- if (!is.na(a1) && !is.na(a2)) round((a1 + a2) / 2) else 11
    nodes <- c(1, a1, if (!is.na(a1)) a1 + 1 else NA, a2, S)
    if (!is.na(a1) && !is.na(a2) && a2 - a1 > 2) nodes[3] <- mid
    marks <- tibble::tibble(step = c(a1, a2),
                            mark = c("last to clear, too flat", "first to clear, too steep"))
  } else {
    cl <- clears_at(par, c1$median, N_MATRIX)
    tr <- which(diff(cl) != 0)
    if (!length(tr)) {
      nodes <- c(1, 6, 11, 16, S)
    } else {
      t1 <- tr[1]
      if (cl[t1]) {
        a <- t1; bb <- t1 + 1
        extra <- max(1, round((1 + a) / 2))
        marks <- tibble::tibble(step = a, mark = "last node to clear")
      } else {
        a <- t1 + 1; bb <- t1
        extra <- min(S, round((a + S) / 2))
        marks <- tibble::tibble(step = a, mark = "first node to clear")
      }
      nodes <- c(1, extra, a, bb, S)
    }
  }
  nodes <- sort(unique(stats::na.omit(nodes)))
  # keep five where the ends collapse onto the threshold
  if (length(nodes) < 5) {
    spare <- setdiff(round(seq(1, S, length.out = 9)), nodes)
    nodes <- sort(c(nodes, spare[seq_len(min(length(spare), 5 - length(nodes)))]))
  }
  marks <- marks[!is.na(marks$step), ]
  list(nodes = nodes, marks = marks, curve = c1, par = par)
}

# ---- thumbnails ---------------------------------------------------------------------

thumbnail <- function(fam, step, letter) {
  par <- GRADIENTS[[fam]]$target
  g <- gradient_realisation(fam, step, 1)
  set.seed(gradient_seed(fam, step, 1L, "thumbnail"))
  i <- sort(sample.int(GRADIENT_N, N_MATRIX))
  S <- g$S[i, , drop = FALSE]; V <- g$V[i, , drop = FALSE]
  val <- gradient_params(S, V)[[par]]
  ok <- clears_at(par, val, N_MATRIX)

  title <- sprintf("%s   %s\nthis draw: %s %s, %s", letter, node_text(fam, g$x),
                   par, sprintf(PAR_FMT[[par]], val),
                   if (ok) "clears" else "does not clear")

  if (GRADIENTS[[fam]]$kind == "plunge") {
    a <- tibble::tibble(x = S[, 1], y = S[, 3],
                        xend = S[, 1] + SIDE_L * V[, 1], yend = S[, 3] + SIDE_L * V[, 3])
    lens <- tibble::tibble(t = seq(0, 2 * pi, length.out = 241),
                           x = cos(t), y = -0.42 + 0.42 * sin(t))
    p <- ggplot() +
      geom_path(data = lens, aes(x, y), colour = COL_CORE, linewidth = 0.4) +
      annotate("segment", x = -1.25, xend = 1.25, y = 0, yend = 0,
               colour = COL_CORE, linetype = "22", linewidth = 0.4) +
      coord_equal(xlim = c(-LIM, LIM), ylim = c(-0.95, 0.35), expand = FALSE)
  } else {
    a <- tibble::tibble(x = S[, 1], y = S[, 2],
                        xend = S[, 1] + PLAN_L * V[, 1], yend = S[, 2] + PLAN_L * V[, 2])
    p <- ggplot() +
      geom_path(data = circle, aes(x, y), colour = COL_CORE, linewidth = 0.4) +
      coord_equal(xlim = c(-LIM, LIM), ylim = c(-LIM, LIM), expand = FALSE)
  }
  p <- p +
    geom_segment(data = a, aes(x, y, xend = xend, yend = yend),
                 colour = COL_ARROW, linewidth = 0.45, lineend = "round",
                 arrow = grid::arrow(length = grid::unit(0.055, "in"), type = "closed")) +
    geom_point(data = a, aes(x, y), colour = COL_START, size = 0.55) +
    labs(title = title) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 7.6, hjust = 0.5, lineheight = 1.05,
                                    colour = if (ok) COL_BOUND else "grey30",
                                    margin = margin(b = 2)),
          plot.margin = margin(2, 3, 2, 3))
  list(plot = p, value = val, clears = ok, x = g$x)
}

# ---- one strip ------------------------------------------------------------------------

strip <- function(fam) {
  pk <- pick_nodes(fam)
  par <- pk$par; c1 <- pk$curve
  K <- length(pk$nodes)
  letters_k <- LETTERS[seq_len(K)]
  th <- Map(function(s, l) thumbnail(fam, s, l), pk$nodes, letters_k)

  c1$xd <- disp_x(fam, c1$x)
  rng <- range(c1$xd)
  rev_ax <- reversed_axis(fam)
  lim <- PAR_LIMITS[[par]]
  top <- lim[2] + 0.16 * diff(lim)
  b <- band_at(par, N_MATRIX)

  nd <- c1[match(pk$nodes, c1$step), ] %>%
    mutate(letter = letters_k,
           slot = (seq_len(K) - 0.5) / K,
           x_slot = if (rev_ax) rng[2] - slot * diff(rng) else rng[1] + slot * diff(rng))
  mk <- nd[nd$step %in% pk$marks$step, ] %>%
    left_join(pk$marks, by = "step") %>%
    # below the point by default; above its letter when the point sits near the
    # floor of the panel, where a label underneath would be cut off
    mutate(vj = ifelse(median < lim[1] + 0.3 * diff(lim), -2.3, 1.9))
  bound_y <- if (SIGNAL[[par]] == "below") b$lower else b$upper
  # the bound label goes at the end of the panel where the curve is farthest
  # from the line, on the side of the line away from the curve (PRA: the right
  # end of the upper line, clear of the node marks near its left end)
  s_end <- range(c1$step)
  y_end <- c1$median[match(s_end, c1$step)]
  x_end <- c1$xd[match(s_end, c1$step)]
  i_end <- if (SIGNAL[[par]] == "either") 2L else which.max(abs(y_end - bound_y))
  lab_up <- y_end[i_end] < bound_y

  cp <- ggplot(c1, aes(xd, median)) +
    geom_segment(data = nd, aes(x = x_slot, xend = xd, y = top, yend = median),
                 colour = "grey72", linewidth = 0.35) +
    geom_ribbon(aes(ymin = q25, ymax = q75), fill = COL_RIBBON, alpha = 0.35) +
    geom_line(colour = COL_CURVE, linewidth = 0.8)
  if (SIGNAL[[par]] %in% c("above", "either"))
    cp <- cp + geom_hline(yintercept = b$upper, colour = COL_BOUND,
                          linetype = "22", linewidth = 0.55)
  if (SIGNAL[[par]] %in% c("below", "either"))
    cp <- cp + geom_hline(yintercept = b$lower, colour = COL_BOUND,
                          linetype = "22", linewidth = 0.55)
  cp <- cp +
    geom_point(data = nd, aes(xd, median), colour = COL_CURVE, size = 2) +
    geom_point(data = mk, aes(xd, median), shape = 21, size = 4.6, stroke = 1.1,
               colour = COL_BOUND, fill = NA) +
    # the first node sits on the y axis, so its letter is pushed inside the panel
    geom_text(data = nd, aes(xd, median, label = letter,
                             hjust = ifelse(step == s_end[1], -0.6, 0.5)),
              vjust = -1.1, size = 3, fontface = "bold", colour = COL_CURVE) +
    geom_label(data = mk, aes(xd, median, label = mark, vjust = vj), size = 2.6,
               colour = COL_BOUND, fill = "white", border.colour = NA) +
    annotate("label", x = x_end[i_end],
             y = bound_y + (if (lab_up) 1 else -1) * 0.02 * diff(lim),
             label = "bound for n = 20", hjust = if (i_end == 1L) 0 else 1,
             vjust = if (lab_up) 0 else 1, size = 2.6, colour = COL_BOUND,
             fill = "white", border.colour = NA,
             label.padding = grid::unit(0.08, "lines")) +
    scale_y_continuous(limits = c(lim[1], top), breaks = pretty(lim, 4),
                       expand = expansion(0)) +
    labs(x = GRADIENTS[[fam]]$axis_label, y = parse(text = PAR_LAB[[par]])) +
    theme_spharm(base_size = 9.5)
  cp <- if (rev_ax) cp + scale_x_reverse(limits = rev(rng), expand = expansion(0)) else
    cp + scale_x_continuous(limits = rng, expand = expansion(0))
  # nodes sit on the axis ends, so their letters must be allowed past the panel
  cp <- cp + coord_cartesian(clip = "off")

  view <- if (GRADIENTS[[fam]]$kind == "plunge") "side view, junction plane dashed" else
    "plan view; a short arrow is a steep scar"
  head <- ggplot() +
    annotate("text", x = 0, y = 0.5, hjust = 0, size = 3.7, fontface = "bold",
             label = sprintf("%s:  %s → %s", GRADIENTS[[fam]]$label,
                             GRADIENTS[[fam]]$from, GRADIENTS[[fam]]$to)) +
    annotate("text", x = 1, y = 0.5, hjust = 1, size = 3, colour = "grey35",
             label = sprintf("reads %s  |  %d scars per thumbnail  |  %s",
                             par, N_MATRIX, view)) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1)) +
    theme_void()

  design <- paste0(strrep("Z", K), "\n",
                   paste(LETTERS[seq_len(K)], collapse = ""), "\n",
                   strrep("Y", K))
  plots <- c(list(Z = head), stats::setNames(lapply(th, `[[`, "plot"), LETTERS[seq_len(K)]),
             list(Y = cp))

  nodes_out <- tibble::tibble(gradient = fam, target = par, letter = letters_k,
                              step = pk$nodes, x = nd$x, median_n20 = nd$median,
                              thumbnail_value = vapply(th, `[[`, numeric(1), "value"),
                              thumbnail_clears = vapply(th, `[[`, logical(1), "clears"),
                              median_clears = vapply(nd$median, function(v)
                                clears_at(par, v, N_MATRIX), logical(1)),
                              mark = pk$marks$mark[match(pk$nodes, pk$marks$step)])
  list(plot = wrap_plots(plots, design = design, heights = c(0.16, 1.55, 1)),
       nodes = nodes_out)
}

make_fig <- function(fams, file) {
  s <- lapply(fams, strip)
  fig <- wrap_plots(lapply(s, `[[`, "plot"), ncol = 1)
  quiet(save_figure(fig, file, "gradients", width = 12.6, height = 3.55 * length(fams)))
  dplyr::bind_rows(lapply(s, `[[`, "nodes"))
}

nodes <- dplyr::bind_rows(
  make_fig(c("polarity", "dispersion", "filling"), "fig_gradient_strips_direction.png"),
  make_fig(c("start_org", "radial", "plunge"), "fig_gradient_strips_position.png"))
readr::write_csv(nodes, GRAD_DIR("strip_nodes.csv"))

cat(sprintf("  23 runtime: %.1f s\n", proc.time()[["elapsed"]] - t0))
