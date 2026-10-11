# palette.R -- the colours shared by every figure. Constants only; greys stay
# with each figure script.

# core types, in the order of TYPOLOGY_ORDER
PAL_TYPE   <- c(Unidirectional = "#20265B", Bidirectional = "#226A68",
                Levallois = "#8D2934", Discoid = "#B49A58", Multiplatform = "#7E9AB3")
PAL_GROUP  <- c(more = "#B49A58", fewer = "#226A68")   # two-group comparisons: more scars, fewer scars
COL_ACCENT <- "#D62728"                                 # the nominal 5% line
COL_DARK   <- "#333333"                                 # lines and marks without a category

# colour ramps of the bubbles of Figure 2b (interpolated in Lab)
# lo of GRR: 25% of the way from white to the green of PAL_TYPE,
# colorRampPalette(c("white", "#226A68"), space = "Lab")
RAMP_RSTAR  <- c(lo = "#C7D8D7", hi = "#226A68")        # GRR = 1 and GRR = 3
RAMP_CHANGE <- c(lo = "#FFFFFF", hi = "#B49A58")        # 0 and 180 deg