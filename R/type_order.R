# type_order.R -- the order of the experimental core types, the peripheral
# classes and the Levallois subtypes, and the factor helpers that apply it.

TYPOLOGY_ORDER <- c("Unidirectional", "Bidirectional",
                    "Levallois", "Discoid", "Multiplatform")

# CPI and PRA are defined only on the peripheral cores, where the Levallois
# subtypes are kept apart rather than merged.
CLASS_ORDER <- c("Discoid", "Levallois")

SUBTYPE_ORDER <- c("Discoid",
                   "Levallois preferential", "Levallois Nubian",
                   "Levallois convergent", "Levallois recurrent",
                   "Levallois laminar")

typology_factor <- function(x) factor(as.character(x), levels = TYPOLOGY_ORDER)
class_factor    <- function(x) factor(as.character(x), levels = CLASS_ORDER)
subtype_factor  <- function(x) factor(as.character(x), levels = SUBTYPE_ORDER)
