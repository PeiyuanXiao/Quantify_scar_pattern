# ideal_models.R -- the rarefied SPI, ER and IR of every ideal model (block IM),
# for the table of the idealised virtual cores in supplementary S4.3. The raw
# values, their verdicts and CPI / PRA come from fabric.R, verdicts.R and
# angle_summary.R; only the rarefied indices were not written by any unit.
# Same function and settings as every other rarefied value of the text:
# rarefied_indices(), m = 3, at most max_comb combinations.
#
# Input : data/raw/Scar_orientation_data.xlsx, data/derived/pose_repairs.csv;
#         results/fabric/fabric.csv (the scar counts, checked)
# Output: results/ideal_models/ideal_models_rarefied.csv
# Seed  : RAREFIED_SEED inside rarefied_indices() (the caller's stream is restored)

source("analysis/scripts/setup.R")
OUT <- "ideal_models"

specs <- specimen_vectors(read_scar_orientation())
ids <- names(specs)[block_of(names(specs)) == "IM"]
tab <- do.call(rbind, lapply(ids, function(i)
  cbind(data.frame(ID = i), rarefied_indices(list(v_hat = specs[[i]]$v_hat), m = 3L))))
fabric <- readr::read_csv(here::here("results", "fabric", "fabric.csv"), show_col_types = FALSE)
stopifnot(length(ids) > 0L, !anyNA(tab$rarefied_SPI),
          identical(as.integer(tab$n_scar), as.integer(fabric$n_used[match(tab$ID, fabric$ID)])))
save_result(tab, "ideal_models_rarefied.csv", OUT)
print(tab, digits = 3, row.names = FALSE)
