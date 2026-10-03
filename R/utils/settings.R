# R/utils/settings.R -- the two numbers every random procedure shares.
#
# PROJECT_SEED is the one seed of the project (set 2026-09-30). Every script
# that draws random numbers sets it, or a fixed offset of it where one stage
# needs several independent streams (one per scar count, one per simulation
# block); the offsets are written beside each set.seed() call. Each module adds
# its own block of offsets, so no two modules share a stream.
#
# N_PERM is the number of permutations of every permutation test.
#
# Two files stand alone and carry their own copy of the seed, because they are
# meant to be sourced outside this project: R/rarefied/rarefied_indices.R
# (RAREFIED_SEED) and R/null_model/gradient_generator.R (GRADIENT_SEED). Both
# are set to the same value.
#
# Blocks of offsets: R/null_model < 4000; R/rarefied 100000-400000 (01-03) and
# 700000 (04); liang_bua/ 500000; shuidonggou12/ 600000.

PROJECT_SEED <- 2226L
N_PERM       <- 9999L
