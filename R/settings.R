# settings.R -- the seed and the permutation count every random procedure
# shares.
#
# PROJECT_SEED is the one seed of the project. A unit that needs several
# independent streams adds a fixed offset to it, written beside each
# set.seed() call; the Liang Bua units draw from their own block. N_PERM is the
# number of permutations of every permutation test.

PROJECT_SEED <- 2226L
N_PERM       <- 9999L

SEED     <- PROJECT_SEED
SEED_LB  <- PROJECT_SEED + 500000L        # Liang Bua
