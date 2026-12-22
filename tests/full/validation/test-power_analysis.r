# (Validation tier. The build tier's tests/full/build/test-power_analysis.r has the rest.)

# permanova_power(), alpha_power() and composition_power().
#
# References (data-raw/expected/power_analysis.r and .py, folded into
# expected/power_analysis.rds):
#   * micropower 0.4 (GPL-2, output only): calcOmega2() of the pilot, and
#     bootPower() power at three sizes (in distribution);
#   * vegan::adonis2() on three single draws, with the same permutations: F,
#     R^2 and p exactly;
#   * scikit-bio 0.7.4's subsample_power() with PERMANOVA, Welch's t-test
#     and Kruskal-Wallis (in distribution);
#   * Evident 0.4.0's effect sizes and power, and statsmodels' solve_power();
#   * HMP 2.0.1: DM.MoM(), Xmcupo.sevsample(), Xmcupo.effectsize(),
#     Xmcupo.statistics.Hnull.Ha() on a given table, and MC.Xmcupo.statistics()
#     power (in distribution).
# Base R's power.t.test(), power.anova.test() and prop.test() are called
# here.

E <- readRDS(file.path('..', 'expected', 'power_analysis.rds'))

n   <- length(E$groups)
dm  <- structure(E$dm, Size = n, class = 'dist', Diag = FALSE, Upper = FALSE)
grp <- E$groups


#--------------------------------------------------
# The null, and a strong effect.
#--------------------------------------------------
# The null: power from one pilot depends on how its groups happen to
# differ, so average over 30 random groupings of an iid pilot. With 99
# permutations and 5 vs 5 subjects (126 distinct splits), p < 0.05 when at
# most 3 permutations reach F: expected mean(pbinom(3, 99, (1:126) / 126)).
set.seed(831)


#--------------------------------------------------
# The same for any cpus.
#--------------------------------------------------

r1 <- permanova_power(dm, grp, n_draws = 120, permutations = 49, replace = TRUE, cpus = 1)
expect_identical(permanova_power(dm, grp, n_draws = 120, permutations = 49, replace = TRUE, cpus = 4), r1)
