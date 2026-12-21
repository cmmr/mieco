#test_that("precision-recall curves and AUPRC", {

# Inputs and reference results, written by data-raw/expected/pr_curves.r
# (scikit-learn 1.9.1; PRROC 1.4, outputs only).
ref <- readRDS(file.path('expected', 'pr_curves.rds'))
pr_curve <- mieco:::rf_pr_curve
ap       <- mieco:::rf_ap

rel_ok <- function (a, b, tol = 1e-12) {
  a <- as.vector(a); b <- as.vector(b)
  length(a) == length(b) && identical(is.na(a), is.na(b)) &&
    all(abs(a - b)[!is.na(a)] <= tol * pmax(abs(a), abs(b), 1)[!is.na(a)])
}


# --- scikit-learn: precision_recall_curve() and average_precision_score() -----

# Ties (one point per distinct score), a lasso's continuous scores, a single
# positive, every score equal (AP = prevalence), perfect and reversed.
for (nm in names(ref$binary)) {
  b <- ref$binary[[nm]]
  r <- pr_curve(b$truth, b$score)
  expect_identical(r$precision, b$precision, info = nm)
  expect_identical(r$recall, b$recall, info = nm)
  expect_identical(r$threshold, b$threshold, info = nm)
  expect_true(rel_ok(ap(r$recall, r$precision), b$ap), info = nm)
}
expect_identical(length(ref$binary$bin$threshold), length(unique(ref$binary$bin$score)) + 1L)
expect_equal(ref$binary$equal$ap, mean(ref$binary$equal$truth))

# Three classes: each against the rest, the micro average, and the macro
# and micro APs.
t3 <- ref$three
p3 <- mieco:::rf_pr(match(t3$truth, t3$classes) - 1, t3$probabilities, t3$classes)
expect_identical(unique(p3$class), c(t3$classes, 'micro'))
for (cl in c(t3$classes, 'micro')) {
  expect_true(rel_ok(p3$precision[p3$class == cl], t3$curves[[cl]]$precision), info = cl)
  expect_true(rel_ok(p3$recall[p3$class == cl], t3$curves[[cl]]$recall), info = cl)
}
expect_true(rel_ok(attr(p3, 'ap')[names(t3$ap)], t3$ap))
expect_equal(attr(p3, 'prevalence'), c(c(A = 20, B = 15, C = 10) / 45, micro = 1 / 3))

# No positives: NA (scikit-learn gives 0, with a warning), and NA recall.
expect_identical(ref$none_ap, 0)
r0 <- pr_curve(c(0, 0, 0), c(0.1, 0.5, 0.2))
expect_identical(r0$recall, c(0, NA, NA, NA))
expect_identical(ap(r0$recall, r0$precision), NA_real_)
expect_identical(mieco:::cl_ap(c(0.1, 0.5, 0.2), c(0, 0, 0)), NA_real_)
# An empty set of predictions.
e0 <- mieco:::rf_pr(integer(0), matrix(0, 0, 2), c('a', 'b'))
expect_identical(nrow(e0), 0L)
expect_identical(attr(e0, 'ap'), c(a = NA_real_, b = NA_real_))

# PRROC integrates with interpolation: its areas are not the AP (the
# documented difference: about 0.02 either way here, far more with one
# positive).
gap <- vapply(ref$binary, function (b) b$prroc[['davis_goadrich']] - b$ap, 0)
expect_true(all(abs(gap[c('bin', 'link')]) > 0.015 & abs(gap[c('bin', 'link')]) < 0.03))
expect_true(gap[['single']] < -0.15)
expect_true(all(abs(gap[c('equal', 'perfect')]) < 1e-12))


# --- random_forest() -----------------------------------------------------------

rf_ref  <- readRDS(file.path('expected', 'random_forest.rds'))
q       <- rf_ref$q2_cls
fit <- mieco:::random_forest_details(rf_ref$three$x, rf_ref$three$y, norm = 'none',
                                     n_trees = 20, folds = q$folds, numpy_random_state = 5,
                                     cpus = 2)
# q2's cross-validated probabilities are the fixture's: the curves and APs
# are scikit-learn's.
expect_true(rel_ok(as.matrix(fit$predictions[, paste0('prob_', t3$classes)]), t3$probabilities))
expect_identical(names(fit)[5:6], c('roc', 'pr'))
for (cl in c(t3$classes, 'micro'))
  expect_true(rel_ok(fit$pr$recall[fit$pr$class == cl], t3$curves[[cl]]$recall), info = cl)
expect_true(rel_ok(fit$performance[c('auprc_macro', 'auprc_micro')], t3$ap[c('macro', 'micro')]))
expect_identical(names(fit$pr), c('class', 'recall', 'precision', 'threshold'))
expect_identical(attr(fit$pr, 'prevalence'), attr(p3, 'prevalence'))
expect_identical(attr(fit$pr, 'ap'), NULL)
expect_identical(attr(fit, '.mieco')$plots, c('bar', 'roc', 'pr', 'heatmap'))
expect_true(any(grepl('AUPRC: macro 0.967, micro 0.953', capture.output(print(fit)))))
pd <- as.data.frame(fit, part = 'pr')
expect_identical(names(pd), names(fit$pr))
expect_identical(nrow(pd), nrow(fit$pr))

# Two classes: the second class's curve and AP; cpus doesn't matter.
xb <- rf_ref$bin$x; yb <- rf_ref$bin$y
rb  <- random_forest(xb, yb, n_trees = 20, n_folds = 3, cpus = 1)
expect_identical(unique(rb$pr$class), 'B')
expect_identical(rb$performance[['auprc']], ap(rb$pr$recall, rb$pr$precision))
expect_identical(attr(rb$pr, 'prevalence'), c(B = 0.5))
expect_identical(names(rb$performance)[7:8], c('auc', 'auprc'))
expect_true(any(grepl('# CV AUC: [0-9.]+; AUPRC: [0-9]', capture.output(print(rb)))))
expect_identical(random_forest(xb, yb, n_trees = 20, n_folds = 3, cpus = 2)[c('pr', 'performance')],
                 rb[c('pr', 'performance')])

# Without cross-validation: the out-of-bag curve, and no AUPRC.
nc <- suppressWarnings(random_forest(xb, yb, n_trees = 20, n_folds = 0, cpus = 1))
expect_true(nrow(nc$pr) > 2 && is.na(nc$performance[['auprc']]))

# Regression forests have none.
rg <- suppressWarnings(random_forest(rf_ref$reg$x, rf_ref$reg$y, n_trees = 10, n_folds = 2, cpus = 1))
expect_false('pr' %in% names(rg))
expect_error(plot_pr(rg), 'cannot draw')
expect_error(mieco:::plot_mieco_random_forest(rg, 'pr'), 'classification forests')


# --- coda_lasso(), coda_lasso_pairwise(), elastic_net() ------------------------

cl_ref <- readRDS(file.path('expected', 'coda_lasso.rds'))
x  <- cl_ref$small$x
yl <- factor(ifelse(cl_ref$small$yb == 1, 'case', 'control'), c('control', 'case'))
yc <- as.numeric(yl == 'case')

fl  <- coda_lasso(x, yl, n_folds = 5, cpus = 1)
pf  <- attr(fl, 'performance')
cvl <- attr(fl, 'cv_link')
fo  <- attr(fl, 'folds')
prl <- attr(fl, 'pr')
# The pooled cross-validated linear predictors' curve, of the second class.
expect_identical(unique(prl$class), 'case')
r <- pr_curve(yc, cvl)
expect_identical(prl$recall, r$recall)
expect_identical(prl$precision, r$precision)
expect_identical(prl$threshold, r$threshold)
expect_identical(attr(prl, 'prevalence'), c(case = mean(yc)))
# Apparent AUPRC from the fitted predictor; CV AUPRC the folds' mean, as
# the CV AUC.
expect_identical(pf[['auprc']], mieco:::cl_ap(attr(fl, 'fitted')$link, yc))
fa <- vapply(1:5, function (f) mieco:::cl_ap(cvl[fo == f], yc[fo == f]), 0)
w  <- tabulate(fo, 5)
expect_equal(pf[['cv_auprc']], stats::weighted.mean(fa, w))
expect_equal(pf[['cv_auprc_se']], sqrt(stats::weighted.mean((fa - pf[['cv_auprc']])^2, w) / 4))
expect_true(any(grepl('AUPRC [0-9.]+ \\+/- ', capture.output(print(fl)))))
expect_identical(attr(coda_lasso(x, yl, n_folds = 5, cpus = 2), 'pr'), prl)

# A class absent from a fold: that fold's AP is NA and left out.
ff <- rep(1:4, length.out = 40); ff[yc == 1 & ff == 1] <- 2      # fold 1: controls only
fz <- coda_lasso(x, yl, folds = ff, cpus = 1)
fa <- vapply(1:4, function (f) mieco:::cl_ap(attr(fz, 'cv_link')[ff == f], yc[ff == f]), 0)
expect_true(is.na(fa[[1]]) && !anyNA(fa[-1]))
expect_equal(attr(fz, 'performance')[['cv_auprc']], stats::weighted.mean(fa[-1], tabulate(ff)[-1]))

# The other two models; gaussian fits and fits without folds have none.
fp <- suppressWarnings(coda_lasso_pairwise(x, yl, n_folds = 5, n_lambdas = 5, cpus = 1))
expect_identical(attr(fp, '.mieco')$plots, c('signature', 'path', 'cv', 'pr'))
fe <- elastic_net(x, yl, n_folds = 5, cpus = 1)
expect_identical(unique(attr(fe, 'pr')$class), 'case')
expect_true('pr' %in% attr(fe, '.mieco')$plots)
fg <- coda_lasso(x, cl_ref$small$y, n_folds = 5, cpus = 1)
expect_null(attr(fg, 'pr'))
expect_false('pr' %in% attr(fg, '.mieco')$plots)
f1 <- coda_lasso(x, yl, n_folds = 0, lambda = 0.01, cpus = 1)
expect_null(attr(f1, 'pr'))
expect_true(is.na(attr(f1, 'performance')[['cv_auprc']]))
expect_error(plot_pr(fg), 'cannot draw')
expect_error(mieco:::plot_mieco_coda_lasso(fg, 'pr'), 'no cross-validated predictions')


# --- plot_pr() -----------------------------------------------------------------

drawn <- function (x, ...) {
  v <- withVisible(plot_pr(x, ...))
  identical(v$value, x) && !v$visible
}
grDevices::pdf(NULL)
expect_true(drawn(fit))                              # three classes
expect_true(drawn(rb, main = 'Forest'))              # two classes
expect_true(drawn(nc))                               # out of bag
expect_true(drawn(fl))
expect_true(drawn(fe, sub = ''))
expect_identical(plot(fl, type = 'pr'), fl)
empty <- nc
empty$pr <- empty$pr[0, ]
expect_error(plot_pr(empty), 'out-of-bag prediction')
grDevices::dev.off()



# ---- validation ----

# The same curves and APs for any cpus.
for (cpus in c(2L, 4L)) {
  expect_identical(random_forest(xb, yb, n_trees = 20, n_folds = 3, cpus = cpus)[c('pr', 'performance')],
                   rb[c('pr', 'performance')], info = cpus)
  e2 <- elastic_net(x, yl, n_folds = 5, cpus = cpus)
  expect_identical(attr(e2, 'pr'), attr(fe, 'pr'), info = cpus)
  expect_identical(attr(e2, 'performance'), attr(fe, 'performance'), info = cpus)
}

#})
