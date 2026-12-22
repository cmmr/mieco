# (Validation tier. The build tier's tests/full/build/test-alpha_lm_statistic.r has the rest.)

#test_that("alpha_lm_statistic", {

  # alpha_lm() and da_lm() with `statistic = 'lrt'` (likelihood-ratio tests
  # of fixed terms, of maximum likelihood fits) and `statistic = 'wald'`
  # (Wald chi-square tests of terms; z-tests of coefficients, means and
  # pairs). References (data-raw/expected/alpha_lm_statistic.r): lme4's
  # likelihoods of the models compared (polished to about 1e-8), lme4's own
  # drop1() and anova() tables, car's Anova() and linearHypothesis(),
  # emmeans (asymptotic), and for linear models drop1(test = 'Chisq'),
  # lmtest's lrtest() and coeftest(), anova() of a gaussian glm().

  maxrel <- function (a, b, floor = 1e-300) {
    a <- as.double(a); b <- as.double(b)
    if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return (Inf)
    ok <- is.finite(a) & is.finite(b)
    if (!identical(a[!ok & !is.na(a)], b[!ok & !is.na(b)])) return (Inf)
    max(c(0, abs(a[ok] - b[ok]) / pmax(abs(a[ok]), abs(b[ok]), floor)))
  }
  quiet <- function (expr) suppressWarnings(expr)
  ns    <- splines::ns

  ref  <- readRDS(file.path('..', 'expected', 'alpha_lm_statistic.rds'))
  base <- readRDS(file.path('..', 'expected', 'alpha_lmm_ml.rds'))
  sets <- base$sets

  fixed <- list(
    main  = ~ group + day + diet,
    int   = ~ group * day + diet,
    curve = ~ group * ns(day, 3),
    noint = ~ 0 + group + day,
    lin   = ~ group * day,
    diag  = ~ group + day,
    spl   = ~ group * day )
  full <- list(
    main  = ~ group + day + diet + (1 | subject),
    int   = ~ group * day + diet + (1 | subject),
    curve = ~ group * ns(day, 3) + (1 | subject),
    noint = ~ 0 + group + day + (1 | subject),
    lin   = ~ group * day + (day | subject),
    diag  = ~ group + day + (day || subject),
    spl   = ~ group * day + (ns(day, 2) | subject) )
  metrics_of <- function (sn, mn) {
    k <- colnames(sets[[sn]]$x)
    if (mn == 'int') k else setdiff(k, 'm3')
  }
  crit_name <- function (reml) if (reml) 'reml' else 'ml'
  term_rows <- function (tab, k) { r <- tab[tab$metric == k, , drop = FALSE]; r[r$term != '<none>', , drop = FALSE] }


  #--------------------------------------------------------
  # Mixed models: likelihood ratios and Wald tests.
  #--------------------------------------------------------
  for (sn in names(sets)) for (mn in names(full)) for (reml in c(FALSE, TRUE)) {
    if (mn == 'noint' && reml) next
    st  <- sets[[sn]]
    ks  <- metrics_of(sn, mn)
    x   <- st$x[, ks, drop = FALSE]
    f   <- full[[mn]]
    slp <- mn %in% c('lin', 'diag', 'spl')
    lr_tol <- if (slp) 2e-6 else 2e-7
    wd_tol <- if (slp) 1e-5 else 1e-6
    p_tol  <- if (slp) 1e-4 else 1e-5
    run <- function (...) quiet(alpha_lm(x, f, st$meta, term = 'group', reml = reml, cpus = 1, ...))

    lr <- list(
      margin  = run(by = 'margin',  statistic = 'lrt'),
      terms   = run(by = 'terms',   statistic = 'lrt'),
      joint   = run(by = 'joint',   statistic = 'lrt'),
      overall = run(by = 'overall', statistic = 'lrt') )
    wd <- if (mn != 'noint') list(
      margin  = run(by = 'margin',  statistic = 'wald'),
      joint   = run(by = 'joint',   statistic = 'wald'),
      overall = run(by = 'overall', statistic = 'wald'),
      onedf   = run(by = 'onedf',   statistic = 'wald') )
    for (b in names(lr)) expect_identical(attr(lr[[b]], 'statistic'), 'lrt')

    for (k in ks) {
      r    <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
      info <- paste(sn, mn, k, crit_name(reml))

      # The full model's row: its ML log-likelihood (a REML fit's refitted).
      none <- lr$margin[lr$margin$metric == k & lr$margin$term == '<none>', ]
      expect_true(none$log_lik - r$log_lik_ml > -1e-9, info = paste(info, 'none'))
      expect_true(none$log_lik - r$log_lik_ml < if (slp) 1e-6 else 1e-7, info = paste(info, 'none'))
      expect_true(is.nan(none$lrt) && is.na(none$df))

      for (b in names(lr)) {
        got <- if (b == 'overall') lr[[b]][lr[[b]]$metric == k, , drop = FALSE] else term_rows(lr[[b]], k)
        want <- r$lr[[b]]
        bi  <- paste(info, 'lrt', b)
        if (b != 'overall') expect_identical(got$term, want$term, info = bi)
        expect_identical(got$df, as.integer(want$df), info = bi)
        # mieco's likelihoods are exact optima: never below the polished
        # fits'.
        expect_true(all(got$log_lik - want$log_lik > -1e-9), info = paste(bi, 'log_lik'))
        expect_true(all(got$log_lik - want$log_lik < lr_tol), info = paste(bi, 'log_lik'))
        expect_true(max(abs(got$lrt - want$lrt)) < lr_tol, info = paste(bi, 'lrt'))
        expect_true(maxrel(got$p_value, want$p_value, floor = 1e-3) < p_tol, info = paste(bi, 'p'))
        if (b != 'terms') expect_identical(got$n_params, none$n_params - got$df, info = bi)
        expect_equal(got$aic, -2 * got$log_lik + 2 * got$n_params, tolerance = 1e-14, info = bi)
      }

      # lme4's own tables, of its default fits (within their optimizer's
      # tolerance): drop1(test = 'Chisq') and anova(m0, m1, ...); for a
      # REML fit, its ML refits. (With random slopes, lme4's default refits
      # can stop short of the optimum, by 0.015 in one LRT here: the
      # polished likelihoods above are the reference.)
      if (!is.null(r$drop1) && !slp) {
        got <- term_rows(lr$margin, k)
        dr  <- r$drop1[-1, ]
        expect_identical(got$term, dr$term, info = info)
        expect_true(max(abs(got$lrt - dr$lrt)) < 1e-4, info = paste(info, 'drop1'))
        got <- term_rows(lr$terms, k)
        expect_true(max(abs(got$lrt - r$anova$lrt[-1])) < 1e-4, info = paste(info, 'anova'))
        expect_identical(got$n_params, as.integer(r$anova$n_params[-nrow(r$anova)]), info = info)
      }

      if (mn == 'noint') next

      # car::Anova(): type II, and type III without its intercept, are
      # by = 'margin' on the terms it tests.
      got <- wd$margin[wd$margin$metric == k, ]
      a2  <- r$anova2[match(got$term, r$anova2$term), ]
      a3  <- r$anova3[match(got$term, r$anova3$term), ]
      expect_identical(got$df, as.integer(a2$df), info = info)
      expect_true(maxrel(got$chisq, a2$chisq) < wd_tol, info = paste(info, 'wald II'))
      expect_true(maxrel(got$chisq, a3$chisq) < wd_tol, info = paste(info, 'wald III'))
      expect_true(maxrel(got$p_value, a2$p_value, floor = 1e-3) < p_tol, info = paste(info, 'wald p'))
      if (mn == 'main') expect_identical(got$term, r$anova2$term, info = info)
      for (b in c('joint', 'overall')) {
        got <- wd[[b]][wd[[b]]$metric == k, ]
        expect_identical(got$df, as.integer(r[[b]]$df), info = paste(info, b))
        expect_true(maxrel(got$chisq, r[[b]]$chisq) < wd_tol, info = paste(info, b))
        expect_true(maxrel(got$p_value, r[[b]]$p_value, floor = 1e-3) < p_tol, info = paste(info, b))
      }

      # z-tests of the coefficients: summary()'s t value of lme4's fit,
      # normal p-values, confint(method = 'Wald').
      got <- wd$onedf[wd$onedf$metric == k, ]
      for (cl in c('estimate', 'se', 'z', 'p_value', 'ci_lower', 'ci_upper'))
        expect_true(maxrel(got[[cl]], r$coef[[cl]], floor = 1e-3) < if (cl == 'p_value') p_tol else wd_tol, info = paste(info, cl))
      expect_false('dof' %in% names(got))
    }

    # Means and pairs, asymptotic (emmeans' lmer.df = 'asymptotic').
    # (Not m3, with missing values: its means hold the other variables at
    # every sample's values, emmeans at m3's own; see ?alpha_lm.)
    if (mn != 'noint') for (k in setdiff(ks, 'm3')) {
      r    <- ref$fits[[paste(sn, mn, k, crit_name(reml), sep = '_')]]
      info <- paste(sn, mn, k, crit_name(reml), 'emmeans')
      cmp  <- function (got, want, est) {
        expect_true(maxrel(got$estimate, want[[est]], floor = 1e-3) < wd_tol, info = info)
        expect_true(maxrel(got$se, want$SE) < wd_tol, info = info)
        expect_true(maxrel(got$z, want$z.ratio, floor = 1e-3) < wd_tol, info = info)
        expect_true(maxrel(got$ci_lower, want$asymp.LCL, floor = max(want$SE)) < wd_tol, info = info)
        expect_true(maxrel(got$ci_upper, want$asymp.UCL, floor = max(want$SE)) < wd_tol, info = info)
        expect_true(maxrel(got$p_value, want$p.value, floor = 1e-3) < p_tol, info = info)
        expect_false('dof' %in% names(got), info = info)
      }
      if (!is.null(r$emm_means)) {
        pw <- quiet(alpha_lm(st$x[, k], f, st$meta, term = 'diet', pairwise = TRUE, statistic = 'wald', reml = reml, cpus = 1))
        cmp(attr(pw, 'means'), r$emm_means, 'emmean')
        cmp(attr(pw, 'pairwise'), r$emm_pairs, 'estimate')
      }
      else if (!is.null(r$emm_pairs)) {
        pw <- quiet(alpha_lm(st$x[, k], f, st$meta, term = 'group', pairwise = TRUE, at = c(7, 21), statistic = 'wald', reml = reml, cpus = 1))
        cmp(attr(pw, 'pairwise'), r$emm_pairs, 'estimate')
        expect_identical(attr(pw, 'pairwise')$day, c(7, 21))
      }
      if (!is.null(r$emm_trend)) {
        tr <- quiet(alpha_lm(st$x[, k], f, st$meta, term = 'group', pairwise = TRUE, trend = 'day', statistic = 'wald', reml = reml, cpus = 1))
        cmp(attr(tr, 'means'), r$emm_trend, 'day.trend')
        cmp(attr(tr, 'pairwise'), r$emm_trend_pairs, 'estimate')
      }
    }

    # A REML fit's likelihood-ratio tests are its ML refits': the same
    # tables as reml = FALSE's.
    if (reml) for (b in names(lr)) {
      ml <- quiet(alpha_lm(x, f, st$meta, term = 'group', by = b, statistic = 'lrt', reml = FALSE, cpus = 1))
      expect_identical(lapply(lr[[b]], identity), lapply(ml, identity), info = paste(sn, mn, b, 'reml'))
    }
  }


  #--------------------------------------------------------
  # Linear models.
  #--------------------------------------------------------
  for (sn in names(sets)) for (mn in c('main', 'int', 'curve', 'noint')) {
    st <- sets[[sn]]
    ks <- metrics_of(sn, mn)
    x  <- st$x[, ks, drop = FALSE]
    f  <- fixed[[mn]]
    run <- function (...) quiet(alpha_lm(x, f, st$meta, term = 'group', cpus = 1, ...))
    lmar <- run(by = 'margin',  statistic = 'lrt')
    lter <- run(by = 'terms',   statistic = 'lrt')
    ljnt <- run(by = 'joint',   statistic = 'lrt')
    lovr <- run(by = 'overall', statistic = 'lrt')
    wter <- run(by = 'terms',   statistic = 'wald')
    wmar <- run(by = 'margin',  statistic = 'wald')
    wjnt <- run(by = 'joint',   statistic = 'wald')
    wovr <- run(by = 'overall', statistic = 'wald')
    wcoef <- run(by = 'onedf',  statistic = 'wald')
    fter <- run(by = 'terms')
    fmar <- run(by = 'margin')
    # The default `by` (2026-12-16): 'margin', for every statistic.
    lmar0 <- run(statistic = 'lrt')
    wmar0 <- run(statistic = 'wald')
    expect_identical(mieco_plain(lmar0), mieco_plain(lmar))
    expect_identical(mieco_plain(wmar0), mieco_plain(wmar))
    expect_identical(mieco_plain(run()), mieco_plain(fmar))
    # reml changes nothing.
    expect_identical(mieco_plain(lmar), mieco_plain(run(by = 'margin', statistic = 'lrt', reml = FALSE)))

    for (k in ks) {
      r    <- ref$lm[[paste(sn, mn, k, sep = '_')]]
      info <- paste(sn, mn, k, 'lm')

      # drop1(test = 'Chisq'): the likelihood ratio (and the reduced
      # models' AIC).
      got <- term_rows(lmar, k)
      dr  <- r$drop1[-1, ]
      expect_true(maxrel(term_rows(lmar0, k)$p_value, dr$p_value, floor = 1e-6) < 1e-9, info = paste(info, 'default drop1 p'))
      expect_identical(got$term, dr$term, info = info)
      expect_identical(got$df, as.integer(dr$df), info = info)
      expect_true(maxrel(got$p_value, dr$p_value, floor = 1e-6) < 1e-9, info = paste(info, 'drop1 p'))
      # (drop1() reports extractAIC(), AIC() less a constant: compare
      # differences from the full model's.)
      a0 <- lmar$aic[lmar$metric == k & lmar$term == '<none>']
      expect_true(maxrel(got$aic - a0, dr$aic - r$drop1$aic[1], floor = 1e-8) < 1e-9, info = paste(info, 'drop1 aic'))
      expect_true(maxrel(got$lrt, dr$aic - r$drop1$aic[1] + 2 * dr$df) < 1e-9, info = paste(info, 'drop1 lrt'))
      expect_equal(lmar$log_lik[lmar$metric == k & lmar$term == '<none>'], r$log_lik, tolerance = 1e-12, info = info)

      # lrtest(): sequential, of group with its interactions, of the model.
      got <- term_rows(lter, k)
      lt  <- r$lrtest_terms
      expect_true(maxrel(got$lrt, lt$chisq[-1], floor = 1e-8) < 1e-9, info = paste(info, 'lrtest terms'))
      expect_true(maxrel(got$log_lik, lt$log_lik[-nrow(lt)]) < 1e-12, info = paste(info, 'lrtest ll'))
      expect_identical(got$df, as.integer(lt$df[-1]), info = info)
      for (pr in list(list(ljnt, r$lrtest_joint), list(lovr, r$lrtest_overall))) {
        got <- pr[[1]][pr[[1]]$metric == k, , drop = FALSE]
        if (!is.null(got$term)) got <- got[got$term != '<none>', ]
        expect_true(maxrel(got$lrt, pr[[2]]$chisq[2]) < 1e-9, info = paste(info, 'lrtest'))
        expect_true(maxrel(got$p_value, pr[[2]]$p_value[2], floor = 1e-6) < 1e-9, info = paste(info, 'lrtest p'))
        expect_identical(got$df, as.integer(pr[[2]]$df[2]), info = info)
      }

      # Wald: anova() of the gaussian glm (sequential), car's type II,
      # linearHypothesis(); df * F exactly.
      got <- wter[wter$metric == k, ]
      gt  <- r$glm_terms[-1, ]
      expect_identical(got$term, gt$term, info = info)
      expect_true(maxrel(got$chisq, gt$deviance / gt$dispersion) < 1e-10, info = paste(info, 'glm'))
      expect_true(maxrel(got$p_value, gt$p_value, floor = 1e-6) < 1e-9, info = paste(info, 'glm p'))
      ff <- fter[fter$metric == k & fter$term != 'Residuals', ]
      expect_identical(got$chisq, ff$f * ff$df, info = info)
      got <- wmar[wmar$metric == k, ]
      fm  <- fmar[fmar$metric == k, ]
      expect_identical(got$chisq, fm$f * fm$df, info = info)
      if (!is.null(r$anova2)) {
        a2 <- r$anova2[match(got$term, r$anova2$term), ]
        expect_true(maxrel(got$chisq, a2$chisq) < 1e-10, info = paste(info, 'car'))
        # The default `by`: car::Anova()'s type II table, as it is.
        g0 <- wmar0[wmar0$metric == k, ]
        expect_true(maxrel(g0$chisq, a2$chisq) < 1e-10, info = paste(info, 'default car'))
      }
      for (pr in list(list(wjnt, r$joint), list(wovr, r$overall))) {
        got <- pr[[1]][pr[[1]]$metric == k, ]
        expect_true(maxrel(got$chisq, pr[[2]]$chisq) < 1e-10, info = paste(info, 'linearHypothesis'))
        expect_true(maxrel(got$p_value, pr[[2]]$p_value, floor = 1e-6) < 1e-9, info = info)
      }
      got <- wcoef[wcoef$metric == k, ]
      for (cl in c('estimate', 'se', 'z', 'p_value', 'ci_lower', 'ci_upper'))
        expect_true(maxrel(got[[cl]], r$coef[[cl]], floor = 1e-6) < 1e-10, info = paste(info, 'coeftest', cl))

      if (!is.null(r$emm_means) && k != 'm3') {
        pw <- quiet(alpha_lm(st$x[, k], f, st$meta, term = 'diet', pairwise = TRUE, statistic = 'wald', cpus = 1))
        for (tb in list(list(attr(pw, 'means'), r$emm_means, 'emmean'), list(attr(pw, 'pairwise'), r$emm_pairs, 'estimate'))) {
          expect_true(maxrel(tb[[1]]$estimate, tb[[2]][[tb[[3]]]], floor = 1e-6) < 1e-10, info = info)
          expect_true(maxrel(tb[[1]]$se, tb[[2]]$SE) < 1e-10, info = info)
          expect_true(maxrel(tb[[1]]$ci_lower, tb[[2]]$asymp.LCL, floor = 1e-6) < 1e-10, info = info)
          expect_true(maxrel(tb[[1]]$p_value, tb[[2]]$p.value, floor = 1e-6) < 1e-9, info = info)
        }
      }
    }
  }


  #--------------------------------------------------------
  # da_lm(): alpha_lm() of the transformed table, dense and
  # sparse, many features; da_table(), plots, wrappers.
  #--------------------------------------------------------
  st <- sets$bal
  set.seed(41)
  n  <- nrow(st$meta)
  k  <- match(st$meta$subject, unique(st$meta$subject))
  cnt <- matrix(rpois(n * 50, rep(rexp(50, 1 / 20), each = n) * exp(rnorm(10, 0, 0.4)[k])), n, 50,
                dimnames = list(rownames(st$meta), sprintf('F%02d', 1:50)))
  vals <- log(cnt + 1)
  combos <- list(
    list('lrt', 'margin'), list('lrt', 'terms'), list('lrt', 'joint'), list('lrt', 'overall'),
    list('wald', 'margin'), list('wald', 'joint'), list('wald', 'overall'), list('wald', 'onedf') )
  for (f in list(full$int, full$lin, fixed$int)) for (cb in combos) for (reml in c(FALSE, TRUE)) {
    s <- cb[[1]]; b <- cb[[2]]
    info <- paste(deparse(f), s, b, reml)
    da <- quiet(da_lm(vals, f, st$meta, term = 'group', by = b, statistic = s, norm = 'none', reml = reml, cpus = 1))
    al <- quiet(alpha_lm(vals, f, st$meta, term = 'group', by = b, statistic = s, reml = reml, cpus = 1))
    if (!is.null(al$term)) al <- al[al$term != '<none>', ]
    tol <- if (identical(f, full$lin)) 1e-6 else 1e-11
    num <- intersect(c('estimate', 'se', 'z', 'chisq', 'lrt', 'log_lik', 'df', 'p_value'), names(da))
    for (cl in num) expect_true(maxrel(da[[cl]], al[[cl]], floor = 1e-8) < tol, info = paste(info, cl))
    expect_identical(attr(da, 'statistic'), s, info = info)
    expect_false('<none>' %in% da$term, info = info)
    key <- if (!is.null(da$covariate)) da$covariate else if (!is.null(da$term)) da$term else rep('', nrow(da))
    pa  <- unsplit(lapply(split(da$p_value, key), stats::p.adjust, method = 'BH'), key)
    expect_true(maxrel(da$p_adjusted, pa) < 1e-14, info = info)
    tb <- da_table(da)
    eff <- if (b == 'onedf') 'estimate' else if (s == 'lrt') 'lrt' else 'chisq'
    expect_identical(attr(tb, 'effect_name'), eff, info = info)
  }
  # Sparse and dense counts, with a transformation in C.
  sp <- Matrix::Matrix(cnt, sparse = TRUE)
  for (s in c('lrt', 'wald')) {
    a1 <- quiet(da_lm(cnt, full$int, st$meta, by = 'margin', statistic = s, norm = 'log', pseudocount = 1, reml = FALSE, cpus = 1))
    a2 <- quiet(da_lm(sp,  full$int, st$meta, by = 'margin', statistic = s, norm = 'log', pseudocount = 1, reml = FALSE, cpus = 1))
    expect_identical(no_mieco(a1), no_mieco(a2), info = s)
  }

#})
