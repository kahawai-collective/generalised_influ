# Tests for the Ginflu package
#
# Primary goal: verify that data structures returned by Ginflu functions are
# consistent across supported model types (glm gaussian, poisson, binomial,
# survreg) and that output formats are correct.

library(Ginflu)

# ---------------------------------------------------------------------------
# Shared test data
# ---------------------------------------------------------------------------

set.seed(42)
n <- 60
test_df <- data.frame(
  year   = factor(rep(2001:2006, each = 10)),
  month  = factor(rep(c("A", "B"), times = 30)),
  effort = runif(n, 0.5, 2),
  catch  = exp(
    0.3 * rep(1:6, each = 10) +
    0.2 * rep(c(0, 1), 30) +
    rnorm(n, 0, 0.3)
  ),
  # Use a generous lambda to avoid zeros in count (log(0) produces NA in
  # get_unstandardised when the positive component is used).
  count   = rpois(n, lambda = 5 + rep(1:6, each = 10)),
  present = rbinom(n, 1, prob = plogis(0.5 * rep(1:6, each = 10) / 3 - 0.5))
)

# Bake the data frame into the model call via bquote() so that update() inside
# get_step() does not need to search for 'test_df' by name when running inside
# the testthat environment.
glm_gauss   <- eval(bquote(glm(log(catch) ~ year + month + effort, data = .(test_df), family = gaussian())))
glm_poisson <- eval(bquote(glm(count ~ year + month,               data = .(test_df), family = poisson())))
glm_binom   <- eval(bquote(glm(present ~ year + month,             data = .(test_df), family = binomial())))

n_years <- length(levels(test_df$year))


# ===========================================================================
# Helper utilities
# ===========================================================================

test_that("inv_logit returns values in (0, 1)", {
  x <- c(-10, -1, 0, 1, 10)
  out <- inv_logit(x)
  expect_true(all(out > 0 & out < 1))
  expect_equal(inv_logit(0), 0.5)
})

test_that("gmean returns geometric mean", {
  expect_equal(gmean(c(1, 1, 1)), 1)
  expect_equal(gmean(c(2, 8)), 4)       # geometric mean of 2 and 8 is 4
  expect_equal(gmean(c(1, 4)), 2)
})

test_that("mean_or_mode returns mean for numeric", {
  x <- c(1, 2, 3, 4, 5)
  expect_equal(mean_or_mode(x), mean(x))
})

test_that("mean_or_mode returns a factor for character/factor input", {
  x <- c("a", "a", "b", "c")
  out <- mean_or_mode(x)
  expect_true(is.factor(out))
  expect_equal(as.character(out), "a")   # mode is "a"
})


# ===========================================================================
# get_first_term
# ===========================================================================

test_that("get_first_term returns 'year' for glm_gauss", {
  expect_equal(get_first_term(glm_gauss), "year")
})

test_that("get_first_term returns 'year' for glm_poisson", {
  expect_equal(get_first_term(glm_poisson), "year")
})

test_that("get_first_term returns 'year' for glm_binom", {
  expect_equal(get_first_term(glm_binom), "year")
})


# ===========================================================================
# get_terms
# ===========================================================================

test_that("get_terms returns a character vector for glm_gauss", {
  out <- get_terms(glm_gauss)
  expect_true(is.character(out))
  expect_true("year" %in% out)
  expect_true("month" %in% out)
  expect_true("effort" %in% out)
})

test_that("get_terms returns a character vector for glm_poisson", {
  out <- get_terms(glm_poisson)
  expect_true(is.character(out))
  expect_true("year" %in% out)
  expect_true("month" %in% out)
})

test_that("get_terms returns same length vector for glm_gauss and glm_poisson (3 vs 2 terms)", {
  expect_equal(length(get_terms(glm_gauss)), 3)
  expect_equal(length(get_terms(glm_poisson)), 2)
})

test_that("get_terms structure is consistent across glm types", {
  for (fit in list(glm_gauss, glm_poisson, glm_binom)) {
    out <- get_terms(fit)
    expect_true(is.character(out))
    expect_true(length(out) >= 1)
  }
})


# ===========================================================================
# get_preds
# ===========================================================================

test_that("get_preds returns a list with required components for glm_gauss", {
  out <- get_preds(glm_gauss)
  expect_true(is.list(out))
  expect_named(out, c("preds", "V", "X_centered", "assign", "terms", "year"),
               ignore.order = TRUE)
})

test_that("get_preds$preds is a data.frame with fit.* and se.fit.* columns", {
  out <- get_preds(glm_gauss)
  preds_df <- out$preds
  expect_true(is.data.frame(preds_df))

  terms <- get_terms(glm_gauss)
  for (trm in terms) {
    expect_true(paste0("fit.", trm) %in% names(preds_df),
                info = paste("Missing fit.", trm))
    expect_true(paste0("se.fit.", trm) %in% names(preds_df),
                info = paste("Missing se.fit.", trm))
  }
})

test_that("get_preds$V is a square matrix for glm_gauss", {
  out <- get_preds(glm_gauss)
  V <- out$V
  expect_true(is.matrix(V))
  expect_equal(nrow(V), ncol(V))
})

test_that("get_preds$terms matches get_terms for glm_gauss", {
  out <- get_preds(glm_gauss)
  expect_equal(out$terms, get_terms(glm_gauss))
})

test_that("get_preds$year is 'year' for all glm types", {
  for (fit in list(glm_gauss, glm_poisson, glm_binom)) {
    out <- get_preds(fit)
    expect_equal(out$year, "year")
  }
})

test_that("get_preds returns consistent list structure across glm types", {
  required_names <- c("preds", "V", "X_centered", "assign", "terms", "year")
  for (fit in list(glm_gauss, glm_poisson, glm_binom)) {
    out <- get_preds(fit)
    expect_true(all(required_names %in% names(out)),
                info = paste("Missing components for", class(fit)[1]))
  }
})

test_that("get_preds$preds has same number of rows as data", {
  out <- get_preds(glm_gauss)
  expect_equal(nrow(out$preds), nrow(test_df))
})


# ===========================================================================
# get_unstandardised
# ===========================================================================

test_that("get_unstandardised returns a data.frame for glm_gauss", {
  out <- get_unstandardised(glm_gauss)
  expect_true(is.data.frame(out))
})

test_that("get_unstandardised has 'level' and 'unstan' columns for positive models", {
  for (fit in list(glm_gauss, glm_poisson)) {
    out <- get_unstandardised(fit)
    expect_true("level" %in% names(out), info = class(fit)[1])
    expect_true("unstan" %in% names(out), info = class(fit)[1])
  }
})

test_that("get_unstandardised returns one row per year level", {
  for (fit in list(glm_gauss, glm_poisson)) {
    out <- get_unstandardised(fit)
    expect_equal(nrow(out), n_years, info = class(fit)[1])
  }
})

test_that("get_unstandardised unstan values are positive", {
  for (fit in list(glm_gauss, glm_poisson)) {
    out <- get_unstandardised(fit)
    expect_true(all(out$unstan > 0), info = class(fit)[1])
  }
})

test_that("get_unstandardised for binomial has 'unstan' and 'unstan_unscaled' columns", {
  out <- get_unstandardised(glm_binom)
  expect_true("level" %in% names(out))
  expect_true("unstan" %in% names(out))
  expect_true("unstan_unscaled" %in% names(out))
})

test_that("get_unstandardised for binomial returns one row per year level", {
  out <- get_unstandardised(glm_binom)
  expect_equal(nrow(out), n_years)
})

test_that("get_unstandardised unstan values are positive for binomial", {
  out <- get_unstandardised(glm_binom)
  expect_true(all(out$unstan > 0))
})


# ===========================================================================
# get_index — structure and column consistency across model types
# ===========================================================================

# Compute indices once (expensive) and reuse across tests. The default output is
# long format (Index, level, is_stan, is_scaled, mean, Lower, Upper); the wide
# format (one row per year) is requested explicitly.
idx_gauss   <- get_index(glm_gauss)
idx_poisson <- get_index(glm_poisson)
idx_binom   <- get_index(glm_binom)

wide_gauss   <- get_index(glm_gauss,   format = "wide")
wide_poisson <- get_index(glm_poisson, format = "wide")
wide_binom   <- get_index(glm_binom,   format = "wide")

# The standardised series rescaled to a geometric mean of one
std_scaled <- function(idx) idx[idx$is_stan & idx$is_scaled, ]

test_that("get_index returns a data.frame for all glm types", {
  for (idx in list(idx_gauss, idx_poisson, idx_binom, wide_gauss, wide_poisson, wide_binom)) {
    expect_true(is.data.frame(idx))
  }
})

test_that("get_index long format has the documented columns", {
  required <- c("Index", "level", "is_stan", "is_scaled", "mean", "Lower", "Upper")
  for (idx in list(idx_gauss, idx_poisson, idx_binom)) {
    expect_true(all(required %in% names(idx)),
                info = paste("Missing:", paste(setdiff(required, names(idx)), collapse = ", ")))
  }
})

test_that("get_index labels the component: Positive for gaussian/poisson, Binomial for binomial", {
  expect_equal(unique(idx_gauss$Index),   "Positive")
  expect_equal(unique(idx_poisson$Index), "Positive")
  expect_equal(unique(idx_binom$Index),   "Binomial")
})

test_that("get_index long format has one standardised scaled row per year level", {
  for (idx in list(idx_gauss, idx_poisson, idx_binom)) {
    expect_equal(nrow(std_scaled(idx)), n_years)
  }
})

test_that("get_index long format has three series per year for positive models", {
  # unstandardised (scaled), standardised (unscaled), standardised (scaled)
  for (idx in list(idx_gauss, idx_poisson)) {
    expect_equal(nrow(idx), 3 * n_years)
  }
})

test_that("get_index long format has four series per year for the binomial model", {
  # unstandardised (unscaled and scaled) and standardised (unscaled and scaled)
  expect_equal(nrow(idx_binom), 4 * n_years)
})

test_that("get_index wide format has one row per year level for all glm types", {
  for (idx in list(wide_gauss, wide_poisson, wide_binom)) {
    expect_equal(nrow(idx), n_years)
  }
})

test_that("get_index wide format has required standardised-index columns", {
  required <- c("level", "unstan", "stan", "stanLower", "stanUpper",
                "stan_unscaled", "stanLower_unscaled", "stanUpper_unscaled")
  for (idx in list(wide_gauss, wide_poisson, wide_binom)) {
    expect_true(all(required %in% names(idx)),
                info = paste("Missing:", paste(setdiff(required, names(idx)), collapse = ", ")))
  }
})

test_that("get_index wide format of the binomial model also has the unscaled nominal series", {
  expect_true("unstan_unscaled" %in% names(wide_binom))
})

test_that("get_index column names are the same for gaussian and poisson", {
  expect_equal(sort(names(idx_gauss)),  sort(names(idx_poisson)))
  expect_equal(sort(names(wide_gauss)), sort(names(wide_poisson)))
})

test_that("get_index long and wide formats hold the same standardised series", {
  # Both formats are summarised from random coefficient draws, so the draws are
  # fixed with the same seed to compare them exactly.
  for (fit in list(glm_gauss, glm_poisson, glm_binom)) {
    set.seed(10); long <- std_scaled(get_index(fit))
    set.seed(10); wide <- get_index(fit, format = "wide")
    expect_equal(long$mean,  wide$stan)
    expect_equal(long$Lower, wide$stanLower)
    expect_equal(long$Upper, wide$stanUpper)
  }
})

test_that("get_index standardised values are positive for all glm types", {
  for (idx in list(wide_gauss, wide_poisson, wide_binom)) {
    expect_true(all(idx$stan > 0))
    expect_true(all(idx$stanLower > 0))
    expect_true(all(idx$stanUpper > 0))
  }
})

test_that("get_index Lower <= mean <= Upper for standardised series of all glm types", {
  for (idx in list(idx_gauss, idx_poisson, idx_binom)) {
    std <- idx[idx$is_stan, ]
    expect_true(all(std$Lower <= std$mean + 1e-8))
    expect_true(all(std$mean <= std$Upper + 1e-8))
  }
})

test_that("get_index unstandardised series carry no interval", {
  for (idx in list(idx_gauss, idx_poisson, idx_binom)) {
    unstd <- idx[!idx$is_stan, ]
    expect_true(all(is.na(unstd$Lower)))
    expect_true(all(is.na(unstd$Upper)))
  }
})

test_that("get_index standardised scaled series has geometric mean approximately equal to 1", {
  # The index is the mean over coefficient draws of the series rescaled to a
  # geometric mean of one within each draw. The geometric mean of those means is
  # close to, but not exactly, 1 (Jensen's inequality). The gap is small for the
  # positive models (5 % tolerance) and larger for the binomial model, whose
  # encounter probabilities are small and variable in this 60-row data set
  # (15 % tolerance).
  for (idx in list(idx_gauss, idx_poisson)) {
    expect_equal(exp(mean(log(std_scaled(idx)$mean))), 1, tolerance = 0.05)
  }
  expect_equal(exp(mean(log(std_scaled(idx_binom)$mean))), 1, tolerance = 0.15)
})

test_that("get_index level column matches year factor levels", {
  for (idx in list(idx_gauss, idx_poisson, idx_binom)) {
    expect_true(all(as.character(idx$level) %in% as.character(levels(test_df$year))))
  }
})


# ===========================================================================
# get_step — structure across model types
# ===========================================================================

step_gauss   <- get_step(glm_gauss)
step_poisson <- get_step(glm_poisson)
step_binom   <- get_step(glm_binom)

test_that("get_step returns a named list with 'step_indices' and 'step_summary'", {
  for (out in list(step_gauss, step_poisson)) {
    expect_true(is.list(out))
    expect_named(out, c("step_indices", "step_summary"), ignore.order = TRUE)
  }
})

test_that("get_step$step_summary is a data.frame with expected columns", {
  expected_cols <- c("term", "df", "AIC", "r2Dev", "r2Dev_delta", "Included")
  for (out in list(step_gauss, step_poisson)) {
    ss <- out$step_summary
    expect_true(is.data.frame(ss))
    expect_true(all(expected_cols %in% names(ss)),
                info = paste("Missing:", paste(setdiff(expected_cols, names(ss)), collapse = ", ")))
  }
})

test_that("get_step$step_summary has one row per term plus intercept", {
  # terms + intercept row
  expect_equal(nrow(step_gauss$step_summary),   length(get_terms(glm_gauss)) + 1)
  expect_equal(nrow(step_poisson$step_summary), length(get_terms(glm_poisson)) + 1)
})

test_that("get_step$step_summary first row is the intercept", {
  for (out in list(step_gauss, step_poisson)) {
    expect_equal(out$step_summary$term[1], "intercept")
  }
})

test_that("get_step$step_indices is a data.frame", {
  for (out in list(step_gauss, step_poisson, step_binom)) {
    expect_true(is.data.frame(out$step_indices))
  }
})

test_that("get_step$step_indices is in long format with a Model column", {
  required <- c("Model", "Index", "level", "mean", "Lower", "Upper")
  for (out in list(step_gauss, step_poisson, step_binom)) {
    si <- out$step_indices
    expect_true(all(required %in% names(si)),
                info = paste("Missing:", paste(setdiff(required, names(si)), collapse = ", ")))
  }
})

test_that("get_step$step_indices has one row per year level and step", {
  expect_equal(nrow(step_gauss$step_indices),   n_years * length(get_terms(glm_gauss)))
  expect_equal(nrow(step_poisson$step_indices), n_years * length(get_terms(glm_poisson)))
  expect_equal(nrow(step_binom$step_indices),   n_years * length(get_terms(glm_binom)))
})

test_that("get_step$step_indices has one Model level for each non-intercept term", {
  terms_g <- get_terms(glm_gauss)
  si <- step_gauss$step_indices
  # The first step is the first term itself; later steps are labelled '+ term'
  step_labels <- c(terms_g[1], paste("+", terms_g[-1]))
  expect_equal(levels(si$Model), step_labels)
  expect_true(all(step_labels %in% as.character(si$Model)))
})

test_that("get_step$step_indices has every year level in every step", {
  si <- step_gauss$step_indices
  for (lab in levels(si$Model)) {
    expect_equal(sort(as.character(si$level[si$Model == lab])),
                 sort(as.character(levels(test_df$year))))
  }
})

test_that("get_step final step reproduces the standardised index of get_index", {
  # Tolerance covers the independent coefficient draws in the two calls
  si <- step_gauss$step_indices
  last <- si[si$Model == levels(si$Model)[nlevels(si$Model)], ]
  expect_equal(last$mean, std_scaled(idx_gauss)$mean, tolerance = 0.05)
})

test_that("get_step column structure is consistent across glm_gauss and glm_poisson", {
  base_cols <- c("Model", "Index", "level", "mean", "Lower", "Upper")
  for (out in list(step_gauss, step_poisson)) {
    si <- out$step_indices
    expect_true(all(base_cols %in% names(si)))
  }
})

test_that("get_step step_summary r2Dev is non-decreasing (adding terms improves fit)", {
  # cumulative r2Dev should be non-decreasing (each term adds explanatory power)
  for (out in list(step_gauss, step_poisson)) {
    r2_cumsum <- cumsum(replace(out$step_summary$r2Dev_delta,
                                is.na(out$step_summary$r2Dev_delta), 0))
    expect_true(all(diff(r2_cumsum) >= -1e-6))
  }
})


# ===========================================================================
# Error handling
# ===========================================================================

test_that("get_unstandardised errors for unsupported model class", {
  lm_fit <- lm(log(catch) ~ year + month, data = test_df)
  expect_error(get_unstandardised(lm_fit))
})

test_that("get_index errors for unsupported model class", {
  lm_fit <- lm(log(catch) ~ year + month, data = test_df)
  expect_error(get_index(lm_fit))
})

test_that("get_step errors for unsupported model class", {
  lm_fit <- lm(log(catch) ~ year + month, data = test_df)
  expect_error(get_step(lm_fit))
})


# ===========================================================================
# sdmTMB year handling
# ===========================================================================

test_that("match_year_type restores the model's factor year type for sdmTMB draws", {
  # sdmTMB::get_index_sims() returns the time column as numeric (factor labels
  # converted to numbers); get_unstandardised() keeps the factor. They must
  # share a type for the join in get_index().
  yrs <- factor(2001:2003)
  out <- Ginflu:::match_year_type(c(2002, 2001, 2003), yrs)
  expect_true(is.factor(out))
  expect_equal(levels(out), levels(yrs))
  expect_equal(as.character(out), c("2002", "2001", "2003"))
  # a numeric year is left alone
  expect_equal(Ginflu:::match_year_type(c(2001, 2002), c(2001, 2002)), c(2001, 2002))
})


# ===========================================================================
# sdmTMB: delta-lognormal model on a prediction grid
# ===========================================================================

# Slow (about a minute: model fit plus 1000 simulation draws per component), so
# skipped on CRAN. The model is simulated with enough spatial locations for the
# SPDE mesh to give a converged fit.
sdm_setup <- function() {
  set.seed(1)
  n <- 4000; ny <- 6; na <- 40
  area_coords <- data.frame(area = paste0("A", 1:na), X = runif(na, 0, 10), Y = runif(na, 0, 10))
  dat <- data.frame(
    fyear  = factor(sample(2001:(2000 + ny), n, TRUE)),
    area   = sample(area_coords$area, n, TRUE),
    vessel = factor(sample(paste0("v", 1:5), n, TRUE)),
    season = factor(sample(c("s", "w"), n, TRUE))
  ) |>
    dplyr::left_join(area_coords, by = "area")
  mu <- 0.2 * as.integer(dat$fyear) + 0.3 * as.integer(dat$vessel) / 5 + 0.1 * dat$X
  dat$catch <- ifelse(
    runif(n) < plogis(-0.2 + 0.3 * as.integer(dat$fyear) / 3 + 0.1 * dat$Y),
    exp(mu + rnorm(n, 0, 0.4) + sin(dat$X / 3) * 0.5), 0
  )
  mesh <- sdmTMB::make_mesh(dat, xy_cols = c("X", "Y"), cutoff = 1.5)
  pred_grid <- merge(area_coords[, c("X", "Y")], data.frame(fyear = factor(2001:(2000 + ny)))) |>
    dplyr::left_join(
      dat |>
        dplyr::group_by(X, Y) |>
        dplyr::summarise(vessel = names(sort(-table(vessel)))[1],
                         season = names(sort(-table(season)))[1], .groups = "drop"),
      by = c("X", "Y")
    )
  pred_grid$vessel <- factor(pred_grid$vessel, levels = levels(dat$vessel))
  pred_grid$season <- factor(pred_grid$season, levels = levels(dat$season))
  fit <- suppressWarnings(sdmTMB::sdmTMB(
    catch ~ fyear + vessel + season, data = dat, mesh = mesh,
    family = sdmTMB::delta_lognormal(), spatial = "on", spatiotemporal = "off", time = "fyear"
  ))
  list(fit = fit, pred_grid = pred_grid, ny = ny)
}

test_that("get_index and get_step work for a delta sdmTMB model and agree with plug-in predictions", {
  skip_on_cran()
  skip_if_not_installed("sdmTMB")

  s <- sdm_setup()
  fit <- s$fit; pg <- s$pred_grid; ny <- s$ny
  scaled <- function(v) v / exp(mean(log(v)))

  idx <- suppressMessages(suppressWarnings(get_index(fit, pred_grid = pg)))

  # Three components, each with one standardised scaled value per year
  expect_setequal(unique(idx$Index), c("Binomial", "Positive", "Combined"))
  expect_true(is.factor(idx$level))
  expect_equal(levels(idx$level), levels(pg$fyear))
  for (component in c("Binomial", "Positive", "Combined")) {
    expect_equal(sum(idx$Index == component & idx$is_stan %in% TRUE & idx$is_scaled %in% TRUE), ny)
  }

  # Plug-in reference: yearly mean of the fitted response over the grid. The
  # standardised scaled series should agree to within simulation error.
  p_bin <- suppressWarnings(predict(fit, newdata = pg, model = 1, type = "response")$est)
  p_pos <- suppressWarnings(predict(fit, newdata = pg, model = 2, type = "response")$est)
  p_all <- suppressWarnings(predict(fit, newdata = pg, type = "response")$est)
  ref <- list(Binomial = tapply(p_bin, pg$fyear, mean),
              Positive = tapply(p_pos, pg$fyear, mean),
              Combined = tapply(p_all, pg$fyear, mean))
  for (component in names(ref)) {
    est <- idx$mean[idx$Index == component & idx$is_stan %in% TRUE & idx$is_scaled %in% TRUE]
    expect_equal(est, as.numeric(scaled(ref[[component]])), tolerance = 0.01,
                 info = component)
  }

  # get_step: the spatial field is the final step, for both components
  for (predictor in 1:2) {
    st <- suppressMessages(suppressWarnings(get_step(fit, pred_grid = pg, predictor = predictor)))
    expect_named(st, c("step_indices", "step_summary"), ignore.order = TRUE)
    expect_equal(levels(st$step_indices$Model), c("fyear", "+ vessel", "+ season", "+ spatial"))
    # one row per year, step and index component (Binomial, Positive, Combined)
    expect_setequal(unique(st$step_indices$Index), c("Binomial", "Positive", "Combined"))
    expect_equal(nrow(st$step_indices), ny * 4 * 3)
  }
})


# ===========================================================================
# Year effects with a very high variance are dropped from the draws (GLM path)
# ===========================================================================

set.seed(7)
deg_df <- data.frame(
  year  = factor(rep(2001:2006, each = 40)),
  month = factor(rep(c("A", "B"), times = 120))
)
deg_df$present <- rbinom(nrow(deg_df), 1, 0.6)
deg_df$present[deg_df$year == "2006"] <- 1             # all positive: separation
deg_df$catch   <- exp(rnorm(nrow(deg_df), 1 + 0.1 * as.numeric(deg_df$year), 0.3))
deg_pos   <- deg_df[deg_df$present == 1, ]
deg_binom <- eval(bquote(glm(present ~ year + month, data = .(deg_df), family = binomial())))
deg_posm  <- eval(bquote(glm(log(catch) ~ year + month, data = .(deg_pos), family = gaussian())))
gi <- function(...) suppressMessages(suppressWarnings(get_index(..., format = "wide")))

test_that("a year effect with very high variance is dropped from the occurrence draws, without a refit", {
  expect_gt(sqrt(diag(vcov(deg_binom)))[["year2006"]], 5)
  set.seed(1)
  w <- gi(deg_posm, hurdle_fit = deg_binom)
  expect_true("variance_estimable" %in% names(w))
  flagged <- paste(w$Index, w$level)[!w$variance_estimable]
  expect_setequal(flagged, c("Binomial 2006", "Combined 2006"))
  # no standardised occurrence index for the dropped year, the other years are finite
  b <- w[w$Index == "Binomial", ]
  expect_true(is.na(b$stan[b$level == "2006"]))
  expect_true(all(is.finite(b$stan[b$level != "2006"])))
  # the combined index takes the positive value (multiplied by 1)
  expect_equal(w$stan_unscaled[w$Index == "Combined" & w$level == "2006"],
               w$stan_unscaled[w$Index == "Positive" & w$level == "2006"])
  expect_false(anyNA(w$stan[w$Index == "Combined"]))
  expect_true(all(w$variance_estimable[w$Index == "Positive"]))
})

test_that("the model and its data are not changed", {
  n0 <- nrow(deg_binom$data); co <- coef(deg_binom)
  set.seed(1); invisible(gi(deg_posm, hurdle_fit = deg_binom))
  expect_equal(nrow(deg_binom$data), n0)
  expect_equal(coef(deg_binom), co)
})

test_that("get_index with a poorly estimated year does not fail for any seed", {
  ok <- vapply(1:20, function(s) { set.seed(s)
    !inherits(try(gi(deg_posm, hurdle_fit = deg_binom), silent = TRUE), "try-error") }, TRUE)
  expect_true(all(ok))
})

test_that("max_se = NULL drops nothing", {
  set.seed(1); a <- gi(glm_binom)
  set.seed(1); b <- gi(glm_binom, max_se = NULL)
  expect_equal(a, b)
  expect_true(all(a$variance_estimable))
})

test_that("an indeterminate year effect in the positive model is dropped", {
  pos2 <- deg_pos
  pos2$year2 <- pos2$year
  # a year with a single record: its effect has a very high variance relative to the others
  keep <- c(which(pos2$year != "2003"), which(pos2$year == "2003")[1])
  pm <- eval(bquote(glm(log(catch) ~ year + month, data = .(pos2[keep, ]), family = gaussian())))
  skip_if(sqrt(diag(vcov(pm)))[["year2003"]] <= 0.2, "effect not noisy enough")
  set.seed(1)
  w <- gi(pm, max_se = 0.2)
  expect_false(w$variance_estimable[w$Index == "Positive" & w$level == "2003"])
  expect_true(is.na(w$stan[w$Index == "Positive" & w$level == "2003"]))
  expect_true(all(is.finite(w$stan[w$Index == "Positive" & w$level != "2003"])))
})

test_that("indices without a poorly estimated year are all flagged estimable", {
  set.seed(1)
  idx <- suppressWarnings(get_index(glm_binom))
  expect_true(all(idx$variance_estimable))
})

test_that("variance_caveat names the year and series, in red, only where flagged", {
  set.seed(1)
  idx <- suppressMessages(suppressWarnings(get_index(deg_posm, hurdle_fit = deg_binom)))
  txt <- variance_caveat(idx, series = "ABC 1 test")
  expect_match(txt, "For year 2006 in series ABC 1 test, the variance was not estimable", fixed = TRUE)
  expect_match(txt, "underestimates the true variance", fixed = TRUE)
  expect_match(txt, "color:red", fixed = TRUE)
  expect_match(variance_caveat(idx, series = "ABC 1 test", format = "latex"), "\\textcolor{red}{", fixed = TRUE)
  expect_false(grepl("<span|textcolor", variance_caveat(idx, series = "ABC 1 test", format = "plain")))
  # the occurrence plot has no standardised value for the year
  expect_match(variance_caveat(idx, series = "ABC 1 test", component = "Binomial"), "not plotted", fixed = TRUE)
  expect_identical(variance_caveat(idx, component = "Positive"), "")
  expect_identical(variance_caveat(idx[, setdiff(names(idx), "variance_estimable")]), "")
  expect_identical(variance_caveat(NULL), "")
})
