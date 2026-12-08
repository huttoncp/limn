## A discrete CRPS ends, in bounded time, however wide the predictive support.
## Each call runs under an elapsed-time limit, so a loop without end fails the
## test instead of hanging the suite.
within_seconds <- function(expr, s = 30) {
  setTimeLimit(elapsed = s, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  expr
}
## One row whose 30 draws are Poisson with mean 3, except one with mean `big`:
## a parameter draw far out in its tail.
one_far_draw <- function(big) {
  lmn_new_pred(test_dist_poisson(), list(mu = matrix(c(log(big), rep(log(3), 29)), 1L)))
}

test_that("a quantile past 2^53 is found, to the spacing of doubles there", {
  p <- one_far_draw(4e17)
  qhi <- lmn_draw_quantiles(p, 1L, 1 - 1e-6)
  k <- within_seconds(lmn_mix_qint(p, 1L, 1 - 1e-6, min(qhi), max(qhi)))
  ## F(k) >= 1 - 1e-6 needs the far draw's own CDF at k to be at least 1 - 3e-5:
  ## a little above its mean, by some multiples of its sd (6.3e8)
  expect_true(k > 4e17 && k < 4e17 + 1e10)
  expect_gte(as.numeric(lmn_mix(p, 1L, matrix(k), "p")), 1 - 1e-6)
  ## below 2^53 the quantile is still the exact integer
  p_small <- one_far_draw(4e6)
  q_small <- lmn_draw_quantiles(p_small, 1L, 1 - 1e-6)
  k_small <- lmn_mix_qint(p_small, 1L, 1 - 1e-6, min(q_small), max(q_small))
  expect_identical(k_small, round(k_small))
  expect_gte(as.numeric(lmn_mix(p_small, 1L, matrix(k_small), "p")), 1 - 1e-6)
  expect_lt(as.numeric(lmn_mix(p_small, 1L, matrix(k_small - 1), "p")), 1 - 1e-6)
})

test_that("a CRPS whose support reaches past 2^53 ends, and is flagged", {
  p <- one_far_draw(4e17)
  v <- within_seconds(lmn_crps_discrete(p, 3))
  expect_true(is.finite(v) && v > 0)
  expect_true(attr(v, "flagged"))
  ## Past about 54 the 29 near draws' CDF is 1 to rounding and the far draw's
  ## is 0 until near its mean, so the sum is about (1/30)^2 a point up to it
  expect_equal(as.numeric(v), 4e17 / 900, tolerance = 1e-2)
})

test_that("a run too long to sum term by term is bracketed, within its error estimate", {
  ## a support of a few thousand values, with both limits made small so that
  ## they act: the long runs are bracketed and the halving stops at once
  p <- test_pred(test_dist_nbinom(), m = log(3000), S = 60, spread = 0.05,
                 par = list(logsize = rep(log(20), 60)))
  y <- 2500
  lo <- min(lmn_draw_quantiles(p, 1L, 1e-12)); hi <- max(lmn_draw_quantiles(p, 1L, 1 - 1e-12))
  Fk <- lmn_mix_cdf_run(p, 1L, lo, hi - lo + 1)[1, ]; k <- lo:hi
  exact <- sum((Fk - (k >= y))^2)
  w <- within_seconds(lmn_crps_wide(p, 1L, y, lo, hi, max_exact = 2^5, max_nodes = 2^5))
  expect_lte(abs(w$estimate - exact), w$error_estimate)
  expect_identical(w$step, 2^ceiling(log2((hi - lo + 1) / 400)))   # it stopped at the first step
  expect_true(w$flagged)
  ## with the default limits the same row is as before: summed to 1e-6
  w0 <- lmn_crps_wide(p, 1L, y, lo, hi)
  expect_lte(abs(w0$estimate - exact), 1e-6 * exact)
  expect_false(w0$flagged)
})

test_that("a row stopped at the node cap has an error estimate that covers the exact sum", {
  ## the 12,000-wide row again, taken as wider than max_exact (2^12) and capped
  ## at 2^11 nodes, so that it stops after two halvings with its far tail and
  ## its bulk both between nodes: Richardson's estimate alone need not cover it
  p <- test_pred(test_dist_nbinom(), m = log(3000), S = 60, spread = 0.05,
                 par = list(logsize = rep(log(20), 60)))
  lo <- min(lmn_draw_quantiles(p, 1L, 1e-12)); hi <- max(lmn_draw_quantiles(p, 1L, 1 - 1e-12))
  Fk <- lmn_mix_cdf_run(p, 1L, lo, hi - lo + 1)[1, ]; k <- lo:hi
  for (y in c(500, 2500, 9000)) {
    exact <- sum((Fk - (k >= y))^2)
    w <- within_seconds(lmn_crps_wide(p, 1L, y, lo, hi, max_exact = 2^12, max_nodes = 2^11))
    expect_lte(abs(w$estimate - exact), w$error_estimate + 1e-9 * exact)
    expect_lte((hi - lo + 1) / w$step, 2^11)                     # no more nodes than the cap
  }
})

test_that("a row wider than 2^20 ends within the node cap, its error estimate covering the exact sum", {
  ## one far draw of mean 1.5e6 puts the support past 2^20 values; the exact
  ## sum over all of it is still within reach, for reference (its own rounding
  ## over 1.5 million terms is allowed for)
  p <- one_far_draw(1.5e6)
  y <- 3
  qhi <- lmn_draw_quantiles(p, 1L, 1 - 1e-6)
  khi <- lmn_mix_qint(p, 1L, 1 - 1e-6, min(qhi), max(qhi))
  expect_gt(khi + 1, 2^20)
  Fk <- lmn_mix_cdf_run(p, 1L, 0, khi + 1)[1, ]; k <- 0:khi
  exact <- sum((Fk - (k >= y))^2)
  w <- within_seconds(lmn_crps_wide(p, 1L, y, 0, khi))
  expect_lte(abs(w$estimate - exact), w$error_estimate + 1e-9 * exact)
  expect_lte((khi + 1) / w$step, 2^14)                           # no more nodes than the cap
})
