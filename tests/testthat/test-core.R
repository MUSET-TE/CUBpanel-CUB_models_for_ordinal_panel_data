small_panel <- function(N = 40, Tn = 4) {
  d <- cub_sim_panelB(N = N, Tn = Tn)
  cub_prepare(d, m = 7, feeling = CUB_SIM_FORMULAS$feeling,
              uncertainty = CUB_SIM_FORMULAS$uncertainty,
              shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = 4)
}

test_that("Gauss-Hermite rules integrate normal moments", {
  g <- cub_gh1(9)
  expect_equal(sum(g$w), 1, tolerance = 1e-12)
  expect_equal(sum(g$w * g$z^2), 1, tolerance = 1e-12)
  expect_equal(sum(g$w * g$z^4), 3, tolerance = 1e-10)
  G <- cub_gh2(7)
  expect_equal(sum(G$w * G$z1 * G$z2), 0, tolerance = 1e-12)
})

test_that("cub_prepare validates its input", {
  d <- cub_sim_panelB(N = 20, Tn = 3)
  expect_error(cub_prepare(d, m = 7), "shelter_cat")
  expect_error(cub_prepare(d, m = 7, shelter_cat = 9), "outside the scale")
  expect_error(cub_prepare(d, m = 7, feeling = ~ NotThere, shelter_cat = 4), "absent")
})

test_that("a factor response is read by its labels, not its codes", {
  d <- cub_sim_panelB(N = 30, Tn = 3)
  D1 <- cub_prepare(d, m = 7, shelter_cat = 4)
  d$Response <- factor(d$Response, levels = c(7, 1:6))
  D2 <- cub_prepare(d, m = 7, shelter_cat = 4)
  expect_identical(D1$y, D2$y)
})

test_that("the implementation passes its own gates", {
  D <- small_panel()
  ck <- cub_self_checks(D, Q = 7, Qcheck = c(5, 7, 9))
  expect_true(ck$ok)
})

test_that("the shifted-binomial rung reproduces glm.fit", {
  D <- small_panel()
  f <- cub_fit(D, "SB")
  expect_true(f$ok)
  expect_equal(f$ll, cub_floor_diag(D)[["ll_sb_glm"]], tolerance = 1e-6)
})

test_that("nested rungs never lose likelihood", {
  D <- small_panel()
  f0 <- cub_fit(D, "0", Q = 7)
  fr <- CUBpanel:::cub_fit_rung(D, "RE", "RE", list(`0` = f0), "0", Q = 7)
  expect_gte(fr$ll, f0$ll - 1e-6)
})

test_that("exported functions leave the caller's RNG state alone", {
  set.seed(1); a <- runif(1)
  set.seed(1); invisible(cub_sim_panelB(N = 10, Tn = 3)); b <- runif(1)
  expect_identical(a, b)
})

test_that("a deadline stops the optimiser and the fit is not certified", {
  D <- small_panel()
  f <- cub_fit(D, "RE", Q = 7, deadline = Sys.time() - 1)
  expect_true(f$timed_out)
  expect_false(f$ok)
})

test_that("the feeling-only specification has a correct analytic gradient", {
  d <- cub_sim_panelB(N = 40, Tn = 4)
  D <- cub_prepare(d, m = 7, feeling = CUB_SIM_FORMULAS$feeling,
                   uncertainty = CUB_SIM_FORMULAS$uncertainty,
                   shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = 4,
                   random = "feeling")
  co <- cub_core(D, "RE-LAG")
  expect_identical(tail(co$nms, 1), "log.L11")
  th <- c(CUBpanel:::cub_em_pooled(co), log(0.6))
  g <- co$ev(th, 9)$grad
  gn <- vapply(seq_along(th), function(i) {
    h <- 1e-5 * max(abs(th[i]), 1); e <- numeric(length(th)); e[i] <- h
    (co$ev(th + e, 9, grad = FALSE)$nll - co$ev(th - e, 9, grad = FALSE)$nll) / (2 * h)
  }, 0)
  expect_lt(max(abs(g - gn) / pmax(abs(gn), 1)), 1e-6)
  sc <- co$ev(th, 9, scores = TRUE)$scores
  expect_equal(-colSums(sc), g, tolerance = 1e-9)
})

test_that("lag features follow eq. (7) of the manuscript", {
  m <- 7
  expect_equal(CUBpanel:::.feat_f(1:m, m), qlogis(((1:m) - 0.5) / m))
  expect_equal(CUBpanel:::.feat_u(c(1, 4, 7), m), c(1, 0, 1))
})

test_that("rungs fitted to different samples are refused", {
  D <- small_panel()
  f1 <- cub_fit(D, "SB")
  D2 <- CUBpanel:::cub_subset(D, D$gi > 1)
  f2 <- cub_fit(D2, "SB")
  expect_error(CUBpanel:::cub_compare(list(a = f1, b = f2)), "different")
})

test_that("a 0-based rating scale is refused with a clear message", {
  d <- cub_sim_panelB(N = 20, Tn = 3)
  d$Response <- d$Response - 1L
  expect_error(cub_prepare(d, m = 7, shelter_cat = 4), "coded 1..m")
})

test_that("a profile at the variance boundary is one-sided and closed at zero", {
  dA <- cub_sim_panelA()
  D <- cub_prepare(dA, m = 7, feeling = CUB_SIM_FORMULAS$feeling,
                   uncertainty = CUB_SIM_FORMULAS$uncertainty,
                   shelter = CUB_SIM_FORMULAS$shelter, shelter_cat = 7)
  f0 <- cub_fit(D, "0", Q = 7)
  fr <- CUBpanel:::cub_fit_rung(D, "RE", "RE", list(`0` = f0), "0", Q = 7)
  skip_if(!any(grepl("sigma_1 -> 0", fr$boundary_nat)))
  p <- cub_profile_s1(fr, budget = 60)
  expect_true(p$at_boundary)
  expect_equal(p$lo, 0)
})
