## Panel generation, generating values, oracle theta and the empirical
## Bayes summary.

#' Formulas used by the simulated panels
#'
#' The three equations of the simulation design in the manuscript.
#' @format A list of three one-sided formulas.
#' @export
CUB_SIM_FORMULAS <- list(
  feeling     = ~ Gender + Experience + Inflation,
  uncertainty = ~ Education + Delivery_Speed + Customer_Service,
  shelter     = ~ Inflation)

.prepare_sim <- function(d, shelter_cat, m = 7L)
  cub_prepare(d, m = m, feeling = CUB_SIM_FORMULAS$feeling,
              uncertainty = CUB_SIM_FORMULAS$uncertainty,
              shelter = CUB_SIM_FORMULAS$shelter,
              shelter_cat = shelter_cat)

cub_sim_covariates <- function(N, Tn, seed) {
  .with_seed(seed, {
    gen <- factor(sample(c("Female", "Male"), N, TRUE),
                  levels = c("Female", "Male"))
    edu <- factor(sample(c("Low", "Medium", "High"), N, TRUE),
                  levels = c("Low", "Medium", "High"))
    cv <- function() rep(stats::rnorm(N), each = Tn) +
      stats::rnorm(N * Tn, 0, 1.05)
    data.frame(Respondent = rep(seq_len(N), each = Tn),
               Period = rep(seq_len(Tn), times = N),
               Gender = rep(gen, each = Tn), Education = rep(edu, each = Tn),
               Experience = cv(), Inflation = cv(),
               Delivery_Speed = cv(), Customer_Service = cv())
  })
}

#' Generating values of simulated panel B
#' @format A list with the coefficients of the three equations, the two
#'   lag coefficients and the covariance of the respondent effects.
#' @export
CUB_TRUTH_B <- list(
  beta = c("(Intercept)" = 0.00, "GenderMale" = 0.30,
           "Experience" = 0.25, "Inflation" = -0.20),
  rhof = 0.35,
  gam  = c("(Intercept)" = -0.50, "EducationMedium" = -0.30,
           "EducationHigh" = -0.60, "Delivery_Speed" = -0.35,
           "Customer_Service" = -0.30),
  rhou = -0.90,
  alp  = c("(Intercept)" = -1.50, "Inflation" = 0.40),
  s1 = 0.49, s2 = 0.36, rho12 = 0.50)

#' Simulated panels
#'
#' Panel B: all three components carry weight, the shelter sits at the
#' scale midpoint, the respondent effects are correlated and both lag
#' coefficients are non-zero.  Panel A: a conditionally under-dispersed
#' panel on which the mixture collapses onto the shifted binomial; the
#' calibration verifies the collapse rather than assuming it.
#'
#' @param N,Tn respondents and waves.
#' @param m scale categories.
#' @param cs shelter category.
#' @param seed,seed_cov seeds for the responses and for the covariates;
#'   the caller's RNG state is restored.
#' @param truth generating values (panel B).
#' @param nstart_pool,target_R calibration controls (panel A).
#' @return A long data frame with attributes \code{shelter_cat},
#'   \code{panel}, \code{formulas} and, for panel B, \code{truth} and the
#'   realised respondent effects \code{re}.
#' @examples
#' d <- cub_sim_panelB(N = 50, Tn = 4)
#' head(d)
#' @export
cub_sim_panelB <- function(N = 300L, Tn = 7L, m = 7L, cs = 4L,
                           seed = 20240701L, seed_cov = 20240101L,
                           truth = CUB_TRUTH_B) {
  tr <- truth
  d <- cub_sim_covariates(N, Tn, seed_cov)
  Y <- .with_seed(seed, {
    S <- matrix(c(tr$s1, tr$rho12 * sqrt(tr$s1 * tr$s2),
                  tr$rho12 * sqrt(tr$s1 * tr$s2), tr$s2), 2, 2)
    UV <- matrix(stats::rnorm(2 * N), N, 2) %*% chol(S)
    Xb <- cbind(1, as.integer(d$Gender) - 1L, d$Experience, d$Inflation)
    Wb <- cbind(1, as.integer(d$Education == "Medium"),
                as.integer(d$Education == "High"),
                d$Delivery_Speed, d$Customer_Service)
    Zb <- cbind(1, d$Inflation)
    lam0 <- as.vector(Xb %*% tr$beta); eta0 <- as.vector(Wb %*% tr$gam)
    del  <- stats::plogis(as.vector(Zb %*% tr$alp))
    ctr <- (m + 1) / 2; hw <- (m - 1) / 2
    Y <- matrix(NA_integer_, N, Tn); idx <- matrix(seq_len(N * Tn), Tn, N)
    for (t in seq_len(Tn)) {
      k <- idx[t, ]
      if (t == 1L) { lf <- 0; lu <- 0 } else {
        lf <- .feat_f(Y[, t - 1L], m); lu <- .feat_u(Y[, t - 1L], m)
      }
      lam <- lam0[k] + tr$rhof * lf + UV[, 1]
      eta <- eta0[k] + tr$rhou * lu + UV[, 2]
      up <- stats::plogis(eta)
      u1 <- stats::runif(N); u2 <- stats::runif(N)
      yb <- 1L + stats::rbinom(N, m - 1L, stats::plogis(lam))
      Y[, t] <- as.integer(ifelse(u1 < del[k], cs,
                                  ifelse(u2 < up,
                                         1L + floor(stats::runif(N) * m), yb)))
    }
    attr(Y, "re") <- UV
    Y
  })
  d$Response <- as.integer(as.vector(t(Y)))
  attr(d, "truth") <- tr; attr(d, "re") <- attr(Y, "re")
  attr(d, "shelter_cat") <- cs; attr(d, "panel") <- "B"
  attr(d, "formulas") <- CUB_SIM_FORMULAS
  d
}

#' @rdname cub_sim_panelB
#' @export
cub_sim_panelA <- function(N = 50L, Tn = 4L, m = 7L, cs = 7L,
                           seed_cov = 20240108L, nstart_pool = 3L,
                           target_R = 0.55) {
  d0 <- cub_sim_covariates(N, Tn, seed_cov)
  mu0 <- 4.30 + 0.90 * (as.integer(d0$Gender) - 1L) +
    0.35 * d0$Experience - 0.20 * d0$Inflation
  mkD <- function(y) {
    d <- d0; d$Response <- as.integer(y)
    .prepare_sim(d, cs, m)
  }
  cand <- list()
  for (se in c(0.80, 0.86, 0.92)) for (sd_ in 1:60) {
    y <- .with_seed(50000L + 100L * sd_ + round(se * 100),
                    pmin(pmax(round(mu0 + stats::rnorm(N * Tn, 0, se)), 1L), m))
    if (1L %in% y || !all(2:m %in% y)) next
    fd <- cub_floor_diag(mkD(y))
    if (!is.finite(fd[["R"]]) || fd[["R"]] > 0.85) next
    cand[[length(cand) + 1L]] <- list(
      y = y, se = se, seed = sd_, R = fd[["R"]],
      score = abs(fd[["R"]] - target_R))
  }
  if (!length(cand)) stop("cub_sim_panelA: no candidate met the criteria")
  ord <- order(vapply(cand, `[[`, 0, "score")); best <- NULL
  for (j in ord[seq_len(min(24L, length(ord)))]) {
    ca <- cand[[j]]; D <- mkD(ca$y)
    fsb <- try(cub_fit(D, "SB", nstart = 2L), silent = TRUE)
    f0  <- try(cub_fit(D, "0", nstart = nstart_pool), silent = TRUE)
    if (inherits(fsb, "try-error") || inherits(f0, "try-error")) next
    st <- f0$co$ev(f0$th, 1L, grad = FALSE, post = TRUE)$post
    ca$gap <- f0$ll - fsb$ll
    ca$max_ups <- max(st$ups); ca$max_del <- max(st$del)
    ca$pass <- (ca$gap < 1e-2 && ca$max_ups < 1e-2 && ca$max_del < 1e-2)
    if (is.null(best) || (ca$pass && !isTRUE(best$pass)) ||
        (isTRUE(ca$pass) == isTRUE(best$pass) && ca$gap < best$gap)) best <- ca
    if (isTRUE(best$pass)) break
  }
  if (is.null(best)) stop("cub_sim_panelA: no candidate could be fitted")
  d <- d0; d$Response <- as.integer(best$y)
  attr(d, "shelter_cat") <- cs; attr(d, "panel") <- "A"
  attr(d, "formulas") <- CUB_SIM_FORMULAS
  attr(d, "calibration") <- unlist(best[c("se", "seed", "R", "gap",
                                          "max_ups", "max_del", "pass")])
  d
}

## The estimator targets the CENTRED intercepts.  Omitting this adjustment
## would report a spurious intercept bias.
cub_truth_vector <- function(D, tr) {
  c("xi:(Intercept)"       = tr$beta[[1]] + tr$rhof * D$ctr[["lag_f"]],
    "xi:GenderMale"        = tr$beta[[2]],
    "xi:Experience"        = tr$beta[[3]],
    "xi:Inflation"         = tr$beta[[4]],
    "xi:lag_f"             = tr$rhof,
    "ups:(Intercept)"      = tr$gam[[1]] + tr$rhou * D$ctr[["lag_u"]],
    "ups:EducationMedium"  = tr$gam[[2]],
    "ups:EducationHigh"    = tr$gam[[3]],
    "ups:Delivery_Speed"   = tr$gam[[4]],
    "ups:Customer_Service" = tr$gam[[5]],
    "ups:lag_u"            = tr$rhou,
    "del:(Intercept)"      = tr$alp[[1]],
    "del:Inflation"        = tr$alp[[2]],
    "sigma2_1" = tr$s1, "sigma2_2" = tr$s2,
    "sigma_12" = tr$rho12 * sqrt(tr$s1 * tr$s2), "rho_12" = tr$rho12)
}

cub_theta_oracle <- function(D, tr, spec = "RE-LAG") {
  co <- cub_core(D, spec, TRUE); tv <- cub_truth_vector(D, tr)
  th <- rep(NA_real_, co$p); names(th) <- co$nms
  k <- intersect(co$nms, names(tv)); th[k] <- tv[k]
  s1 <- sqrt(tr$s1); s2 <- sqrt(tr$s2); r <- tr$rho12
  th["log.L11"] <- log(s1); th["L21"] <- r * s2
  th["log.L22"] <- log(s2 * sqrt(1 - r^2))
  if (any(is.na(th)))
    stop("cub_theta_oracle: uncovered parameters: ",
         paste(co$nms[is.na(th)], collapse = ", "))
  list(th = as.numeric(th), co = co)
}

cub_eb_summary <- function(co, th, Qpred = 31L, re_true = NULL) {
  E <- co$ev(th, Qpred, grad = FALSE, pred = TRUE, quant = TRUE)
  P <- E$post; PR <- E$pred
  out <- c(sd_u = stats::sd(P$Up), sd_v = stats::sd(P$Vp),
           cor_uv = if (stats::sd(P$Vp) > 0 && stats::sd(P$Up) > 0)
             stats::cor(P$Up, P$Vp) else NA_real_,
           cor_u_true = NA_real_, cor_v_true = NA_real_,
           cover_u = NA_real_, cover_v = NA_real_)
  if (!is.null(re_true)) {
    out[["cor_u_true"]] <- stats::cor(P$Up, re_true[, 1])
    out[["cor_v_true"]] <- stats::cor(P$Vp, re_true[, 2])
    out[["cover_u"]] <- mean(re_true[, 1] >= PR$Uq[, 1] &
                               re_true[, 1] <= PR$Uq[, 2])
    out[["cover_v"]] <- mean(re_true[, 2] >= PR$Vq[, 1] &
                               re_true[, 2] <= PR$Vq[, 2])
  }
  attr(out, "post") <- P; attr(out, "pred") <- PR
  out
}
