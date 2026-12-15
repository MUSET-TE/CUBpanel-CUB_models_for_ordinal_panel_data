## Data preparation, descriptive decompositions and the pre-fit
## dispersion diagnostic.

#' Additive between-within variance decomposition
#'
#' @param y numeric response.
#' @param gi respondent identifier.
#' @return A named numeric vector: total, between and within variance
#'   (summing exactly), the two mean squares, moment estimates of the
#'   variance components, a descriptive intraclass correlation and the
#'   between and within shares.
#' @export
cub_decomp <- function(y, gi) {
  gi <- as.integer(factor(gi)); n <- length(y); N <- max(gi)
  mb <- stats::ave(y, gi); gm <- mean(y)
  SSb <- sum((mb - gm)^2); SSw <- sum((y - mb)^2); SSt <- SSb + SSw
  MSb <- SSb / max(N - 1L, 1L); MSw <- SSw / max(n - N, 1L)
  s2u <- max((MSb - MSw) / (n / N), 0)
  c(total = SSt / (n - 1), between = SSb / (n - 1), within = SSw / (n - 1),
    MS_between = MSb, MS_within = MSw, sigma2_u = s2u, sigma2_e = MSw,
    icc = if (s2u + MSw > 0) s2u / (s2u + MSw) else 0,
    between_share = SSb / SSt, within_share = SSw / SSt)
}

## Fraction of a covariate's total sum of squares that survives
## subtraction of its respondent mean.  Exactly zero for time-invariant
## covariates; the Mundlak block is selected on this quantity.
cub_wshare <- function(x, gi) {
  if (is.factor(x) || is.character(x)) x <- as.numeric(as.integer(as.factor(x)))
  SSt <- sum((x - mean(x))^2)
  if (SSt <= 0) 0 else sum((x - stats::ave(x, gi))^2) / SSt
}

## Ratings may arrive as integers, doubles, characters or factors (shiny
## converts character columns to factors).  as.integer() on a factor
## returns level CODES, which coincide with the ratings only when every
## category is observed; go through the labels instead.
.as_rating <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  y <- suppressWarnings(as.numeric(x))
  if (any(is.na(y) & !is.na(x)))
    stop("the response contains values that are not numbers")
  if (any(abs(y - round(y)) > 1e-8, na.rm = TRUE))
    stop("the response contains non-integer values")
  as.integer(round(y))
}

## The two lagged features of Section 2.4, eq. (7), uncentred.  Both the
## estimation design, the initial-condition block, the simulation design
## and the memory profile call these two functions, so that a single
## definition is used everywhere.
CUB_EPS <- 1e-6
.feat_f <- function(r, m, eps = CUB_EPS)
  stats::qlogis(pmin(pmax((r - 0.5) / m, eps), 1 - eps))
.feat_u <- function(r, m) abs(r - (m + 1) / 2) / ((m - 1) / 2)

#' Prepare a panel of ordinal ratings for estimation
#'
#' Sorts by respondent and wave, applies listwise deletion, reserves each
#' respondent's first observation as the initial condition, builds the two
#' lagged features from the previously OBSERVED rating, centres them and
#' stores the centring constants, and assembles the three design matrices
#' and the correlated-random-effects block.
#'
#' @param data a data frame in long format, one row per respondent-wave.
#' @param id,time,response names of the respondent, wave and rating columns.
#' @param m number of scale categories.  Resolved from \code{max(response)}
#'   when \code{NULL}, with a warning naming the resolved value and the
#'   observed support, because the two can differ.
#' @param feeling,uncertainty,shelter one-sided formulas for the three
#'   logistic predictors.  \code{~ 1} gives an intercept-only equation.
#' @param shelter_cat the refuge category, declared by the analyst.  There
#'   is no default: choosing it by maximising the likelihood over the
#'   \code{m} candidates leaves no admissible reference distribution for
#'   the tests that follow.
#' @param cre construction of the correlated-random-effects block:
#'   \code{"wooldridge"} (Mundlak means plus the initial rating) or
#'   \code{"mundlak"} (means of the lagged features).
#' @param random respondent effects in \code{"both"} the feeling and the
#'   uncertainty equations (correlated, bivariate quadrature) or in the
#'   \code{"feeling"} equation only (univariate quadrature).  With one or
#'   two estimation rows per respondent the uncertainty effect is often not
#'   identified; see the frontier flags of \code{\link{cubpanel_analyse}}.
#' @param drop_gaps drop rows whose previous observation is not from the
#'   immediately preceding wave.
#' @return An object of class \code{"cub_data"}: a list holding the
#'   response, design matrices, panel bookkeeping and descriptive tables.
#' @examples
#' d <- cub_sim_panelB(N = 60, Tn = 4)
#' D <- cub_prepare(d, shelter_cat = 4)
#' D
#' @export
cub_prepare <- function(data, id = "Respondent", time = "Period",
                        response = "Response", m = NULL,
                        feeling     = ~ 1,
                        uncertainty = ~ 1,
                        shelter     = ~ 1,
                        shelter_cat = NULL,
                        cre = c("wooldridge", "mundlak"),
                        random = c("both", "feeling"),
                        drop_gaps = TRUE) {

  cre <- match.arg(cre)
  random <- match.arg(random)
  data <- as.data.frame(data)
  cov_vars <- unique(c(all.vars(feeling), all.vars(uncertainty),
                       all.vars(shelter)))
  vars <- unique(c(id, time, response, cov_vars))
  miss <- setdiff(vars, names(data))
  if (length(miss))
    stop("columns absent from the data: ", paste(miss, collapse = ", "))

  d  <- data[, vars, drop = FALSE]
  n0 <- nrow(d)
  d  <- d[stats::complete.cases(d), , drop = FALSE]
  n_del <- n0 - nrow(d)
  if (!nrow(d)) stop("no complete cases remain after listwise deletion")

  d <- d[order(d[[id]], d[[time]]), , drop = FALSE]
  y <- .as_rating(d[[response]])
  m_res <- max(y)
  if (is.null(m)) {
    m <- m_res
    warning(sprintf(paste0("m was not supplied and has been resolved from the ",
                           "data as m = %d; observed support {%s}.  Declare m ",
                           "if the scale has more categories than were used."),
                    m, paste(sort(unique(y)), collapse = ",")), call. = FALSE)
  } else m <- as.integer(m)
  if (min(y) == 0L)
    stop("the response contains 0: ratings must be coded 1..m.  If the scale ",
         "is coded 0..m-1, add 1 to the response column before calling ",
         "cub_prepare().")
  if (min(y) < 1L || max(y) > m)
    stop(sprintf("the response must lie in 1..m; observed range is %d..%d with m = %d",
                 min(y), max(y), m))
  if (is.null(shelter_cat))
    stop("a shelter component requires shelter_cat to be declared explicitly")
  shelter_cat <- as.integer(shelter_cat)
  if (m < 5L)
    stop("identification: m >= 5 is required when a shelter component is present")
  if (!(shelter_cat %in% seq_len(m)))
    stop("shelter_cat lies outside the scale")

  gi0 <- as.integer(factor(d[[id]]))
  wv  <- as.integer(factor(d[[time]], levels = sort(unique(d[[time]]))))
  wv_lab <- as.character(d[[time]])
  Ti0 <- as.integer(table(gi0)); maxT <- max(Ti0)
  first <- !duplicated(gi0)
  if (any(duplicated(cbind(gi0, wv))))
    stop("some respondents have more than one row in the same wave")

  prev <- c(NA_integer_, y[-length(y)]);  prev[first] <- NA_integer_
  pw   <- c(NA_integer_, wv[-length(wv)]); pw[first]  <- NA_integer_
  gap  <- !first & (wv - pw) != 1L
  n_gap <- sum(gap)
  keep <- !first & !(drop_gaps & gap)
  if (sum(keep) < 2L)
    stop("too few estimation rows remain after reserving the initial condition")

  y_first <- y[first]
  subj <- sort(unique(gi0[keep]))
  gi   <- match(gi0[keep], subj)
  y1s  <- y_first[subj]
  N    <- length(subj)
  if (N < 2L) stop("fewer than two respondents have T_i >= 2")

  lf_raw <- .feat_f(prev[keep], m)                 # logit plotting position
  lu_raw <- .feat_u(prev[keep], m)                 # eccentricity
  c_lf <- mean(lf_raw); c_lu <- mean(lu_raw)
  lf <- lf_raw - c_lf; lu <- lu_raw - c_lu
  if1 <- .feat_f(y1s, m)[gi]; if1 <- if1 - mean(if1)
  iu1 <- .feat_u(y1s, m)[gi]; iu1 <- iu1 - mean(iu1)

  dk <- d[keep, , drop = FALSE]
  for (v in cov_vars) if (is.character(dk[[v]])) dk[[v]] <- factor(dk[[v]])

  mm <- function(f) {
    M <- stats::model.matrix(f, data = dk)
    attr(M, "assign") <- NULL; attr(M, "contrasts") <- NULL
    M
  }
  Xb <- mm(feeling); Wb <- mm(uncertainty); Z <- mm(shelter)
  Xl <- cbind(lag_f = lf); Wl <- cbind(lag_u = lu)
  for (M in list(Xb, Wb, Z))
    if (qr(M)$rank < ncol(M))
      stop("a design matrix is rank deficient: check the formulas for ",
           "collinear or constant covariates")

  ## Mundlak means only for covariates with within-respondent variation:
  ## a time-invariant covariate's mean is collinear with the covariate.
  mk_cre <- function(M, initcol, initname) {
    cand <- setdiff(colnames(M), "(Intercept)")
    sel  <- cand[vapply(cand, function(cc) cub_wshare(M[, cc], gi) > 0.01, TRUE)]
    O <- NULL
    if (length(sel)) {
      O <- vapply(sel, function(cc) stats::ave(M[, cc], gi), numeric(nrow(M)))
      O <- as.matrix(O); colnames(O) <- paste0(sel, "_bar")
      O <- sweep(O, 2, colMeans(O))
    }
    E <- matrix(initcol - mean(initcol), ncol = 1,
                dimnames = list(NULL, initname))
    cbind(O, E)
  }
  if (identical(cre, "wooldridge")) {
    Xm <- mk_cre(Xb, if1, "y1_f"); Wm <- mk_cre(Wb, iu1, "y1_u")
  } else {
    Xm <- mk_cre(Xb, stats::ave(lf, gi), "lag_f_bar")
    Wm <- mk_cre(Wb, stats::ave(lu, gi), "lag_u_bar")
  }
  bar <- function(M) grep("_bar$", colnames(M), value = TRUE)

  wave_est <- wv_lab[keep]
  tab_wave <- prop.table(table(Wave = wave_est,
                               Category = factor(y[keep], levels = seq_len(m))), 1)
  prev_est <- prev[keep]
  tab_trans <- table(From = factor(prev_est, levels = seq_len(m)),
                     To   = factor(y[keep],  levels = seq_len(m)))
  est_T <- as.integer(table(gi))

  out <- list(
    y = as.integer(y[keep]), gi = gi, wave = wave_est,
    wave_idx = wv[keep], n = sum(keep), N = N, m = m, m_resolved = m_res,
    cs = shelter_cat, subj = subj, re_dims = if (random == "both") 2L else 1L,
    Xb = Xb, Xl = Xl, Wb = Wb, Wl = Wl, Z = Z, Xm = Xm, Wm = Wm,
    ctr = c(lag_f = c_lf, lag_u = c_lu),
    cre = list(mode = cre,
               xbar = bar(Xm), xinit = setdiff(colnames(Xm), bar(Xm)),
               wbar = bar(Wm), winit = setdiff(colnames(Wm), bar(Wm))),
    formulas = list(feeling = feeling, uncertainty = uncertainty,
                    shelter = shelter),
    roles = c(id = id, time = time, response = response),
    info = list(n_raw = n0, n_del = n_del, Ti = Ti0,
                balanced = length(unique(Ti0)) == 1L,
                minT = min(Ti0), maxT = maxT,
                lag_ok = maxT >= 3L, oos_ok = min(Ti0) >= 3L,
                n_gap = n_gap, rows_est = sum(keep),
                est_rows_per_resp = table(est_T),
                single_row_share = mean(est_T == 1L),
                support = sort(unique(y[keep])),
                unused = setdiff(seq_len(m), sort(unique(y[keep])))),
    wsh = vapply(cov_vars, function(v) cub_wshare(dk[[v]], gi), 0),
    tab_wave = tab_wave, tab_trans = tab_trans,
    hash = paste(sum(y[keep]), sum(keep), N, sep = "|"))
  class(out) <- "cub_data"
  out
}

#' @export
print.cub_data <- function(x, ...) {
  cat(sprintf("CUBpanel data: %d estimation rows, N = %d respondents, m = %d, shelter c = %d\n",
              x$n, x$N, x$m, x$cs))
  cat(sprintf("  waves per respondent %d..%d; lagged rungs %s; %.1f%% of respondents contribute one estimation row\n",
              x$info$minT, x$info$maxT,
              if (x$info$lag_ok) "available" else "unavailable",
              100 * x$info$single_row_share))
  cat(sprintf("  respondent effects: %s\n",
              if (x$re_dims == 2L) "feeling and uncertainty (correlated)"
              else "feeling only"))
  cat(sprintf("  feeling %s | uncertainty %s | shelter %s\n",
              deparse1(x$formulas$feeling), deparse1(x$formulas$uncertainty),
              deparse1(x$formulas$shelter)))
  invisible(x)
}

cub_subset <- function(D, keep) {
  for (nm in c("Xb", "Xl", "Wb", "Wl", "Z", "Xm", "Wm"))
    if (!is.null(D[[nm]])) D[[nm]] <- D[[nm]][keep, , drop = FALSE]
  g <- D$gi[keep]; subj <- sort(unique(g))
  D$gi <- match(g, subj); D$subj <- D$subj[subj]
  D$y <- D$y[keep]; D$wave <- D$wave[keep]; D$wave_idx <- D$wave_idx[keep]
  D$n <- length(D$y); D$N <- length(subj)
  D$hash <- paste(sum(D$y), D$n, D$N, sep = "|")
  D
}

#' Pre-fit dispersion diagnostic
#'
#' Both components that distinguish the mixture from its shifted-binomial
#' kernel can only add dispersion at a fixed conditional mean, so the
#' kernel variance \eqn{(\mu-1)(m-\mu)/(m-1)} is a floor on what the family
#' can represent.  The function compares the conditional residual variance
#' with that floor at the cost of one weighted least-squares solve.
#' \code{R < 1} predicts that no member of the family with positive mixing
#' weights can be optimal.
#'
#' @param D an object returned by \code{\link{cub_prepare}}.
#' @return A named numeric vector with the mean floor, the residual
#'   variance, their ratio \code{R} and companion quantities.
#' @export
cub_floor_diag <- function(D) {
  M <- D$Xb
  fit <- suppressWarnings(stats::glm.fit(
    M, (D$y - 1) / (D$m - 1), weights = rep(D$m - 1, D$n),
    family = stats::binomial()))
  pr <- stats::plogis(as.vector(M %*% fit$coefficients))
  mu <- 1 + (D$m - 1) * pr
  fl <- mean((mu - 1) * (D$m - mu) / (D$m - 1))
  rv <- sum((D$y - mu)^2) / max(D$n - ncol(M), 1L)
  dd <- cub_decomp(D$y, D$gi)
  c(floor = fl, resid_var = rv, R = rv / fl,
    MS_within = dd[["MS_within"]], R_within = dd[["MS_within"]] / fl,
    dist_cs = mean(abs(D$cs - mu)),
    ll_sb_glm = sum(stats::dbinom(D$y - 1L, D$m - 1L, pr, log = TRUE)))
}
