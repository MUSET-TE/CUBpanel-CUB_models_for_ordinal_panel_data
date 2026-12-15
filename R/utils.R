## Numerical utilities, Gauss-Hermite rules and formatting helpers.
## Nothing in this file is exported except the quadrature constructors.

.el <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))

.pl <- function(x) {
  d <- dim(x); r <- stats::plogis(x); if (!is.null(d)) dim(r) <- d; r
}
.pll <- function(x) {
  d <- dim(x); r <- stats::plogis(x, log.p = TRUE); if (!is.null(d)) dim(r) <- d; r
}
.lse  <- function(v) { mx <- max(v); mx + log(sum(exp(v - mx))) }
.rsum <- function(x, g) rowsum(as.matrix(x), g, reorder = TRUE)

## Evaluate `expr` with a fixed seed and restore the caller's RNG state,
## so that no exported function has a side effect on the global stream.
.with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(seed)
  expr
}

#' Format a p-value, flagging simulation-limited tails
#' @param p a p-value.
#' @param B number of simulation draws behind \code{p}, or \code{NA}.
#' @return A character string.
#' @keywords internal
#' @noRd
cub_pfmt <- function(p, B = NA_integer_) {
  if (length(p) != 1L || !is.finite(p)) return("NA")
  if (is.finite(B) && B > 0 && p <= 1 / (B + 1) + 1e-12)
    return(sprintf("< %.1e", 1 / (B + 1)))
  if (p < 1e-4) sprintf("%.3e", p) else sprintf("%.4g", p)
}
cub_ptex <- function(p) {
  if (!is.finite(p)) "---"
  else if (p < 1e-4) "$<10^{-4}$" else sprintf("$%.3f$", p)
}
cub_num <- function(x, d = 3) {
  if (!is.finite(x)) "---" else formatC(x, format = "f", digits = d)
}

#' Gauss-Hermite quadrature rules
#'
#' \code{cub_gh1} builds the \code{Q}-point rule for a standard normal
#' weight by the Golub-Welsch construction (eigen-decomposition of the
#' Jacobi matrix of the Hermite recursion; no tabulated values).
#' \code{cub_gh2} returns the \code{Q x Q} product rule for two independent
#' standard normals, cached by order.
#'
#' @param Q number of nodes per dimension.
#' @return \code{cub_gh1}: a list with nodes \code{z} and weights \code{w}
#'   summing to one.  \code{cub_gh2}: a list with \code{z1}, \code{z2},
#'   \code{w}, \code{lw} (log weights) and \code{Q}.
#' @examples
#' g <- cub_gh1(9)
#' sum(g$w * g$z^2)   # 1
#' @export
cub_gh1 <- function(Q) {
  Q <- as.integer(Q)
  if (Q < 1L) stop("Q must be a positive integer")
  if (Q == 1L) return(list(z = 0, w = 1))
  k <- seq_len(Q - 1L)
  J <- matrix(0, Q, Q)
  J[cbind(k, k + 1L)] <- sqrt(k / 2)
  J[cbind(k + 1L, k)] <- sqrt(k / 2)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = sqrt(2) * e$values[o],
       w = (e$vectors[1L, o]^2) / sum(e$vectors[1L, ]^2))
}

.GH_CACHE <- new.env(parent = emptyenv())

#' @rdname cub_gh1
#' @export
cub_gh2 <- function(Q) {
  key <- paste0("Q", Q)
  if (!is.null(.GH_CACHE[[key]])) return(.GH_CACHE[[key]])
  g <- cub_gh1(Q)
  w <- g$w / sum(g$w)
  o <- list(z1 = rep(g$z, each = Q), z2 = rep(g$z, times = Q),
            w  = rep(w, each = Q) * rep(w, times = Q), Q = Q)
  o$lw <- log(o$w)
  .GH_CACHE[[key]] <- o
  o
}
