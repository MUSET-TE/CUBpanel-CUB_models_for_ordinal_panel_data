## utils_parse.R -- read numbers back from a CUBpanel 0.9.2 report

coef_block <- function(rep, rung) {
  h <- which(trimws(rep) == paste0("-- ", rung, " --"))
  if (!length(h)) return(NULL)
  i <- h[1] + 2; rows <- list()
  while (i <= length(rep) && grepl("^(xi|ups|del|log\\.L|L21|sigma|rho_12)", rep[i])) {
    p <- strsplit(trimws(rep[i]), "\\s+")[[1]]
    rows[[p[1]]] <- suppressWarnings(c(est = as.numeric(p[2]), se = as.numeric(p[3])))
    i <- i + 1
  }
  rows
}
parse_battery <- function(rep) {
  i <- grep("^== Test battery", rep); if (!length(i)) return(NULL)
  b1 <- integer(0); k <- i + 2
  while (k <= length(rep) && nzchar(trimws(rep[k])) && !grepl("^\\s+p\\s", rep[k]) &&
         !grepl("^\\s*p\\s+note|^\\s+p$", rep[k])) { b1 <- c(b1, k); k <- k + 1 }
  hyp <- trimws(substr(rep[b1], 1, regexpr("(chi|nominal)", rep[b1]) - 1))
  stat <- sapply(rep[b1], function(l) { v <- suppressWarnings(as.numeric(strsplit(trimws(l), "\\s+")[[1]]))
                                        v <- v[!is.na(v)]; if (length(v)) v[length(v) - (length(v) >= 2)] else NA })
  df <- sapply(rep[b1], function(l) { t <- strsplit(trimws(l), "\\s+")[[1]]; suppressWarnings(as.numeric(t[length(t)])) })
  ## second block: p values, same order
  j <- grep("^\\s+p(\\s|$)", rep[(max(b1)):(max(b1) + 3)]) + max(b1) - 1
  pv <- rep(NA_real_, length(b1))
  if (length(j)) {
    pl <- rep[(j[1] + 1):(j[1] + length(b1))]
    pv <- sapply(pl, function(l) { t <- strsplit(trimws(l), "\\s+")[[1]]
                                   if (!length(t) || !nzchar(t[1])) NA else suppressWarnings(as.numeric(sub("^<", "", t[1]))) })
  }
  data.frame(hyp = hyp, stat = unname(stat), df = unname(df), p = unname(pv), row.names = NULL)
}
