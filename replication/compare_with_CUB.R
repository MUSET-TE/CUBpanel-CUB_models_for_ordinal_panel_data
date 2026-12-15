## =====================================================================
## CUBpanel: An R and Shiny Application for Ordinal Panel Data
## Replication script for Section 3.2 and Table 3: agreement of
## CUBpanel(0) with GEM() of the CUB package on the pooled estimation
## rows of panel B.
##
## Requires: CUBpanel (>= 0.9.2), CUB and Formula (both from CRAN).
## Run time: about 3-4 minutes for the CUBpanel analysis of panel B and
## about 3 minutes for GEM().
## =====================================================================

suppressMessages({library("CUBpanel"); library("CUB")})

## ---- CUBpanel(0) on panel B ------------------------------------------
dB <- cub_sim_panelB()
DB <- cub_prepare(dB, id = "Respondent", time = "Period",
  response = "Response", m = 7, shelter_cat = 4,
  feeling     = ~ Gender + Experience + Inflation,
  uncertainty = ~ Education + Delivery_Speed + Customer_Service,
  shelter     = ~ Inflation)
## the CUBpanel(0) fit of the full analysis, as reported in Table 3
ctl <- cubpanel_control(rho_budget = 600, profile_budget = 600)
anB <- cubpanel_analyse(DB, control = ctl)
f0  <- anB$fits[["0"]]
cat("CUBpanel(0) log-likelihood:", format(f0$ll, nsmall = 3), "\n")
print(round(f0$th, 3))

## ---- CUB::GEM on the same rows -----------------------------------------
dat <- data.frame(y = DB$y)
Xb <- DB$Xb[, -1, drop = FALSE]; Wb <- DB$Wb[, -1, drop = FALSE]
Z  <- DB$Z[,  -1, drop = FALSE]
colnames(Xb) <- paste0("f_", make.names(colnames(Xb)))
colnames(Wb) <- paste0("u_", make.names(colnames(Wb)))
colnames(Z)  <- paste0("s_", make.names(colnames(Z)))
dat <- cbind(dat, Xb, Wb, Z)
## GEM formula: response ~ uncertainty (pi) | feeling (xi) | shelter (delta)
fml <- as.formula(paste("y ~", paste(colnames(Wb), collapse = " + "), "|",
                        paste(colnames(Xb), collapse = " + "), "|",
                        paste(colnames(Z),  collapse = " + ")))
t0 <- Sys.time()
g <- GEM(Formula::Formula(fml), family = "cub", shelter = DB$cs, data = dat,
         maxiter = 500, toler = 1e-6)
cat("GEM time:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
cat("GEM log-likelihood:", g$logLik, "\n")

## ---- side by side, CUB mapped to the CUBpanel parameterisation ----------
## upsilon = 1 - pi and phi = 1 - xi reverse the signs of the uncertainty
## and feeling coefficients; the shelter coefficients are unchanged.
cg <- coef(g); se <- sqrt(diag(vcov(g)))
p_u <- ncol(Wb) + 1L; p_f <- ncol(Xb) + 1L
sgn <- c(rep(-1, p_u), rep(-1, p_f), rep(1, length(cg) - p_u - p_f))
gem <- sgn * cg
## reorder CUB (pi | xi | delta) as CUBpanel (xi | ups | del)
ord <- c(p_u + seq_len(p_f), seq_len(p_u), (p_u + p_f + 1L):length(cg))
tab <- data.frame(parameter = names(f0$th),
                  CUBpanel = round(f0$th, 3),
                  CUB_GEM  = round(gem[ord], 3),
                  SE_GEM   = round(se[ord], 3), row.names = NULL)
print(tab)
write.csv(tab, "table3_CUB_comparison.csv", row.names = FALSE)
