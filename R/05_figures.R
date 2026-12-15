## 05_figures.R -- Figures 1-4 of the article, drawn from results/gss_report.txt
source("R/utils_parse.R")
rep <- readLines(if (file.exists("results/gss_report.txt")) "results/gss_report.txt" else
                 "results/gss_report_CUBpanel_0.9.2.txt")
dir.create("figures", showWarnings = FALSE)
nums <- function(l) suppressWarnings(as.numeric(strsplit(trimws(l), "\\s+")[[1]]))
after <- function(pat, k) { i <- grep(pat, rep)[1]; rep[i + k] }
BLUE <- "#257de0"; ORANGE <- "#f47230"; GREEN <- "#00b894"; INK <- "#222222"; GRID <- "#e5e5e5"
cats <- 1:7

## ---- data read from the report -------------------------------------------
w2  <- nums(after("^Relative frequencies by wave", 3))[-1]
w3  <- nums(after("^Relative frequencies by wave", 4))[-1]
Tm  <- t(sapply(3:9, function(k) nums(after("^Wave-to-wave transition counts", k))[-1]))
P   <- Tm / rowSums(Tm)
obs <- nums(sub("observed", "", grep("^observed", rep, value = TRUE)[1]))
fit <- nums(sub("fitted", "", grep("^fitted", rep, value = TRUE)[1]))
inc <- function(lbl) nums(sub(".*increments:", "", grep(lbl, rep, value = TRUE)[1]))
c1 <- inc("chain I  increments"); c2 <- inc("chain II increments")
mp <- t(sapply(1:7, function(k) nums(after("^ previous eccentricity", k))))
colnames(mp) <- c("prev", "ecc", "phi", "ups", "delta", "ER", "eval", "indec")
shelter <- nums(after("^ share_shelter", 1))
RL <- coef_block(rep, "CUBpanel(RE-LAG)"); CR <- coef_block(rep, "CUBpanel(CRE-LAG)")

base_par <- function() par(family = "serif", cex = 0.8, mgp = c(2.6, 0.6, 0), tcl = -0.3,
                           las = 1, bty = "l", col.axis = "#444444")

## ---- Figure 1 -------------------------------------------------------------
pdf("figures/fig1_data.pdf", width = 7, height = 3)
layout(matrix(1:2, 1), widths = c(1.15, 1)); base_par(); par(mar = c(3.5, 4.2, 3, 0.5))
b <- barplot(rbind(obs, fit), beside = TRUE, col = c(BLUE, ORANGE), border = "white",
             names.arg = cats, ylim = c(0, 0.22), ylab = "Relative frequency",
             xlab = "Y (7 = strongest support for redistribution)")
xm <- colMeans(b); points(xm, w2, pch = 21, bg = "white", col = INK); points(xm, w3, pch = 15, col = INK)
legend("top", inset = -0.2, xpd = TRUE, ncol = 2, bty = "n", cex = 0.85,
       legend = c("Observed", "Fitted, CRE-LAG", "Observed, wave 2", "Observed, wave 3"),
       fill = c(BLUE, ORANGE, NA, NA), border = c("white", "white", NA, NA),
       pch = c(NA, NA, 21, 15), pt.bg = "white")
par(mar = c(3.5, 3.5, 3, 1))
pal <- colorRampPalette(c("#f4f8fd", BLUE, "#0d3b73"))(100)
image(1:7, 1:7, t(P[7:1, ]), col = pal, zlim = c(0, 0.6), axes = FALSE,
      xlab = expression(Y[it]), ylab = expression(Y[i*","*t-1]))
axis(1, 1:7, tick = FALSE); axis(2, 1:7, labels = 7:1, tick = FALSE)
for (i in 1:7) for (j in 1:7) text(j, 8 - i, sub("^0", "", sprintf("%.2f", P[i, j])), cex = 0.6,
                                   col = if (P[i, j] > 0.33) "white" else INK)
mtext("(b) Transition proportions (rows sum to 1)", 3, 0.5, adj = 0, cex = 0.8)
dev.off()

## ---- Figure 2 -------------------------------------------------------------
pdf("figures/fig2_ladder.pdf", width = 5.2, height = 2.6)
base_par(); par(mar = c(2.5, 4.6, 2, 0.5))
v <- rbind(c(c1[2], c1[3], c1[4]), c(c2[3], c2[2], c2[4]))
b <- barplot(v, beside = TRUE, col = c(BLUE, ORANGE), border = "white", ylim = c(0, 1500),
             names.arg = c("Subject effects", "Lagged features", "CRE block"),
             ylab = "Log-likelihood gain")
text(b, v + 40, formatC(v, format = "f", digits = 1, big.mark = ","), cex = 0.75)
legend("top", bty = "n", ncol = 2, cex = 0.8, fill = c(BLUE, ORANGE), border = "white",
       legend = c("Chain I: heterogeneity first", "Chain II: dynamics first"))
dev.off()

## ---- Figure 3 -------------------------------------------------------------
rows <- list(c("Previous answer (lambda_phi)", "xi:lag_f", "xi:lag_f"),
             c("Initial answer", NA, "xi:y1_f"), c("Log income (within)", "xi:LogIncome", "xi:LogIncome"),
             c("Log income, respondent mean", NA, "xi:LogIncome_bar"),
             c("Unemployed", "xi:Unemployed", "xi:Unemployed"), c("Education", "xi:Educ", "xi:Educ"),
             c("Black", "xi:Black", "xi:Black"), c("Wave 2010", "xi:Yr2010", "xi:Yr2010"))
pdf("figures/fig3_coef.pdf", width = 7, height = 3.2)
base_par(); par(mar = c(3.5, 13, 0.5, 0.5))
n <- length(rows); plot(NA, xlim = c(-1, 1.3), ylim = c(n + 0.5, 0.5), yaxt = "n",
                        xlab = "Coefficient in the feeling equation (logit scale), 95% interval", ylab = "")
abline(v = 0, col = "grey60"); axis(2, 1:n, sapply(rows, `[`, 1), tick = FALSE)
for (i in seq_len(n)) for (k in 2:3) {
  key <- rows[[i]][k]; cb <- if (k == 2) RL else CR
  if (is.na(key) || is.null(cb[[key]])) next
  y <- i + if (k == 2) -0.15 else 0.15; e <- cb[[key]]
  segments(e["est"] - 1.96 * e["se"], y, e["est"] + 1.96 * e["se"], y,
           col = if (k == 2) BLUE else ORANGE, lwd = 1.6)
  points(e["est"], y, pch = if (k == 2) 19 else 15, col = if (k == 2) BLUE else ORANGE)
}
legend(0.75, 4.6, bty = "n", pch = c(19, 15), col = c(BLUE, ORANGE), legend = c("RE-LAG", "CRE-LAG"))
dev.off()

## ---- Figure 4 -------------------------------------------------------------
pdf("figures/fig4_memory.pdf", width = 7, height = 2.8)
layout(matrix(1:2, 1)); base_par(); par(mar = c(3.5, 4.2, 2.5, 1))
plot(cats, mp[, "phi"], type = "o", pch = 19, col = BLUE, lwd = 2, ylim = c(0, 1),
     xlab = expression("Previous answer " * Y[i*","*t-1]), ylab = "Predicted weight")
lines(cats, mp[, "ups"], type = "o", pch = 15, col = ORANGE, lwd = 2)
legend("topleft", bty = "n", col = c(BLUE, ORANGE), pch = c(19, 15), lwd = 2,
       legend = c(expression("Feeling " * bar(phi)), expression("Uncertainty " * bar(upsilon))))
mtext("(a) Predicted weights", 3, 0.5, adj = 0, cex = 0.8)
barplot(rbind(mp[, "eval"], mp[, "indec"], rep(shelter, 7)), col = c(BLUE, ORANGE, GREEN),
        border = "white", names.arg = cats, ylim = c(0, 1), ylab = "Share of answers",
        xlab = expression("Previous answer " * Y[i*","*t-1]))
legend("top", inset = -0.22, xpd = TRUE, ncol = 3, bty = "n", cex = 0.8, fill = c(BLUE, ORANGE, GREEN),
       border = "white", legend = c("Evaluation", "Indecision", "Refuge at c = 4"))
dev.off()
cat("Figures written to figures/\n")
