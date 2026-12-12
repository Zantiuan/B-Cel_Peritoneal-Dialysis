# 19_sc_trend_tests.R
# Improved hypothesis-matched tests for the GSE130888 B-cell abundance gradient.
# The biological hypothesis is a MONOTONE increase across HC < Short < Long,
# so a trend test (Jonckheere-Terpstra) and permutation tests are more
# powerful than the omnibus Kruskal-Wallis arbitrary group comparison.

suppressPackageStartupMessages(library(data.table))

d <- fread("E:/WorkBuddy/2026-12-10-14-43-41/tbi_peritoneum_bioinfo/results/gse130888_bcell_fraction_per_sample.tsv")
x <- d$b_frac
g <- factor(d$group, levels = c("HC", "Short", "Long"))
lab <- as.integer(g)
n <- length(x)
cat("n =", n, "; groups:", paste(table(g), collapse = "/"), "\n")
cat("per-sample b_frac:", paste(sprintf("%.4f", x), collapse = ", "), "\n\n")

## 0) Kruskal-Wallis (reference, already reported)
kw <- kruskal.test(x, g)
cat("Kruskal-Wallis: H =", round(kw$statistic, 3), ", p =", format.pval(kw$p.value), "\n\n")

## Jonckheere-Terpstra statistic (ordered groups HC < Short < Long)
jt_stat <- function(x, g) {
  gs <- split(x, g)
  k <- length(gs)
  J <- 0
  for (a in 1:(k - 1)) for (b in (a + 1):k) {
    u <- sum(sapply(gs[[a]], function(v) sum(gs[[b]] > v) + 0.5 * sum(gs[[b]] == v)))
    J <- J + u
  }
  J
}
J_obs <- jt_stat(x, g)
ns <- table(g)
E_J <- (n^2 - sum(ns^2)) / 4
Var_J <- (n^2 * (2 * n + 3) - sum(ns * (2 * ns + 3))) / 72
Z <- (J_obs - E_J) / sqrt(Var_J)
cat("Jonckheere-Terpstra (asymptotic): J =", J_obs, ", E[J] =", E_J,
    ", Z =", round(Z, 3),
    ", p(1-sided) =", format.pval(pnorm(Z, lower.tail = FALSE)),
    ", p(2-sided) =", format.pval(2 * pnorm(-abs(Z))), "\n\n")

## Permutation tests (10,000) — exact-style, no distributional assumption
set.seed(42)
B <- 10000
H_obs <- kw$statistic
d_obs <- mean(x[lab == 3]) - mean(x[lab == 2])   # Long - Short

J_perm <- replicate(B, jt_stat(x, factor(sample(lab), levels = 1:3)))
H_perm <- replicate(B, kruskal.test(x, factor(sample(lab), levels = 1:3))$statistic)
d_perm <- replicate(B, mean(x[sample(lab) == 3]) - mean(x[sample(lab) == 2]))

p_J <- (sum(J_perm >= J_obs) + 1) / (B + 1)
p_H <- (sum(H_perm >= H_obs) + 1) / (B + 1)
p_d <- (sum(d_perm >= d_obs) + 1) / (B + 1)   # one-sided: Long > Short

cat("Permutation tests (B =", B, "):\n")
cat("  JT statistic : permutation p =", format.pval(p_J), "\n")
cat("  KW statistic  : permutation p =", format.pval(p_H), "\n")
cat("  Long-Short mean diff (one-sided): observed =", round(d_obs, 4),
    ", permutation p =", format.pval(p_d), "\n")

## Exact JT: enumerate all 60060 allocations (13!/(3!6!4!)) for an exact p
cat("\nExact Jonckheere-Terpstra (full enumeration)...\n")
hc_pos <- combn(n, ns[1])
cnt_ge <- 0; total <- 0
for (i in seq_len(ncol(hc_pos))) {
  rem1 <- setdiff(1:n, hc_pos[, i])
  sh_pos <- combn(length(rem1), ns[2])
  for (j in seq_len(ncol(sh_pos))) {
    idx_hc <- hc_pos[, i]
    idx_sh <- rem1[sh_pos[, j]]
    idx_lo <- setdiff(1:n, c(idx_hc, idx_sh))
    vh <- x[idx_hc]; vs <- x[idx_sh]; vl <- x[idx_lo]
    u1 <- sum(sapply(vh, function(v) sum(vs > v) + 0.5 * sum(vs == v)))
    u2 <- sum(sapply(vh, function(v) sum(vl > v) + 0.5 * sum(vl == v)))
    u3 <- sum(sapply(vs, function(v) sum(vl > v) + 0.5 * sum(vl == v)))
    Jj <- u1 + u2 + u3
    total <- total + 1
    if (Jj >= J_obs) cnt_ge <- cnt_ge + 1
  }
}
cat("  exact allocations evaluated:", total, "\n")
cat("  exact JT p (one-sided) =", format.pval(cnt_ge / total), "\n")
