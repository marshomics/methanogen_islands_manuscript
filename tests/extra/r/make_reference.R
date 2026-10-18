# Reference values for the phylogenetic and clustered-regression statistics of the extra analyses.
#
#   Rscript tests/extra/r/make_reference.R            (run from the repository root)
#
# Writes tests/extra/fixtures/r_reference/: trees (newick), tip traits, and reference.tsv with
#   * caper::phylo.d     observed sum of sister-clade differences (deterministic), mean random / Brownian sums, D
#   * phytools::phylosig Blomberg's K, Pagel's lambda, logL, logL(lambda = 0), chi2(1) P
#   * ape::vcv           covariance matrix of a pruned tree (drop.tip), measured from the pruned root
#   * sandwich::vcovCL   cluster-robust SEs of a binomial GLM (HC1 with cluster adjustment, and HC0)
# Generated with R 4.x, ape 5.8.1, phytools 2.5.2, caper 1.0.4, sandwich (conda-forge, October 2026).
suppressMessages({
  library(ape); library(phytools); library(caper); library(sandwich)
})
out <- file.path("tests", "extra", "fixtures", "r_reference")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(20261018)
ref <- data.frame(case = character(), quantity = character(), value = numeric(), stringsAsFactors = FALSE)
add <- function(case, quantity, value) {
  ref[nrow(ref) + 1, ] <<- list(case, quantity, as.numeric(value))
}

sizes <- c(30, 50, 40)
for (k in seq_along(sizes)) {
  n <- sizes[k]
  tr <- rtree(n, tip.label = sprintf("G%03d", seq_len(n)))
  if (k == 3) {
    # polytomies: collapse the shortest internal edges (caper handles nodes with > 2 children); the root's own
    # child edges are lengthened first so that the root stays bifurcating (caper refuses a basal polytomy)
    int_len <- tr$edge.length[tr$edge[, 2] > n]
    tol <- quantile(int_len, 0.25)
    at_root <- tr$edge[, 1] == n + 1
    tr$edge.length[at_root] <- tr$edge.length[at_root] + 2 * tol
    tr <- di2multi(tr, tol = tol)
  }
  write.tree(tr, file.path(out, sprintf("tree%d.nwk", k)))
  x <- fastBM(tr)
  b1 <- as.integer(x > quantile(x, 0.6))   # clade-structured binary trait
  b2 <- rbinom(n, 1, 0.4)                  # random binary trait
  if (sum(b2) < 3) b2[1:3] <- 1L
  dat <- data.frame(tip = tr$tip.label, x = x[tr$tip.label], b1 = b1, b2 = b2)
  write.table(dat, file.path(out, sprintf("traits%d.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
  case <- sprintf("tree%d", k)
  K <- phylosig(tr, x, method = "K")
  L <- phylosig(tr, x, method = "lambda", test = TRUE)
  add(case, "blomberg_K", K)
  add(case, "pagel_lambda", L$lambda)
  add(case, "pagel_logL", L$logL)
  add(case, "pagel_logL0", L$logL0)
  add(case, "pagel_P_chi2_1", L$P)
  cd <- comparative.data(tr, dat, tip, vcv = TRUE)
  for (bv in c("b1", "b2")) {
    d <- eval(substitute(phylo.d(cd, binvar = B, permut = 20000), list(B = as.name(bv))))
    add(case, paste0("D_", bv), d$DEstimate)
    add(case, paste0("D_", bv, "_obs"), d$Parameters$Observed)
    add(case, paste0("D_", bv, "_mean_random"), d$Parameters$MeanRandom)
    add(case, paste0("D_", bv, "_mean_brownian"), d$Parameters$MeanBrownian)
    add(case, paste0("D_", bv, "_pval_random"), d$Pval1)
  }
}

# pruned covariance matrix: tree1 with every third tip dropped
tr <- read.tree(file.path(out, "tree1.nwk"))
drop <- tr$tip.label[seq(1, length(tr$tip.label), by = 3)]
pr <- drop.tip(tr, drop)
C <- vcv(pr)
write.table(data.frame(tip = rownames(C), C, check.names = FALSE), file.path(out, "vcv_tree1_pruned.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(drop, file.path(out, "tree1_dropped_tips.txt"))

# cluster-robust binomial GLM
G <- 25
g <- rep(seq_len(G), times = sample(2:8, G, replace = TRUE))
N <- length(g)
u <- rnorm(G)[g]
x1 <- rnorm(G)[g] + rnorm(N, sd = 0.3)
x2 <- rnorm(N)
y <- rbinom(N, 1, plogis(-0.3 + 0.8 * x1 + 0.4 * x2 + u))
cl <- data.frame(y = y, x1 = x1, x2 = x2, g = sprintf("c%02d", g))
write.table(cl, file.path(out, "clustered_logit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
fit <- glm(y ~ x1 + x2, family = binomial, data = cl)
V1 <- vcovCL(fit, cluster = ~g, type = "HC1", cadjust = TRUE)
V0 <- vcovCL(fit, cluster = ~g, type = "HC0", cadjust = TRUE)
for (j in 1:3) {
  nm <- c("intercept", "x1", "x2")[j]
  add("clustered_logit", paste0("coef_", nm), coef(fit)[j])
  add("clustered_logit", paste0("se_HC1_", nm), sqrt(V1[j, j]))
  add("clustered_logit", paste0("se_HC0_", nm), sqrt(V0[j, j]))
}
add("clustered_logit", "n_clusters", G)

write.table(ref, file.path(out, "reference.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", nrow(ref), "reference values to", out, "\n")
