# Reference values for tests/defense/test_defense_stats.py (exact stratified test, DC-06/DC-07/DC-20).
# Run from the repository root:  Rscript tests/defense/r/make_exact_cmh_reference.R
# Generated with R 4.5.3 (stats::mantelhaen.test(exact = TRUE), stats::fisher.test for one stratum).
# Each table is c(a, b, c, d) = [[a, b], [c, d]]; strata with fewer than 2 observations are dropped,
# as in defense_islands.exact_cmh.
cases <- list(
  k3 = list(c(3,1,1,3), c(2,2,1,4), c(4,0,2,2)),
  sparse = list(c(1,0,0,5), c(0,1,1,4), c(1,0,0,3), c(0,2,1,6), c(1,1,0,4), c(0,0,1,7), c(2,0,1,3)),
  upper = list(c(2,0,0,3), c(1,0,0,4)),
  lower = list(c(0,3,2,0), c(0,1,1,2)),
  single = list(c(5,2,1,9)),
  big = list(c(15,5,6,13), c(3,0,5,3), c(1,0,2,19)),
  degenerate_stratum = list(c(3,1,1,3), c(0,0,2,2), c(2,2,1,4))
)
res <- list()
for (nm in names(cases)) {
  tabs <- cases[[nm]]; K <- length(tabs)
  arr <- array(0, dim = c(2, 2, K))
  for (k in seq_len(K)) { t <- tabs[[k]]; arr[,,k] <- matrix(c(t[1], t[3], t[2], t[4]), 2, 2) }
  if (K == 1) {
    m <- arr[,,1]; ft <- fisher.test(m)
    res[[nm]] <- c(p = ft$p.value, est = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2],
                   pg = fisher.test(m, alternative = "greater")$p.value, pl = fisher.test(m, alternative = "less")$p.value)
  } else {
    keep <- apply(arr, 3, sum) >= 2; a <- arr[,,keep, drop = FALSE]
    mt <- mantelhaen.test(a, exact = TRUE)
    res[[nm]] <- c(p = mt$p.value, est = unname(mt$estimate), lo = mt$conf.int[1], hi = mt$conf.int[2],
                   pg = mantelhaen.test(a, exact = TRUE, alternative = "greater")$p.value,
                   pl = mantelhaen.test(a, exact = TRUE, alternative = "less")$p.value)
  }
}
out <- do.call(rbind, res)
cat(R.version.string, "\n")
write.table(data.frame(case = rownames(out), out), file = "tests/defense/data/r_exact_cmh_reference.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(out, digits = 12)
