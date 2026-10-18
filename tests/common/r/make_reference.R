# Reference values for tests/common/test_stats_vs_r.py, computed with R's stats, MASS and vegan.
# Run from the repository root after make_fixtures.py:  Rscript tests/common/r/make_reference.R
suppressPackageStartupMessages({ library(MASS); library(vegan); library(permute) })
D <- "tests/fixtures/r_reference"
rd <- function(f) read.delim(file.path(D, f), check.names = FALSE, stringsAsFactors = FALSE)
wr <- function(x, f) write.table(x, file.path(D, f), sep = "\t", quote = FALSE, row.names = FALSE)
NPERM <- 9999
set.seed(1)

# versions
wr(data.frame(package = c("R", "stats", "MASS", "vegan", "permute"),
              version = c(R.version.string, as.character(packageVersion("stats")), as.character(packageVersion("MASS")),
                          as.character(packageVersion("vegan")), as.character(packageVersion("permute")))), "r_versions.tsv")

# BH
pv <- rd("pvalues.tsv")$p
wr(data.frame(p = pv, q = p.adjust(pv, "BH")), "r_bh.tsv")

# Fisher (conditional MLE + exact CI)
tb <- rd("tables2x2.tsv")
fo <- do.call(rbind, lapply(seq_len(nrow(tb)), function(i) {
  m <- matrix(unlist(tb[i, c("a", "b", "c", "d")]), 2, byrow = TRUE)
  f <- fisher.test(m)
  data.frame(a = tb$a[i], b = tb$b[i], c = tb$c[i], d = tb$d[i], estimate = unname(f$estimate),
             conf_low = f$conf.int[1], conf_high = f$conf.int[2], p = f$p.value)
}))
wr(fo, "r_fisher.tsv")

# CMH
cm <- rd("cmh.tsv")
arr <- array(0, c(2, 2, nrow(cm)))
for (k in seq_len(nrow(cm))) arr[, , k] <- matrix(unlist(cm[k, c("a", "b", "c", "d")]), 2, byrow = TRUE)
mh <- mantelhaen.test(arr, correct = TRUE)
wr(data.frame(statistic = unname(mh$statistic), p = mh$p.value, estimate = unname(mh$estimate),
              conf_low = mh$conf.int[1], conf_high = mh$conf.int[2]), "r_cmh.tsv")

# Wilson (no continuity correction)
wi <- rd("wilson.tsv")
wr(do.call(rbind, lapply(seq_len(nrow(wi)), function(i) {
  ci <- prop.test(wi$k[i], wi$n[i], correct = FALSE)$conf.int
  data.frame(k = wi$k[i], n = wi$n[i], low = ci[1], high = ci[2])
})), "r_wilson.tsv")

# Count GLMs with offset
ct <- rd("counts.tsv")
ct$species <- factor(ct$species); ct$location <- factor(ct$location)
gp <- glm(y_pois ~ species + location + offset(log(genome_mb)), family = poisson, data = ct)
sp <- summary(gp)$coefficients
wr(data.frame(term = rownames(sp), estimate = sp[, 1], se = sp[, 2]), "r_glm_pois_coef.tsv")
d1 <- drop1(gp, test = "LRT")
wr(data.frame(term = rownames(d1)[-1], df = d1$Df[-1], lrt = d1$LRT[-1], p = d1$`Pr(>Chi)`[-1]), "r_glm_pois_drop1.tsv")
wr(data.frame(pearson_dispersion = sum(residuals(gp, "pearson")^2) / gp$df.residual), "r_glm_pois_disp.tsv")
gn <- glm.nb(y_nb ~ species + location + offset(log(genome_mb)), data = ct)
sn <- summary(gn)$coefficients
wr(data.frame(term = rownames(sn), estimate = sn[, 1], se = sn[, 2]), "r_glm_nb_coef.tsv")
dn <- drop1(gn, test = "LRT")
wr(data.frame(term = rownames(dn)[-1], df = dn$Df[-1], lrt = dn$LRT[-1], p = dn$`Pr(>Chi)`[-1]), "r_glm_nb_drop1.tsv")
gpn <- glm(y_nb ~ species + location + offset(log(genome_mb)), family = poisson, data = ct)
wr(data.frame(theta = gn$theta, loglik_nb = as.numeric(logLik(gn)), loglik_pois = as.numeric(logLik(gpn))), "r_glm_nb_theta.tsv")

# Distances
pr <- rd("presence.tsv"); rownames(pr) <- pr$genome; pr$genome <- NULL
de <- rd("design.tsv")
dj <- vegdist(as.matrix(pr), method = "jaccard", binary = TRUE)
wr(data.frame(genome = rownames(pr), as.matrix(dj), check.names = FALSE), "r_jaccard.tsv")
de$species <- factor(de$species); de$location <- factor(de$location)
am <- adonis2(dj ~ species + location, data = de, by = "margin", permutations = 99)
wr(data.frame(term = rownames(am), Df = am$Df, SumOfSqs = am$SumOfSqs, R2 = am$R2, F = am$F), "r_adonis_margin_stats.tsv")
a_sp <- adonis2(dj ~ species + location, data = de, by = "margin", permutations = how(nperm = NPERM, blocks = de$location))
a_lc <- adonis2(dj ~ species + location, data = de, by = "margin", permutations = how(nperm = NPERM, blocks = de$species))
wr(data.frame(term = c("species", "location"), p = c(a_sp["species", "Pr(>F)"], a_lc["location", "Pr(>F)"]),
              permutations = NPERM), "r_adonis_margin_p.tsv")
bd <- betadisper(dj, de$species, type = "centroid")
pb <- permutest(bd, permutations = NPERM)
wr(data.frame(F = pb$tab$F[1], p = pb$tab$`Pr(>F)`[1]), "r_betadisper.tsv")
wr(data.frame(genome = rownames(pr), distance = bd$distances), "r_betadisper_distances.tsv")
m2 <- as.matrix(rd("dist2.tsv")[, -1]); m3 <- as.matrix(rd("dist3.tsv")[, -1])
d2 <- as.dist(m2); d3 <- as.dist(m3)
mp <- mantel(dj, d2, method = "pearson", permutations = NPERM)
ms <- mantel(dj, d2, method = "spearman", permutations = NPERM)
mpp <- mantel.partial(dj, d2, d3, method = "pearson", permutations = NPERM)
wr(data.frame(test = c("pearson", "spearman", "partial_pearson"), r = c(mp$statistic, ms$statistic, mpp$statistic),
              p = c(mp$signif, ms$signif, mpp$signif), permutations = NPERM), "r_mantel.tsv")
cat("reference values written to", D, "\n")
