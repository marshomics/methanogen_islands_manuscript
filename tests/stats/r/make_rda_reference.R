# Reference values for tests/stats/test_island_rda.py (CS-20): marginal, conditional (by = "margin",
# reduced-model residual permutation) and full db-RDA tests on sqrt(Jaccard) distances, vegan::dbrda.
# Input: tests/stats/fixtures/rda_presence.tsv and rda_design.tsv (seeded synthetic data, weak effects).
# Run from the repository root:  Rscript tests/stats/r/make_rda_reference.R
suppressPackageStartupMessages({library(vegan); library(permute)})
P <- read.delim("tests/stats/fixtures/rda_presence.tsv", row.names = 1, check.names = FALSE)
des <- read.delim("tests/stats/fixtures/rda_design.tsv", colClasses = "character")
des <- des[match(rownames(P), des$genome), ]
D <- sqrt(vegdist(P, method = "jaccard", binary = TRUE))
set.seed(17)
nperm <- 9999
m_full <- dbrda(D ~ species + location, data = des)
a_margin <- anova(m_full, by = "margin", permutations = how(nperm = nperm), model = "reduced")
a_full <- anova(m_full, permutations = how(nperm = nperm))
a_sp <- anova(dbrda(D ~ species, data = des), permutations = how(nperm = nperm))
a_loc <- anova(dbrda(D ~ location, data = des), permutations = how(nperm = nperm))
r2 <- function(m) unlist(RsquareAdj(m))
out <- data.frame(
  test = c("conditional_species", "conditional_location", "full", "marginal_species", "marginal_location"),
  df = c(a_margin$Df[1], a_margin$Df[2], a_full$Df[1], a_sp$Df[1], a_loc$Df[1]),
  F = c(a_margin$F[1], a_margin$F[2], a_full$F[1], a_sp$F[1], a_loc$F[1]),
  p = c(a_margin$`Pr(>F)`[1], a_margin$`Pr(>F)`[2], a_full$`Pr(>F)`[1], a_sp$`Pr(>F)`[1], a_loc$`Pr(>F)`[1]),
  permutations = nperm)
vp <- varpart(D, ~ species, ~ location, data = des)
fr <- vp$part$indfract$Adj.R.square
# vegan two-table order: [a] = X1|X2, [b] = X2|X1, [c] = shared, [d] = residuals
out2 <- data.frame(fraction = c("unique_species", "unique_location", "shared", "residual"), adj_R2 = fr)
tot <- data.frame(fraction = "total", adj_R2 = r2(m_full)[["adj.r.squared"]])
write.table(out, "tests/stats/fixtures/r_dbrda_tests.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(rbind(out2, tot), "tests/stats/fixtures/r_dbrda_varpart.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste("R", R.version$major, R.version$minor, sep = "\t"),
             paste("vegan", as.character(packageVersion("vegan")), sep = "\t"),
             paste("permute", as.character(packageVersion("permute")), sep = "\t")),
           "tests/stats/fixtures/r_dbrda_versions.tsv")
