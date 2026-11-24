PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
## GEA pipeline: RDA + LFMM + pcadapt
## Data: imputed genotypes (1555 individuals, 55 populations, GRCg7b), LD-pruned
## Environment: 19 CHELSA bioclimatic variables (55 breed origin sites)

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
  library(lfmm)
  library(pcadapt)
})

setwd(file.path(PROJ, "02.GEA_1555_imputed", "02.gea"))
P.THRESH <- 1e-5

## ---------- 1. read genotype matrix ----------
cat("reading .raw ...\n")
raw <- fread("../01.vcf_qc/geno_ldprune.raw", sep = "\t", header = TRUE, na.strings = "NA", showProgress = TRUE)
snp.ids <- colnames(raw)[7:ncol(raw)]
cat("individuals:", nrow(raw), " SNPs:", length(snp.ids), "\n")

fam <- fread("../01.vcf_qc/1555_imp_ldprune.fam", header = FALSE,
             col.names = c("FID","IID","PAT","MAT","SEX","PHENO"))
stopifnot(all(fam$IID == raw$IID))

G <- as.matrix(raw[, 7:ncol(raw)])
rownames(G) <- fam$FID          # population id
storage.mode(G) <- "numeric"

# bim: chr / pos / minor allele / major allele
bim <- fread("../01.vcf_qc/1555_imp_ldprune.bim", header = FALSE,
             col.names = c("CHR","SNP","CM","POS","A1","A2"))
stopifnot(identical(bim$SNP, snp.ids))
bim[, SNP := snp.ids]

## mean-impute missing dosages
cat("imputing missing ...\n")
snpm <- colMeans(G, na.rm = TRUE)
for (j in which(colAnyNA <- apply(is.na(G), 2, any))) G[is.na(G[, j]), j] <- snpm[j]

## ---------- 2. environment ----------
env55 <- fread("env_current_55pop.csv")
env.cols <- paste0("Bio", 1:19)
setkey(env55, Pop)
env.ind <- env55[rep(rownames(G))]        # replicate per individual
X <- as.matrix(env.ind[, ..env.cols])
X <- scale(X)
rownames(X) <- fam$FID
lat <- env.ind$lat; lon <- env.ind$long

cat("env variance inflation factors:\n")
vif.tbl <- vif(rda(G ~ lat + lon, scale = TRUE))
print(vif.tbl)
write.csv(data.frame(term = names(vif.tbl), vif = as.numeric(vif.tbl)), "vif_latlong.csv", row.names = FALSE)

## ---------- 3. K selection (PCA scree on genotype) ----------
cat("PCA for K selection ...\n")
pca.sub <- prcomp(G[sample(nrow(G), 800), ], center = TRUE, scale. = FALSE)
eig <- pca.sub$sdev^2
png("scree_K.png", width = 900, height = 700, res = 150)
par(mfrow = c(1, 2))
barplot(eig[1:15], names.arg = 1:15, main = "PCA eigenvalues (scree)")
plot(log10(eig[1:15]), type = "b", pch = 19, main = "log10 eigenvalue")
dev.off()
## choose K at the elbow of log-eigenvalue curve (2nd derivative max over 2..10)
d2 <- abs(diff(diff(log10(eig[1:12]))))
K <- which.max(d2[2:9]) + 2
cat("selected K =", K, "\n")

## ---------- 4. RDA ----------
cat("RDA ...\n")
rda.res <- rda(G ~ ., data = as.data.frame(X), scale = FALSE)
rda.anova <- anova.cca(rda.res, permutations = 999)
capture.output(print(rda.anova), file = "rda_anova.txt")
capture.output(print(summary(rda.res)), file = "rda_summary.txt")

sp.sc <- scores(rda.res, choices = 1:K, display = "species")
sp.sc <- as.matrix(sp.sc)
# z-score across RDA axes, per SNP use max |z| over axes
zs <- sweep(sp.sc, 2, colMeans(sp.sc), "/") |> (\(x) sweep(x, 2, apply(x, 2, sd), "/"))()
rda.p <- apply(zs, 1, function(z) min(2 * pnorm(-abs(z))))
rda.best.axis <- apply(zs, 1, function(z) which.max(abs(z)))
rda.cand <- rda.p <= P.THRESH
cat("RDA candidates:", sum(rda.cand), "\n")

## ---------- 5. LFMM2 ----------
cat("LFMM2 ...\n")
lf.res <- lfmm2_test(input = G, env = X, K = K)
lf.p <- lf.res$pvalues
lf.cand <- lf.p <= P.THRESH
cat("LFMM candidates:", sum(lf.cand), "\n")

## ---------- 6. pcadapt ----------
cat("pcadapt ...\n")
pc.res <- pcadapt(t(G), K = K, min.maf = 0.01)
pc.p <- pc.res$pvalues
pc.p[is.na(pc.p)] <- 1
pc.cand <- pc.p <= P.THRESH
cat("pcadapt candidates:", sum(pc.cand), "\n")

## ---------- 7. combine ----------
union <- rda.cand | lf.cand | pc.cand
cat("union candidates:", sum(union), "\n")
res <- data.table(
  SNP = snp.ids, CHR = bim$CHR, POS = bim$POS, A_minor = bim$A1, A_major = bim$A2,
  RDA_axis = rda.best.axis, RDA_loading_z = apply(zs, 1, function(z) z[which.max(abs(z))]),
  RDA_p = rda.p, LFMM_p = lf.p, PCAD_p = pc.p,
  cand_RDA = rda.cand, cand_LFMM = lf.cand, cand_PCAD = pc.cand, cand_union = union
)
setorder(res, RDA_p, LFMM_p, PCAD_p)
fwrite(res, "GEA_results_allSNPs.csv")
fwrite(res[cand_union == TRUE], "GEA_candidates_union.csv")

## per-method venn counts
sink("candidate_counts.txt")
cat("K =", K, "\n")
cat("RDA candidates:", sum(rda.cand), "\n")
cat("LFMM candidates:", sum(lf.cand), "\n")
cat("pcadapt candidates:", sum(pc.cand), "\n")
cat("RDA&LFMM:", sum(rda.cand & lf.cand), "\n")
cat("RDA&PCAD:", sum(rda.cand & pc.cand), "\n")
cat("LFMM&PCAD:", sum(lf.cand & pc.cand), "\n")
cat("all three:", sum(rda.cand & lf.cand & pc.cand), "\n")
cat("union:", sum(union), "\n")
sink()
cat("GEA done.\n")
