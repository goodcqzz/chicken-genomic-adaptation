PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
## GEA + genomic offset pipeline (corrected run)
## Fixes vs previous session: exactly 1555 original individuals; GRCg6a coordinate system
## Methods matched to previous run: LFMM2 ridge K=2 (gif calibration);
## breed-level RDA with VIF-selected env vars (3SD outlier rule), RDA-response genomic offset.
## Added: pcadapt (K=3) as third GEA method.

suppressPackageStartupMessages({
  library(data.table); library(lfmm); library(vegan); library(pcadapt)
})
setwd(file.path(PROJ, "02.GEA_1555_imputed", "02.gea"))
Sys.setlocale("LC_ALL", "C")
P.THRESH <- 1e-5
BIO <- paste0("Bio", 1:19)

snp.info <- fread("snp_info_ldprune.tsv")

## ================= 1. LFMM2 (individual level, K = 2) =================
cat("== LFMM2 ==\n")
if (file.exists("LFMM_calibrated_p_per_env.csv")) {
  cp <- fread("LFMM_calibrated_p_per_env.csv")
  stopifnot(identical(cp$SNP, snp.info$SNP))
  cp <- as.data.frame(cp[, ..BIO])
  cat("loaded cached LFMM results\n")
} else {
  geno <- as.matrix(fread("lfmm_geno.txt", header = FALSE))
  stopifnot(!anyNA(geno))                      # mean-imputed in prep_geno.py
  stopifnot(ncol(geno) == nrow(snp.info))
  env.ind <- fread("env_current_55pop.csv")
  fam <- fread("../01.vcf_qc/1555_imp_ldprune.fam", header = FALSE,
               col.names = c("FID","IID","PAT","MAT","SEX","PHENO"))
  fam[, breed := tstrsplit(IID, "_", keep = 1)]
  X <- scale(as.matrix(env.ind[match(fam$breed, env.ind$Pop), ..BIO]))
  cat("geno:", dim(geno), " env:", dim(X), "\n")
  t0 <- Sys.time()
  mod <- lfmm_ridge(Y = geno, X = X, K = 2)
  pv <- lfmm_test(Y = geno, X = X, lfmm = mod, calibrate = "gif")
  cp <- as.data.frame(pv$calibrated.pvalue); colnames(cp) <- BIO
  fwrite(cbind(SNP = snp.info$SNP, cp), "LFMM_calibrated_p_per_env.csv")
  cat("LFMM done", as.numeric(Sys.time() - t0, units = "mins"), "min\n")
  rm(geno, mod, pv, X); invisible(gc())
}
lfmm_minp <- apply(cp, 1, min, na.rm = TRUE)
lfmm_best <- apply(cp, 1, function(r) BIO[which.min(r)])
lfmm.cand <- lfmm_minp <= P.THRESH
cat("LFMM candidates:", sum(lfmm.cand), "\n")

## ================= 2. pcadapt (K = 3) =================
cat("== pcadapt ==\n")
pc.in <- read.pcadapt("lfmm_geno.txt", type = "lfmm")
pc <- pcadapt(pc.in, K = 3, min.maf = 0.01)
pc.p <- pc$pvalues; pc.p[is.na(pc.p)] <- 1
pc.cand <- pc.p <= P.THRESH
png("pcadapt_qq.png", width = 700, height = 700, res = 130)
plot(pc, option = "qqplot", main = "pcadapt K=3 Q-Q"); dev.off()
cat("pcadapt candidates:", sum(pc.cand), "\n")

## ================= 3. breed-level RDA + genomic offset =================
cat("== RDA ==\n")
G.breed <- as.matrix(fread("rda_geno.txt", header = FALSE))
stopifnot(ncol(G.breed) == nrow(snp.info))
colnames(G.breed) <- snp.info$SNP
breeds <- fread("rda_breeds.txt", header = FALSE)$V1
env.b <- as.matrix(fread("rda_env.txt", header = FALSE))
colnames(env.b) <- BIO
env_sc <- scale(env.b)
env_df <- as.data.frame(env_sc); colnames(env_df) <- BIO

vars <- BIO
repeat {
  fm <- as.formula(paste("G.breed ~", paste(vars, collapse = "+")))
  m <- rda(fm, data = env_df[, vars, drop = FALSE], scale = FALSE)
  v <- vif.cca(m); v[!is.finite(v)] <- 1e6
  if (max(v) < 10) break
  vars <- vars[-which.max(v)]
}
cat("VIF-retained vars:", paste(vars, collapse = ","), "\n")
writeLines(vars, "rda_env_vif_vars.txt")

rda_mod <- rda(G.breed ~ ., data = env_df[, vars, drop = FALSE], scale = FALSE)
Rs <- summary(rda_mod)
cat("constrained inertia:", round(Rs$constr.chi / Rs$tot.chi, 4), "\n")
capture.output(print(rda_mod), "rda_model.txt")
capture.output(print(anova.cca(rda_mod, permutations = 999)), "rda_anova_full.txt")

geo <- fread("pop_metadata_55.csv")
setkey(geo, Pop)
geo_m <- geo[breeds]
geo_sc <- scale(cbind(lat = geo_m$lat, long = geo_m$long))
d2 <- cbind(env_df[, vars, drop = FALSE], as.data.frame(geo_sc))
rda_par <- rda(G.breed ~ . + Condition(lat + long), data = d2, scale = FALSE)
capture.output(print(anova.cca(rda_par, permutations = 999)), "rda_anova_partial.txt")
vp <- varpart(G.breed, env_df[, vars, drop = FALSE], as.data.frame(geo_sc))
capture.output(print(vp), "varpart.txt")
saveRDS(vp, "varpart.rds"); saveRDS(rda_mod, "rda_model_current.rds")

sp <- scores(rda_mod, choices = 1:3, display = "species", scaling = 0)
out <- data.table(SNP = colnames(G.breed), RDA1 = sp[, 1], RDA2 = sp[, 2], RDA3 = sp[, 3])
out[, cand_RDA3SD := (abs(RDA1) > 3*sd(RDA1)) | (abs(RDA2) > 3*sd(RDA2)) | (abs(RDA3) > 3*sd(RDA3))]
cat("RDA 3SD candidates:", sum(out$cand_RDA3SD), "\n")
# display scores must share one scaling with the bp-arrow export (scaling 0,
# i.e. biplot/regression scale): the previous unscaled-default export wrote
# sites on the scaling-2 convention (up to +-9.6) and broke the biplot ratio
site <- scores(rda_mod, choices = 1:3, display = "sites", scaling = 0)
fwrite(data.table(breed = breeds, RDA1 = site[, 1], RDA2 = site[, 2], RDA3 = site[, 3]),
       "rda_site_scores.tsv", sep = "\t")

z1 <- (out$RDA1 - mean(out$RDA1)) / sd(out$RDA1)
z2 <- (out$RDA2 - mean(out$RDA2)) / sd(out$RDA2)
z3 <- (out$RDA3 - mean(out$RDA3)) / sd(out$RDA3)
rda.p <- pmin(2*pnorm(-abs(z1)), 2*pnorm(-abs(z2)), 2*pnorm(-abs(z3)))
rda.cand.p <- rda.p <= P.THRESH
cat("RDA p<=1e-5 candidates:", sum(rda.cand.p), "\n")

## ---- genomic offset under 4 future scenarios ----
fut <- fread("env_future_all.csv")
fut[, breed := as.character(breed)]
newd <- as.data.frame(scale(as.matrix(fut[, ..vars]),
       center = attr(env_sc, "scaled:center")[vars],
       scale  = attr(env_sc, "scaled:scale")[vars]))
colnames(newd) <- vars
pred <- predict(rda_mod, type = "response", newdata = newd)   # scenario-rows x SNPs
# rda_geno.txt holds allele DOSAGES (0-2, i.e. 2 x allele frequency; verified against
# freq_matrix_candidates.tsv, r = 1.000, ratio = 2.000). Published genomic offsets are on the
# allele-frequency scale, so both the observed matrix and the RDA prediction are halved before
# the distance is taken; otherwise every offset would be exactly twice those in the literature.
Gfreq <- t(G.breed) / 2                                       # SNPs x breeds, frequency scale
predf <- pred / 2
bidx <- match(fut$breed, breeds)
res <- lapply(seq_len(nrow(fut)), function(i) {
  off_cand <- sqrt(sum((predf[i, out$cand_RDA3SD] - Gfreq[out$cand_RDA3SD, bidx[i]])^2))
  off_all  <- sqrt(sum((predf[i, ] - Gfreq[, bidx[i]])^2))
  data.table(breed = fut$breed[i], scenario = fut$scenario[i],
             offset_cand = off_cand, offset_all = off_all)
})
offset_df <- rbindlist(res)
fwrite(offset_df, "genomic_offset.tsv", sep = "\t")
print(offset_df[, .(mean_cand = mean(offset_cand), mean_all = mean(offset_all)), by = scenario])

## ================= 4. combine =================
stopifnot(identical(snp.info$SNP, out$SNP))
res <- data.table(
  SNP = snp.info$SNP, CHR = snp.info$CHR, POS = snp.info$POS,
  A_minor = snp.info$A1, A_major = snp.info$A2,
  RDA1 = out$RDA1, RDA2 = out$RDA2, RDA3 = out$RDA3,
  RDA_p = rda.p, cand_RDA3SD = out$cand_RDA3SD, cand_RDA_p = rda.cand.p,
  LFMM_minp = lfmm_minp, LFMM_best_env = lfmm_best, cand_LFMM = lfmm.cand,
  PCAD_p = pc.p, cand_PCAD = pc.cand
)
res[, cand_union := cand_LFMM | cand_PCAD | cand_RDA_p]
res[, n_methods := as.integer(cand_LFMM) + as.integer(cand_PCAD) + as.integer(cand_RDA_p)]
cat("UNION candidates:", sum(res$cand_union), " (>=2 methods:", sum(res$n_methods >= 2), ")\n")
setorder(res, LFMM_minp, RDA_p, PCAD_p)
fwrite(res, "GEA_results_allSNPs.csv")
fwrite(res[cand_union == TRUE], "GEA_candidates_union.csv")
fwrite(cbind(SNP = snp.info$SNP, cp), "LFMM_calibrated_p_per_env.csv")

sink("candidate_counts.txt")
cat("LFMM(K=2,gif) p<=1e-5 :", sum(lfmm.cand), "\n")
cat("pcadapt(K=3) p<=1e-5  :", sum(pc.cand), "\n")
cat("RDA(3SD)              :", sum(out$cand_RDA3SD), "\n")
cat("RDA(p<=1e-5)          :", sum(rda.cand.p), "\n")
cat("union                 :", sum(res$cand_union), "\n")
cat(">=2 methods           :", sum(res$n_methods >= 2), "\n")
sink()
cat("ALL DONE\n")
