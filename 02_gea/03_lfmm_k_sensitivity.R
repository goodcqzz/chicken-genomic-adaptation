PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
## LFMM2 K sensitivity audit: K = 1..5, same data/params as main run
## outputs: candidate lists per K, pairwise Jaccard (binary + top-N), stability of K=2 candidates
suppressPackageStartupMessages({ library(data.table); library(lfmm) })
setwd(file.path(PROJ, "02.GEA_1555_imputed", "02.gea"))
Sys.setlocale("LC_ALL", "C")
P.THRESH <- 1e-5
BIO <- paste0("Bio", 1:19)

geno <- as.matrix(fread("lfmm_geno.txt", header = FALSE))
stopifnot(!anyNA(geno))
snp.info <- fread("snp_info_ldprune.tsv")
stopifnot(ncol(geno) == nrow(snp.info))

env.ind <- fread("env_current_55pop.csv")
fam <- fread("../01.vcf_qc/1555_imp_ldprune.fam", header = FALSE,
             col.names = c("FID","IID","PAT","MAT","SEX","PHENO"))
fam[, breed := tstrsplit(IID, "_", keep = 1)]
X <- scale(as.matrix(env.ind[match(fam$breed, env.ind$Pop), ..BIO]))
cat("geno:", dim(geno), "env:", dim(X), "\n")

minp_list <- list()   # K -> numeric vector of min calibrated p
for (K in 1:5) {
  cat("== K =", K, "==\n"); t0 <- Sys.time()
  mod <- lfmm_ridge(Y = geno, X = X, K = K)
  pv <- lfmm_test(Y = geno, X = X, lfmm = mod, calibrate = "gif")
  cp <- as.data.frame(pv$calibrated.pvalue)
  minp <- apply(cp, 1, min, na.rm = TRUE)
  minp[is.infinite(minp)] <- 1
  minp_list[[as.character(K)]] <- minp
  cat(sprintf("K=%d done in %.1f min | candidates(P<=1e-5)=%d | min p=%.2e\n",
              K, as.numeric(Sys.time()-t0, units="mins"), sum(minp <= P.THRESH), min(minp)))
  fwrite(data.table(SNP = snp.info$SNP, minp = minp),
         sprintf("lfmm_K%d_minp.tsv", K), sep = "\t")
  rm(mod, pv, cp); invisible(gc())
}

# ---------- summary + Jaccard ----------
Ks <- names(minp_list)
cand_sets <- lapply(Ks, function(k) snp.info$SNP[minp_list[[k]] <= P.THRESH])
names(cand_sets) <- Ks
sink("lfmm_K_sensitivity_summary.txt")
for (k in Ks) cat(sprintf("K=%s: %d candidates (P<=%g)\n", k, length(cand_sets[[k]]), P.THRESH))

jac <- function(a, b) {
  u <- union(a, b); if (length(u) == 0) return(NA)
  length(intersect(a, b)) / length(u)
}
cat("\nPairwise Jaccard of candidate sets (P<=1e-5):\n")
J <- outer(Ks, Ks, Vectorize(function(i, j) round(jac(cand_sets[[i]], cand_sets[[j]]), 3)))
dimnames(J) <- list(paste0("K", Ks), paste0("K", Ks))
print(J)

# top-N rank stability (N = |K2 candidates| = 313)
N <- length(cand_sets[["2"]])
top_sets <- lapply(Ks, function(k) snp.info$SNP[order(minp_list[[k]])][seq_len(N)])
names(top_sets) <- Ks
cat(sprintf("\nPairwise Jaccard of top-%d SNP sets (rank stability):\n", N))
Jt <- outer(Ks, Ks, Vectorize(function(i, j) round(jac(top_sets[[i]], top_sets[[j]]), 3)))
dimnames(Jt) <- list(paste0("K", Ks), paste0("K", Ks))
print(Jt)

# how many of K=2 candidates survive at each K
cat("\nK=2 candidate retention at other K:\n")
for (k in Ks) {
  ov <- length(intersect(cand_sets[["2"]], cand_sets[[k]]))
  cat(sprintf("  K=%s: %d/%d (%.1f%%)\n", k, ov, length(cand_sets[["2"]]),
              100*ov/length(cand_sets[["2"]])))
}

# stability of multi-method (>=2 GEA methods) SNPs
res <- fread("GEA_results_allSNPs.csv")
mm <- res[n_methods >= 2, SNP]
cat("\n>=2-method SNPs (n=", length(mm), ") as LFMM candidate at each K:\n", sep = "")
for (k in Ks) {
  keep <- snp.info$SNP[minp_list[[k]] <= P.THRESH]
  cat(sprintf("  K=%s: %d/%d retained\n", k, sum(mm %in% keep), length(mm)))
}
# rank of multi-method SNPs at each K
cat("\nrank of each >=2-method SNP at each K (by min p):\n")
for (k in Ks) {
  r <- match(mm, snp.info$SNP[order(minp_list[[k]])])
  cat(sprintf("  K=%s: %s\n", k, paste(sprintf("%s:%d", mm, r), collapse = ", ")))
}
sink()

fwrite(data.table(J = I(J)), "lfmm_jaccard_binary.tsv", sep = "\t")
fwrite(data.table(Jt = I(Jt)), "lfmm_jaccard_topN.tsv", sep = "\t")
cat("saved: lfmm_K{1..5}_minp.tsv, lfmm_K_sensitivity_summary.txt, jaccard tables\n")
