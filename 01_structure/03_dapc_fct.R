PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
# N/S clustering support, pure matrix implementation (no fragile S4 round-trips):
#   (1) hierarchical Nei gene-diversity decomposition on breed/group allele
#       frequencies  ->  F_CT (among N/S), F_SC (breeds within groups),
#       F_ST, % variance components; significance by 999 breed-level
#       permutations of the N/S assignment;
#   (3) DAPC = PCA + LDA cross-validated assignment (85/15 split, 30 reps,
#       n.pca grid), full LD-pruned chip set.
suppressMessages({library(data.table); library(MASS)})
setwd(file.path(PROJ, "02.GEA_1555_imputed", "11.structure_support"))

raw <- fread("chip_pruned_raw.raw", header = TRUE, verbose = FALSE)
X_all <- as.matrix(raw[, -(1:6)])                    # 0/1/2 dosage (NA = no-call)
iid <- raw$IID
breed <- sub("_.*$", "", iid)

integ <- read.delim("../05.future_offset/integration_breeds_full_1_33.tsv",
                    check.names = FALSE)
CLU <- setNames(sub("^Cluster_", "", integ$ID1), integ$Pop)
stopifnot(!any(is.na(CLU[breed])), length(unique(breed)) == 55)
g_ns <- CLU[breed]

brd_u <- sort(unique(breed))
idx_b <- sapply(brd_u, function(b) which(breed == b), simplify = FALSE)
ns_map <- CLU[brd_u]
cat("individuals:", nrow(X_all), " loci:", ncol(X_all),
    " N breeds:", sum(ns_map == "N"), " S breeds:", sum(ns_map == "S"),
    " missing cells:", sum(is.na(X_all)), "\n")

# ---- NA-safe breed allele counts (alt dosage sums / non-missing gene copies) ----
cnt <- sapply(brd_u, function(b) colSums(X_all[idx_b[[b]], , drop = FALSE],
                                         na.rm = TRUE))
cnt <- matrix(as.numeric(cnt), nrow = ncol(X_all)); dimnames(cnt) <- list(NULL, brd_u)
den <- sapply(brd_u, function(b) 2 * colSums(!is.na(X_all[idx_b[[b]], , drop = FALSE])))
den <- matrix(as.numeric(den), nrow = ncol(X_all))
pfreq <- cnt / den                                  # rows = loci, cols = breeds

hierF <- function(grp_map) {
  isN <- grp_map == "N"
  nG1 <- rowSums(den[, isN, drop = FALSE]); nG2 <- rowSums(den[, !isN, drop = FALSE])
  pG1 <- rowSums(cnt[, isN, drop = FALSE]) / nG1
  pG2 <- rowSums(cnt[, !isN, drop = FALSE]) / nG2
  pT <- (rowSums(cnt[, isN, drop = FALSE]) + rowSums(cnt[, !isN, drop = FALSE])) /
        (nG1 + nG2)
  pB <- pfreq
  hT <- 2 * pT * (1 - pT)
  hG <- (nG1 * 2 * pG1 * (1 - pG1) + nG2 * 2 * pG2 * (1 - pG2)) / (nG1 + nG2)
  w <- den / rowSums(den)
  hB <- rowSums(w * 2 * pB * (1 - pB))
  ok <- hT > 0 & is.finite(hT) & is.finite(hG) & is.finite(hB)
  list(F_CT = 1 - sum(hG[ok]) / sum(hT[ok]),
       F_SC = 1 - sum(hB[ok]) / sum(hG[ok]),
       F_ST = 1 - sum(hB[ok]) / sum(hT[ok]),
       pct_among  = sum(hT[ok] - hG[ok]) / sum(hT[ok]),
       pct_breeds = sum(hG[ok] - hB[ok]) / sum(hT[ok]),
       pct_within = sum(hB[ok]) / sum(hT[ok]))
}
obs <- hierF(ns_map)
cat("\nHierarchical gene-diversity decomposition (Nei/AMOVA analogue):\n")
cat(sprintf("  among N/S groups      F_CT = %.4f  (%.2f%% of H_T)\n",
            obs$F_CT, 100 * obs$pct_among))
cat(sprintf("  among breeds within   F_SC = %.4f  (%.2f%% of H_T)\n",
            obs$F_SC, 100 * obs$pct_breeds))
cat(sprintf("  within breeds         F_ST = %.4f  (%.2f%% of H_T)\n",
            obs$F_ST, 100 * obs$pct_within))

set.seed(1); nperm <- 999
permF <- numeric(nperm)
for (i in seq_len(nperm)) permF[i] <- hierF(sample(ns_map))$F_CT
p_perm <- (1 + sum(permF >= obs$F_CT)) / (1 + nperm)
cat(sprintf("\nBreed-level permutation test (n = %d): observed F_CT = %.4f, P = %.4f\n",
            nperm, obs$F_CT, p_perm))
cat(sprintf("permutation F_CT range: [%.4f, %.4f]\n", min(permF), max(permF)))

# ---- (3) cross-validated DAPC (PCA + LDA on PC scores) --------------------------
Xf <- X_all
cmiss <- colMeans(Xf, na.rm = TRUE)
for (j in seq_len(ncol(Xf))) Xf[is.na(Xf[, j]), j] <- cmiss[j]
pcs <- prcomp(Xf, center = TRUE, scale. = FALSE)$x
npc_grid <- c(10, 20, 40, 60, 80, 120, 160)
nrep <- 30; frac <- 0.85
set.seed(1)
succ <- sapply(npc_grid, function(np) {
  hits <- numeric(nrep)
  for (r in seq_len(nrep)) {
    tr <- unlist(tapply(seq_along(g_ns), g_ns,
                        function(i) sample(i, floor(frac * length(i)))))
    fit <- lda(pcs[tr, 1:np, drop = FALSE], grouping = factor(g_ns[tr]))
    pr <- predict(fit, newdata = pcs[-tr, 1:np, drop = FALSE])$class
    hits[r] <- mean(pr == g_ns[-tr])
  }
  mean(hits)
})
best_np <- npc_grid[which.max(succ)]
cat("\nDAPC (PCA + LDA) cross-validation, 30 reps x 85/15 split:\n")
for (k in seq_along(npc_grid))
  cat(sprintf("  n.pca = %3d : mean success = %.1f%%\n", npc_grid[k], 100 * succ[k]))
cat(sprintf("  best n.pca = %d (%.1f%%)\n", best_np, 100 * max(succ)))

fit <- lda(pcs[, 1:best_np, drop = FALSE], grouping = factor(g_ns))
pr <- predict(fit, newdata = pcs[, 1:best_np, drop = FALSE])$class
cm <- table(True = g_ns, Assigned = pr)
print(cm)
acc <- sum(diag(cm)) / sum(cm)
cat(sprintf("  overall reassignment accuracy (all 1,555) = %.1f%%\n", 100 * acc))
mis <- iid[g_ns != pr]
bm <- sort(table(sub("_.*$", "", mis)), decreasing = TRUE)
cat("  misassigned by breed:", paste(names(bm), bm, sep = "=", collapse = ", "), "\n")

# ---- export -----------------------------------------------------------------------
out <- data.frame(
  metric = c("F_CT", "F_SC", "F_ST", "pct_among_NS", "pct_among_breeds",
             "pct_within_breeds", "F_CT_permP", "DAPC_best_npca",
             "DAPC_xval_success", "DAPC_full_accuracy"),
  value = c(obs$F_CT, obs$F_SC, obs$F_ST, obs$pct_among, obs$pct_breeds,
            obs$pct_within, p_perm, best_np, max(succ), acc))
write.csv(out, "NS_structure_support_stats.csv", row.names = FALSE)
write.csv(cm, "NS_dapc_confusion.csv")
write.csv(data.frame(n_pca = npc_grid, mean_success = succ),
          "NS_dapc_xval_curve.csv", row.names = FALSE)
cat("\nexported NS_structure_support_stats.csv / NS_dapc_confusion.csv / NS_dapc_xval_curve.csv\n")
