PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
## Genomic-offset 模型的预测力验证 (held-out k-fold)
## 思路 (Bay et al. 2018 / Lind et al. 2018 式): 用当前气候训练 RDA,
## 预测留出品种的当前等位基因频率, 检验自适应位点是否比 MAF 匹配的中性位点
## 更能被气候预测 —— 若是, 则 RDA-offset 基于自适应位点计算具备外推效力。
suppressPackageStartupMessages({ library(data.table); library(vegan) })
setwd(file.path(PROJ, "02.GEA_1555_imputed", "02.gea"))
set.seed(42)

G <- as.matrix(fread("rda_geno.txt", header = FALSE))
snp.info <- fread("snp_info_ldprune.tsv")
stopifnot(ncol(G) == nrow(snp.info))
colnames(G) <- snp.info$SNP
breeds <- fread("rda_breeds.txt", header = FALSE)$V1
stopifnot(nrow(G) == length(breeds))
env <- as.matrix(fread("rda_env.txt", header = FALSE))
vars <- readLines("rda_env_vif_vars.txt")
colnames(env) <- paste0("Bio", 1:19)
snp.res <- fread("GEA_results_allSNPs.csv")

adaptive <- snp.res[cand_RDA3SD == TRUE, SNP]          # offset 所用自适应位点
cat("adaptive (RDA 3SD) loci:", length(adaptive), "\n")

## MAF 匹配的中性对照: 按训练集等位基因频率十分位匹配, 5 倍数量
freq_all <- colMeans(G)
dec  <- cut(freq_all, breaks = quantile(freq_all, 0:10/10), include.lowest = TRUE)
names(dec) <- colnames(G)
flag <- snp.res[cand_union == TRUE | cand_RDA3SD == TRUE, SNP]
ctrl_pool <- which(!(colnames(G) %in% flag))
adapt_pos <- which(colnames(G) %in% adaptive)
ctrl_idx <- integer(0)
tab <- table(dec[adapt_pos])
for (lv in names(tab)) {
  pool <- intersect(ctrl_pool, which(dec == lv))
  take <- min(5 * tab[[lv]], length(pool))
  ctrl_idx <- c(ctrl_idx, sample(pool, take))
}
cat("MAF-matched neutral control loci:", length(ctrl_idx), "\n")

IDX_A <- which(colnames(G) %in% adaptive)
IDX_N <- ctrl_idx

## ---- 5 折 x 5 重复 ----
nRep <- 5; kFold <- 5
rows <- list()
for (r in seq_len(nRep)) {
  set.seed(1000 + r)
  fold <- sample(rep(1:kFold, length.out = nrow(G)))
  for (f in seq_len(kFold)) {
    te <- which(fold == f); tr <- which(fold != f)
    e_tr  <- env[tr, vars, drop = FALSE]
    ctr <- colMeans(e_tr); scl <- apply(e_tr, 2, sd)
    Z_tr <- sweep(sweep(e_tr, 2, ctr, "-"), 2, scl, "/")
    Z_te <- sweep(sweep(env[te, vars, drop = FALSE], 2, ctr, "-"), 2, scl, "/")
    d_tr <- as.data.frame(Z_tr); colnames(d_tr) <- vars
    m <- rda(G[tr, ] ~ ., data = d_tr, scale = FALSE)
    pr <- predict(m, type = "response", newdata = as.data.frame(Z_te))
    rownames(pr) <- breeds[te]
    mu <- colMeans(G[tr, ])                       # 基线: 训练均值预测
    for (cl in list(list("adaptive", IDX_A), list("neutral", IDX_N))) {
      nm <- cl[[1]]; ii <- cl[[2]]
      obs <- as.vector(G[te, ii]); pred <- as.vector(pr[, ii]); base <- rep(mu[ii], each = length(te))
      rows[[length(rows) + 1]] <- data.table(
        rep = r, fold = f, class = nm,
        n_loci = length(ii), n_breed = length(te),
        RMSE = sqrt(mean((pred - obs)^2)),
        RMSE_baseline = sqrt(mean((base - obs)^2)),
        r_pooled = cor(pred, obs))
    }
  }
  cat("rep", r, "done\n")
}
res <- rbindlist(rows)
res[, skill := 1 - RMSE / RMSE_baseline]           # 相对基线的预测增益
fwrite(res, "offset_validation_per_fold.tsv", sep = "\t")

sm <- res[, .(RMSE = mean(RMSE), RMSE_base = mean(RMSE_baseline),
              skill = mean(skill), r_pooled = mean(r_pooled)), by = class]
w_ad <- res[class == "adaptive", RMSE]; w_nt <- res[class == "neutral", RMSE]
wt <- wilcox.test(w_ad, w_nt, paired = TRUE)
sink("offset_validation_summary.txt")
cat("RDA offset 模型 held-out 预测力验证 (5 折 x 5 重复 = 25 折)\n")
cat("=============================================================\n")
cat("自适应位点 (RDA 3SD):", length(IDX_A), " | MAF 匹配中性对照:", length(IDX_N), "\n\n")
print(sm)
cat("\n配对 Wilcoxon 检验 (RMSE: adaptive vs neutral): P =", format.pval(wt$p.value, digits = 3), "\n")
cat("\n解读: skill = 1 - RMSE/RMSE(均值基线), >0 表示环境模型优于'直接用训练均值'的基线。\n")
sink()
print(sm); cat("wilcox P =", wt$p.value, "\n")
cat("DONE\n")
