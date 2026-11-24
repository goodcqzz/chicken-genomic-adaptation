PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
suppressPackageStartupMessages({library(vegan); library(data.table)})
setwd(file.path(PROJ, "02.GEA_1555_imputed", "02.gea"))
Sys.setlocale("LC_ALL", "C")

G <- as.matrix(fread("rda_geno.txt", header = FALSE))
si <- fread("snp_info_ldprune.tsv")
colnames(G) <- si$SNP
breeds <- fread("rda_breeds.txt", header = FALSE)$V1
env <- as.matrix(fread("rda_env.txt", header = FALSE))
colnames(env) <- paste0("Bio", 1:19)
env_sc <- scale(env)
env_df <- as.data.frame(env_sc)
colnames(env_df) <- paste0("Bio", 1:19)
vars <- scan("rda_env_vif_vars.txt", what = "")

geo <- fread("pop_metadata_55.csv")
setkey(geo, Pop)
gm <- geo[breeds]
geo_sc <- scale(cbind(lat = gm$lat, long = gm$long))
d2 <- cbind(env_df[, vars, drop = FALSE], as.data.frame(geo_sc))

rda_par <- rda(G ~ . + Condition(lat + long), data = d2, scale = FALSE)
ap <- anova.cca(rda_par, permutations = 999)
sink("rda_anova_partial.txt"); print(ap); sink()

# full-model anova (with fixed seed for reproducibility)
env_sel <- env_df[, vars, drop = FALSE]
rda_mod <- rda(G ~ ., data = env_sel, scale = FALSE)
set.seed(42)
sink("rda_anova_full.txt"); print(anova.cca(rda_mod, permutations = 999)); sink()

vp <- varpart(G, env_sel, as.data.frame(geo_sc))
sink("varpart.txt"); print(vp); sink()
cat("all written\n")
