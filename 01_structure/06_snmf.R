PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
suppressMessages(library(LEA))
setwd(file.path(PROJ, "02.GEA_1555_imputed", "11.structure_support"))
# convert vcf -> geno (LEA C tool)
vcf2geno(input = "chip_full.vcf", output = "chip.geno")
# sNMF K = 1..8, 5 reps each, cross-entropy on
proj <- snmf("chip.geno", K = 1:8, repetitions = 5, entropy = TRUE,
             project = "new", seed = 42)
ce <- cross.entropy(proj, K = 1:8)
write.csv(as.data.frame(ce), "snmf_cross_entropy.csv")
best <- apply(ce, 2, function(x) min(x, na.rm = TRUE))
writeLines(sprintf("K=%d minCE=%.5f", as.integer(names(best)), best), "snf_best_by_K.txt")
print(ce)
cat("done\n")
