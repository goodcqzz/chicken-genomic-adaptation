#!/usr/bin/env Rscript
# tree_from_dist.R -- 从距离矩阵构建 BIONJ 树
# 用法:
#   Rscript tree_from_dist.R <input.tsv> [output.nwk] [plot.pdf]
# 例:
#   Rscript tree_from_dist.R 1555_55_Nei.dis.Nei_Ds.matrix.tsv 1555_55_Nei_Ds.nwk tree.pdf

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("用法: Rscript tree_from_dist.R <input.tsv> [output.nwk] [plot.pdf]\n")
  quit(status = 1)
}

infile   <- args[1]
outfile  <- if (length(args) >= 2) args[2] else
              paste0(sub("\\.[^.]*$", "", basename(infile)), ".nwk")
plotfile <- if (length(args) >= 3) args[3] else NA

if (!file.exists(infile)) stop("找不到输入文件: ", infile)

dis <- read.table(infile, header = TRUE, row.names = 1, check.names = FALSE)
dis <- as.matrix(dis)

if (!is.numeric(dis))       stop("距离矩阵必须是数值型")
if (nrow(dis) != ncol(dis)) stop("距离矩阵必须是方阵")
if (anyNA(dis))             warning("距离矩阵中存在 NA，结果可能不可靠")

dis <- (dis + t(dis)) / 2
diag(dis) <- 0

tr2 <- bionj(dis)
write.tree(tr2, file = outfile)
cat("树文件已生成:", outfile, "\n")

if (!is.na(plotfile)) {
  pdf(plotfile, width = 10, height = 10)
  plot(tr2, "phylogram")
  dev.off()
  cat("图文件已生成:", plotfile, "\n")
}
