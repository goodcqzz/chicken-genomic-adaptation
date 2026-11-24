PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
source(file.path(PROJ, "02.GEA_1555_imputed", "09.figures_R", "theme_R.R"))
setwd(file.path(PROJ, "02.GEA_1555_imputed", "11.structure_support"))
ce <- read.csv("snmf_cross_entropy.csv", row.names = 1)
Ks <- as.integer(sub("K", "", names(ce)))
best <- sapply(seq_along(Ks), function(j) min(ce[[j]], na.rm = TRUE))
d <- data.frame(K = Ks, ce = best)
dd <- as.data.frame(ce) |> setNames(Ks) |>
  reshape2::melt(variable.name = "K", value.name = "ce")
dd$K <- as.integer(as.character(dd$K))
p <- ggplot(d, aes(K, ce)) +
  geom_point(data = dd, aes(K, ce), shape = 21, fill = "#C6DBEF",
             colour = "grey50", size = 1.6, stroke = 0.3, alpha = 0.8) +
  geom_line(colour = "#2171B5", linewidth = 0.7) +
  geom_point(shape = 21, fill = "#2171B5", colour = "black", size = 2.8,
             stroke = 0.5) +
  annotate("text", x = 2, y = d$ce[2] + 0.004, size = 2.6, fontface = "bold",
           label = "K1->2 drop = 0.0085 (steepest step)") +
  scale_x_continuous(breaks = 1:8, minor_breaks = NULL) +
  scale_y_continuous(limits = c(min(d$ce) - 0.004, max(d$ce) + 0.004)) +
  labs(x = "Number of ancestral populations (K)",
       y = "Cross-entropy (minimum of 5 runs)",
       title = "sNMF model selection (chip-native, 33,483 LD-pruned SNPs, n = 1,555)") +
  theme_R(8) +
  theme(plot.title = element_text(size = 7.5, hjust = 0.5),
        plot.margin = margin(4, 6, 4, 4))
save_fig(p, "Fig_snmf_Kcurve_RR", 120, 78)
