PROJ <- Sys.getenv("PROJ_ROOT", unset = normalizePath("."))
# Shared ggplot2 style for R figures (output folder: 09.figures_R)
#   - bold black text, white panel, black panel border
#   - filled scatter points (shape 21, colour fill + black stroke)
#   - prominent axis ticks with explicit major + minor breaks
#   - cairo_pdf + png output, patchwork composition
#   - NO Chinese string literals (Windows R C-locale trap): all labels
#     English/abbreviations; regions joined from pop_region_abbr.csv
suppressMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(reshape2)
  library(scales)
  library(ggh4x)
})

BASE <- file.path(PROJ, "02.GEA_1555_imputed")
OUTD <- file.path(BASE, "09.figures_R")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

# cluster colours: SOUTH = blue, NORTH = red
C_N <- "#D6604D"; C_S <- "#4393C3"; C_HL <- "#B2182B"
INK <- "black"; GRY <- "#8C8C8C"; LGY <- "#D9D9D9"
PAL4 <- c("#2171B5", "#4DAF4A", "#FEB24C", "#E31A1C")  # Core/Soft/Disp/Private
UNMASKED <- "#F0F0F0"                                   # unmasked grey
# continuous heatmaps: blue gradient anchored at the Core blue
scale_fill_blue <- function(name = NULL, limits = NULL, breaks = waiver()) {
  scale_fill_gradient(low = "#FFFFFF", high = "#2171B5",
                      limits = limits, breaks = breaks, name = name)
}
REG_COL <- c(NC = "#4393C3", NE = "#999999", EC = "#8C510A", CC = "#01665E",
             SC = "#762A83", SW = "#B2182B", NW = "#225C34")

theme_R <- function(base = 10) {
  theme_classic(base_size = base, base_family = "sans") +
    theme(
      text = element_text(colour = "black", face = "bold"),
      axis.text = element_text(colour = "black", face = "bold"),
      axis.title = element_text(colour = "black", face = "bold"),
      # rules thinned 2026-11-05: at 0.5 mm / 2.2 mm the ticks and the 0.6 mm panel border
      # read as heavy on panels narrower than ~100 mm.
      axis.ticks = element_line(colour = "black", linewidth = 0.25),
      axis.ticks.length = unit(1.1, "mm"),
      axis.minor.ticks.length.x.bottom = unit(0.65, "mm"),
      axis.minor.ticks.length.y.left = unit(0.65, "mm"),
      panel.background = element_rect(fill = "white"),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
      axis.line = element_blank(),
      panel.grid = element_blank(),
      legend.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.3),
      strip.text = element_text(face = "bold", colour = "black"),
      plot.margin = margin(5, 6, 5, 5)
    )
}

# pretty major + denser minor breaks for continuous axes (avoid breaks_pretty
# minor issue: use raw pretty())
scale_x_pretty <- function(n = 5, ...) {
  scale_x_continuous(breaks = function(x) pretty(x, n = n),
                     minor_breaks = function(x) pretty(x, n = n * 3), ...)
}
scale_y_pretty <- function(n = 5, ...) {
  scale_y_continuous(breaks = function(x) pretty(x, n = n),
                     minor_breaks = function(x) pretty(x, n = n * 3), ...)
}

# second output folder; pass out2 = FIGD to save_fig() to drop a copy there
FIGD <- Sys.getenv("FIG_OUT", unset = file.path(PROJ, "figures_out"))

save_fig <- function(p, name, w, h, dpi = 300, dev = cairo_pdf, out2 = NULL) {
  # dev = grDevices::pdf keeps every label a separate PDF text object (cairo merges all
  # text at one baseline into a single BT..ET block, which imports into Illustrator as one
  # frame). base pdf cannot draw semi-transparent colours, so scripts using alpha must
  # pre-blend instead of passing dev = grDevices::pdf.
  #
  # out2 (2026-11-09): optional second destination, normally FIGD. Every figure is written
  # to OUTD first; when out2 is given the same two files are copied there under the stem
  # that actually succeeded, so the two output folders cannot drift apart. A
  # failed copy only warns -- it never masks a successful primary write.
  write_one <- function(nm) {
    ggsave(file.path(OUTD, paste0(nm, ".pdf")), p,
           width = w, height = h, units = "mm", device = dev)
    ggsave(file.path(OUTD, paste0(nm, "_preview.png")), p,
           width = w, height = h, units = "mm", dpi = dpi)
  }
  copy_one <- function(nm) {
    if (is.null(out2)) return(invisible(NULL))
    dir.create(out2, showWarnings = FALSE, recursive = TRUE)
    for (ext in c(".pdf", "_preview.png")) {
      src <- file.path(OUTD, paste0(nm, ext))
      if (!file.exists(src)) next
      dst <- file.path(out2, paste0(nm, ext))
      if (!isTRUE(file.copy(src, dst, overwrite = TRUE)))
        warning("save_fig: could not copy ", src, " -> ", dst, call. = FALSE)
    }
    invisible(NULL)
  }
  for (nm in c(name, paste0(name, "_v", 2:9))) {
    ok <- tryCatch({
      write_one(nm)
      TRUE
    }, error = function(e) FALSE)
    if (ok) {
      copy_one(nm)
      cat(nm, "saved\n")
      if (!is.null(out2)) cat("  also copied to", out2, "\n")
      return(invisible(nm))
    }
  }
  stop(name, ": all output names locked, delete stale stubs")
}

# minor tick guides (ggh4x) for quantitative axes; minor length via
# ggh4x-recognised theme element
with_minor <- function(p) {
  p + guides(x = guide_axis_minor(), y = guide_axis_minor()) +
    theme(axis.ticks.length.minor = unit(1.3, "mm"))
}

# common data ---------------------------------------------------------------
integ <- read.delim(file.path(BASE, "05.future_offset/integration_breeds_full_1_33.tsv"),
                    check.names = FALSE)
abbr <- read.csv(file.path(BASE, "05.future_offset/pop_region_abbr.csv"))
integ <- merge(integ, abbr, by = "Pop", all.x = TRUE)
stopifnot(!any(is.na(integ$region_abbr)))
integ$cluster <- sub("Cluster_", "", integ$ID1)
CLU <- setNames(integ$cluster, integ$Pop)
