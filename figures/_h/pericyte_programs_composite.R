## Composite main figure "pericyte programs" (manuscript Figure 2 in the Nov 2026 layout):
##
##   A  subcluster UMAP                     pericyte_layer_figure.R        pA
##   B  AGTR1 expression UMAP               pericyte_layer_figure.R        pB
##   C  dominant program UMAP               pericyte_layer_figure.R        pC
##   D  diffusion pseudotime UMAP           pericyte_layer_figure.R        pE
##   E  donor-level rho, 18 settings        continuum_stability_figure.R   pB
##   F  donor-level rho after re-rooting    continuum_stability_figure.R   pC
##   G  DAG-restricted partial correlations ras_circuit_figure.R           pC
##
## The collaborator assembled this layout by hand from the three source figures
## (combined-figures PDF, 2026-11-15); no script produced it. Her panel D carried the
## superseded pseudotime root. This script rebuilds the same seven panels from the SAME
## code that draws the source figures, so a panel cannot drift from its source: each
## source script is evaluated expression by expression with its save_fig()/cat()/
## session_info() calls skipped, and the named panel objects are taken from it.
##
## Run from figures/_m:  Rscript ../_h/pericyte_programs_composite.R

suppressPackageStartupMessages({
    library(data.table); library(dplyr); library(tidyr)
    library(ggplot2); library(patchwork)
})

SKIP <- c("save_fig", "cat", "sessioninfo::session_info", "print", "sessionInfo")
panels_from <- function(script, keep) {
    env <- new.env(parent = globalenv())
    for (e in parse(file.path("..", "_h", script), keep.source = FALSE)) {
        if (is.call(e) && paste(deparse(e[[1]]), collapse = "") %in% SKIP) next
        eval(e, env)
    }
    missing <- setdiff(keep, ls(env))
    if (length(missing)) stop(script, " no longer defines: ", paste(missing, collapse = ", "))
    mget(keep, envir = env)
}

lay <- panels_from("pericyte_layer_figure.R", c("pA", "pB", "pC", "pE"))
con <- panels_from("continuum_stability_figure.R", c("pB", "pC"))
ras <- panels_from("ras_circuit_figure.R", c("pC"))
source("../_h/_fig_common.R")

## Top row: three UMAPs. Middle: pseudotime UMAP beside the parameter-sweep spread.
## Bottom: re-rooting heatmap beside the edge forest.
fig <- (lay$pA | lay$pB | lay$pC) /
    (lay$pE | con$pB) /
    (con$pC | ras$pC) +
    plot_layout(heights = c(1, 1, 1.25)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 10))
save_fig("figure_pericyte_programs", fig, 9.0, 9.6)
## 300 dpi copy at the manuscript's raster resolution (save_fig writes 350 dpi).
ggsave(file.path(OUT, "figure_pericyte_programs.300dpi.png"), fig, width = 9.0, height = 9.6,
       dpi = 300)

cat("Wrote figure_pericyte_programs to", OUT, "\n")
cat("\nReproducibility information:\n"); sessioninfo::session_info()
