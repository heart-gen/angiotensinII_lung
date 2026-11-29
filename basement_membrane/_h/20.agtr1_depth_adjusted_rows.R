## A depth-adjusted AGTR1 row for the basement-membrane and fibrillar-collagen dot plots,
## next to the detected / undetected split the collaborator asked for.
##
## Why: the request (2026-11-10) was a "pericyte AGTR1-detected" row in the BM and fibrillar
## panels. A present/absent split is a split on sequencing depth: 62.6% of pericytes carry
## no AGTR1 count, 63.9% is what 200 abundance-matched genes predict, and detection climbs
## from 12% to 62% across depth deciles (localization/airspace_analysis/_m/agtr1_dropout).
## Every matrix gene is detected more often in deeper cells too, so "AGTR1-detected"
## pericytes look matrix-rich for a technical reason. This script quantifies that, and
## offers the alternative: rank DONORS by AGTR1 counts per transcript sampled.
##
## (1) Donor AGTR1, depth-adjusted. Donors with >= --min-peri pericytes (the donor floor of
##     ras_circuit/_h/07.ras_network.R). rate = log((sum AGTR1 counts + 0.5) / sum library
##     size x 10^4); adjusted = residual of lmer(rate ~ mean log10 depth + (1|study)).
##     Concordance check: the donor random intercept of the count model itself,
##       glmer.nb(agtr1_sum ~ pericyte_state + mean_log10_counts + (1|study) + (1|donor_id)
##                + offset(log(total_sum)))  on donor x subcluster units (>= 5 cells),
##     i.e. basement_membrane/_h/10.agtr1_count_models.R without a matrix predictor.
## (2) Rows. Donor tertiles of the adjusted rate (low / mid / high). Per gene: donor mean
##     log1p-normalised expression and detected fraction over the donor's pericytes,
##     expression z within dataset; the row is the mean over the tertile's donors.
## (3) Continuous test, one row per donor:
##       lmer(gene_z ~ AGTR1_adj_z + mean_log10_counts + (1|study))
##     for every displayed gene and for the BM, fibrillar-collagen, broader fibrillar-ECM
##     and BM - fibrillar scores. BH within block (genes) and within the score family.
## (4) The requested split. Donor x detection-class units (>= 5 cells in BOTH classes):
##       lmer(gene_expr ~ detected + (1|donor_id) + (1|study))            unadjusted
##       lmer(gene_expr ~ detected + mean_log10_counts + (1|donor_id) + (1|study))
##     and the library-size gap between the two classes.
##
## Comparability. bm_metadata's per-cell values are NOT on the scale of
## bm_pseudobulk_celltype.tsv.gz (the rows of the main dot plot): for the same donors the
## pericyte means correlate about 0.94 but differ by up to 1.3 log units, and the cell-type
## pseudobulk caps a unit at 300 cells. The rows written here are therefore PERICYTE-ONLY
## and must not be stacked under the other cell types; the script stops if that changes
## without the note below being revisited.
##
## Reference. AGTR1 and the matrix genes are read in the same cells, so residual capture
## efficiency couples them positively; the matched-gene null for AGTR1 as predictor needs
## null_gene_count_input.tsv.gz (Tier 2). Rows here are read against zero and are
## descriptive. The arbiter for "matrix vs AGTR1" remains agtr1_count_models.tsv with
## agtr1_count_null_summary.tsv.
##
## Run from basement_membrane/_m.

suppressPackageStartupMessages({
    library(optparse); library(data.table); library(lme4); library(lmerTest)
    library(ggplot2); library(patchwork)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--counts", default = "./agtr1_count_input.tsv.gz"),
    make_option("--meta", default = "./bm_metadata.tsv.gz"),
    make_option("--panel", default = "./bm_panel_genes.tsv"),
    make_option("--celltype-pb", dest = "ct_pb", default = "./bm_pseudobulk_celltype.tsv.gz"),
    make_option("--dropout", default = "../../localization/airspace_analysis/_m/agtr1_dropout"),
    make_option("--common", default = "../../ras_circuit/_h/_stats_common.R"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--figdir", default = "../../figures/mechanism"),
    make_option("--min-peri", type = "integer", default = 10L, dest = "min_peri"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells")
)))
source(opt$common)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
O <- function(f) file.path(opt$outdir, paste0("agtr1_depth_rows_", f, ".tsv"))

cnt <- read_req(opt$counts)
bm <- read_req(opt$meta)
if (!identical(cnt$index, bm$index)) stop("count input and bm_metadata are not row-aligned")
setorder(cnt, donor_id, dataset); bm <- bm[match(cnt$index, index)]
zero <- mean(cnt$AGTR1_count == 0)
message(sprintf("pericytes: %d; AGTR1 count == 0 in %d (%.1f%%); detected in %d",
                nrow(cnt), sum(cnt$AGTR1_count == 0), 100 * zero, sum(cnt$AGTR1_count > 0)))
if (abs(zero - 0.626) > 0.002) stop("AGTR1 zero fraction is not the known 62.6%")

## ---- vocabulary: the displayed blocks of figures/_h/basement_membrane_figure.R --------
BLOCK_LEVELS <- c("basement_membrane", "fibrillar_core", "fibrillar_minor", "ambient_tracer")
BLOCK_LABS <- c(basement_membrane = "Basement membrane", fibrillar_core = "Fibrillar I/III",
                fibrillar_minor = "Fibrillar V/XI", ambient_tracer = "Ambient tracer")
blk <- unique(read_req(opt$panel)[, .(gene, block, block_index)])[order(block_index)]
blk <- blk[block %in% BLOCK_LEVELS & paste0(gene, "_expr") %in% names(bm)]
GENES <- blk$gene
BLOCK_OF <- setNames(blk$block, blk$gene)
message(sprintf("genes displayed: %d (%s)", length(GENES),
                paste(sprintf("%s %d", names(table(blk$block)), table(blk$block)), collapse = ", ")))
SCORES <- c("basement_membrane_score", "fibrillar_collagen_score", "fibrillar_ecm_score",
            "bm_minus_fibrillar")
cell <- cbind(cnt[, .(index, donor_id, study, dataset, pericyte_state, log10_total_counts,
                      AGTR1_count, raw_total_counts, basement_membrane_score,
                      fibrillar_collagen_score, fibrillar_ecm_score)],
              bm[, c(paste0(GENES, "_expr"), paste0(GENES, "_detect")), with = FALSE])
cell[, bm_minus_fibrillar := basement_membrane_score - fibrillar_collagen_score]
cell[, agtr1_detected := AGTR1_count > 0]

## ---- comparability guard ------------------------------------------------------------
ctp <- read_req(opt$ct_pb)[ccc_group == "Pericytes"]
g0 <- intersect(GENES, sub("__expr$", "", grep("__expr$", names(ctp), value = TRUE)))
dm <- cell[, lapply(.SD, mean), by = donor_id, .SDcols = paste0(g0, "_expr")]
mm <- merge(ctp[, c("donor_id", paste0(g0, "__expr")), with = FALSE], dm, by = "donor_id")
cmp <- rbindlist(lapply(g0, function(g) data.table(
    gene = g, r = suppressWarnings(cor(mm[[paste0(g, "__expr")]], mm[[paste0(g, "_expr")]])),
    max_abs_diff = max(abs(mm[[paste0(g, "__expr")]] - mm[[paste0(g, "_expr")]])))))
write_tsv_safe(cmp, O("scale_check"))
message(sprintf("cell-type pseudobulk vs bm_metadata, pericyte donor means: median r %.3f, max |diff| %.2f",
                median(cmp$r, na.rm = TRUE), max(cmp$max_abs_diff)))
SAME_SCALE <- max(cmp$max_abs_diff) < 1e-3
if (SAME_SCALE)
    stop("the two tables now agree; revisit the PERICYTE-ONLY restriction before rerunning")

## ---- (1) donor AGTR1, depth-adjusted -------------------------------------------------
## One row per DONOR. Three donors were profiled in two datasets of one study; as in
## 05/10 the donor keeps its first study/dataset label rather than being split.
don <- cell[, c(.(n_cells = .N, agtr1_sum = sum(AGTR1_count), n_pos = sum(AGTR1_count > 0),
                  total_sum = sum(raw_total_counts),
                  mean_log10_counts = mean(log10_total_counts),
                  study = study[1], dataset = dataset[1]),
                lapply(.SD, mean)),
            by = donor_id,
            .SDcols = c(paste0(GENES, "_expr"), paste0(GENES, "_detect"), SCORES)]
don <- don[n_cells >= opt$min_peri]
don[, agtr1_rate := log((agtr1_sum + 0.5) / total_sum * 1e4)]
fit_r <- suppressMessages(lmer(agtr1_rate ~ mean_log10_counts + (1 | study), data = don))
don[, agtr1_adj := resid(fit_r)]
don[, agtr1_adj_z := as.numeric(scale(agtr1_adj))]
don[, agtr1_tertile := cut(agtr1_adj, quantile(agtr1_adj, 0:3 / 3), include.lowest = TRUE,
                           labels = c("low", "mid", "high"))]
message(sprintf("donors (>= %d pericytes): %d from %d studies; tertile sizes %s",
                opt$min_peri, nrow(don), uniqueN(don$study),
                paste(table(don$agtr1_tertile), collapse = "/")))
## concordance with the count model's own donor effect
un <- cell[, .(n_cells = .N, agtr1_sum = sum(AGTR1_count), total_sum = sum(raw_total_counts),
               mean_log10_counts = mean(log10_total_counts), study = study[1]),
           by = .(donor_id, pericyte_state)][n_cells >= opt$min_cells]
un[, pericyte_state := factor(pericyte_state)]
nbw <- character(0)
fit_nb <- tryCatch(withCallingHandlers(suppressMessages(glmer.nb(
    agtr1_sum ~ pericyte_state + mean_log10_counts + (1 | study) + (1 | donor_id) +
        offset(log(total_sum)), data = un)),
    warning = function(w) { nbw <<- c(nbw, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) NULL)
conc <- NA_real_
if (!is.null(fit_nb)) {
    re <- data.table(donor_id = rownames(ranef(fit_nb)$donor_id),
                     nb_donor_blup = ranef(fit_nb)$donor_id[[1]])
    don <- merge(don, re, by = "donor_id", all.x = TRUE)
    conc <- suppressWarnings(cor(don$agtr1_adj, don$nb_donor_blup, method = "spearman",
                                 use = "complete.obs"))
}
depth_left <- suppressWarnings(cor.test(don$agtr1_adj, don$mean_log10_counts, method = "spearman"))
depth_raw <- suppressWarnings(cor.test(don$n_pos / don$n_cells, don$mean_log10_counts,
                                       method = "spearman"))
summ1 <- data.table(
    quantity = c("n_donors", "n_studies", "min_pericytes_per_donor",
                 "spearman_adj_rate_vs_NB_donor_BLUP", "n_donors_with_BLUP", "NB_fit_warnings",
                 "spearman_adj_rate_vs_depth", "spearman_detected_fraction_vs_depth",
                 "p_detected_fraction_vs_depth"),
    value = c(nrow(don), uniqueN(don$study), opt$min_peri, sprintf("%.3f", conc),
              sum(is.finite(don$nb_donor_blup)),
              gsub("\\s+", " ", paste(unique(nbw), collapse = " | ")),
              sprintf("%.3f", depth_left$estimate), sprintf("%.3f", depth_raw$estimate),
              sprintf("%.3g", depth_raw$p.value)))
write_tsv_safe(summ1, O("donor_measure"))
print(summ1)

## ---- (2) tertile rows -------------------------------------------------------------------
for (g in GENES) don[[paste0(g, "_z")]] <- z_within_dataset(don[[paste0(g, "_expr")]], don$dataset)
for (s in SCORES) don[[paste0(s, "_z")]] <- z_within_dataset(don[[s]], don$dataset)
tert <- rbindlist(lapply(GENES, function(g) don[, .(
    gene = g, block = BLOCK_OF[[g]], n_donors = .N, n_pericytes = sum(n_cells),
    expr = mean(get(paste0(g, "_expr"))), expr_z = mean(get(paste0(g, "_z"))),
    detect = mean(get(paste0(g, "_detect")))), by = .(row = agtr1_tertile)]))
tert[, row_set := "donor AGTR1, depth-adjusted tertile"]

## ---- (3) continuous test ----------------------------------------------------------------
cont1 <- function(ycol, label, fam) {
    fit <- try(suppressMessages(lmer(as.formula(paste(
        ycol, "~ agtr1_adj_z + mean_log10_counts + (1|study)")), data = don)), silent = TRUE)
    if (inherits(fit, "try-error")) return(NULL)
    co <- summary(fit)$coefficients["agtr1_adj_z", ]
    data.table(feature = label, family = fam, estimate = co[["Estimate"]], SE = co[["Std. Error"]],
               ci_lo = co[["Estimate"]] - 1.96 * co[["Std. Error"]],
               ci_hi = co[["Estimate"]] + 1.96 * co[["Std. Error"]],
               p_value = co[["Pr(>|t|)"]], n_donors = nrow(don), singular = isSingular(fit))
}
cont <- rbind(
    rbindlist(lapply(GENES, function(g) cont1(paste0(g, "_z"), g, BLOCK_OF[[g]]))),
    rbindlist(lapply(SCORES, function(s) cont1(paste0(s, "_z"), s, "panel_score"))))
cont[, p_BH := p.adjust(p_value, "BH"), by = family]
cont[, note := "SD of the dataset-centred donor mean per SD of depth-adjusted donor AGTR1; read against zero"]
write_tsv_safe(cont, O("continuous"))
print(cont[, .(feature, family, estimate = round(estimate, 3), ci_lo = round(ci_lo, 3),
               ci_hi = round(ci_hi, 3), p_value = signif(p_value, 3), p_BH = signif(p_BH, 3))],
      nrows = 100)

## ---- (4) detected vs undetected ----------------------------------------------------------
lib <- cell[, .(n_cells = .N, median_library = as.numeric(median(raw_total_counts)),
                mean_log10_library = mean(log10_total_counts)), by = agtr1_detected]
wl <- wilcox.test(log10_total_counts ~ agtr1_detected, data = cell)
dd <- file.path(opt$dropout, "detection_by_depth.tsv")
dec <- if (file.exists(dd)) fread(dd) else NULL
confound <- data.table(
    quantity = c("n_detected", "n_undetected", "median_library_detected",
                 "median_library_undetected", "fold_median_library",
                 "wilcoxon_p_log10_library", "detection_rate_lowest_depth_decile",
                 "detection_rate_highest_depth_decile", "matched_gene_rate_lowest_decile",
                 "matched_gene_rate_highest_decile"),
    value = c(lib[agtr1_detected == TRUE, n_cells], lib[agtr1_detected == FALSE, n_cells],
              lib[agtr1_detected == TRUE, median_library], lib[agtr1_detected == FALSE, median_library],
              round(lib[agtr1_detected == TRUE, median_library] /
                        lib[agtr1_detected == FALSE, median_library], 3),
              signif(wl$p.value, 3),
              if (is.null(dec)) NA else round(dec[depth_bin == 1, obs_rate], 4),
              if (is.null(dec)) NA else round(dec[depth_bin == 10, obs_rate], 4),
              if (is.null(dec)) NA else round(dec[depth_bin == 1, matched_rate], 4),
              if (is.null(dec)) NA else round(dec[depth_bin == 10, matched_rate], 4)))
write_tsv_safe(confound, O("detection_confound"))
print(confound)

du <- cell[, c(.(n_cells = .N, mean_log10_counts = mean(log10_total_counts), study = study[1],
                 dataset = dataset[1]), lapply(.SD, mean)),
           by = .(donor_id, agtr1_detected),
           .SDcols = c(paste0(GENES, "_expr"), paste0(GENES, "_detect"), SCORES)]
du <- du[n_cells >= opt$min_cells]
du <- du[donor_id %in% du[, .N, by = donor_id][N == 2, donor_id]]
message(sprintf("detected/undetected units (>= %d cells in both classes): %d donors",
                opt$min_cells, uniqueN(du$donor_id)))
det1 <- function(ycol, label, fam) {
    rbindlist(lapply(c("unadjusted", "depth_adjusted"), function(sp) {
        rhs <- if (sp == "unadjusted") "agtr1_detected" else "agtr1_detected + mean_log10_counts"
        fit <- try(suppressMessages(lmer(as.formula(paste(
            ycol, "~", rhs, "+ (1|donor_id) + (1|study)")), data = du)), silent = TRUE)
        if (inherits(fit, "try-error")) return(NULL)
        co <- summary(fit)$coefficients["agtr1_detectedTRUE", ]
        data.table(feature = label, family = fam, spec = sp, estimate = co[["Estimate"]],
                   SE = co[["Std. Error"]], p_value = co[["Pr(>|t|)"]],
                   sd_outcome = sd(du[[ycol]]), n_units = nrow(du),
                   n_donors = uniqueN(du$donor_id), singular = isSingular(fit))
    }))
}
dett <- rbind(
    rbindlist(lapply(GENES, function(g) det1(paste0(g, "_expr"), g, BLOCK_OF[[g]]))),
    rbindlist(lapply(SCORES, function(s) det1(s, s, "panel_score"))))
dett[, estimate_sd := estimate / sd_outcome]
dett[, p_BH := p.adjust(p_value, "BH"), by = .(family, spec)]
dett[, note := "detected - undetected, same donors; log1p-normalised expression or score units"]
write_tsv_safe(dett, O("detected_vs_undetected"))
w <- dcast(dett, feature + family ~ spec, value.var = c("estimate_sd", "p_BH"))
print(w, nrows = 100)
shr <- w[family != "panel_score" & family != "ambient_tracer",
         .(median_unadjusted_sd = median(estimate_sd_unadjusted),
           median_depth_adjusted_sd = median(estimate_sd_depth_adjusted),
           n_BH_unadjusted = sum(p_BH_unadjusted < 0.05),
           n_BH_depth_adjusted = sum(p_BH_depth_adjusted < 0.05), n_genes = .N)]
write_tsv_safe(shr, O("detected_vs_undetected_summary"))
print(shr)

## rows for the requested version: all cells of each class, donor-mean then averaged, with
## expression z taken within dataset over the SAME donor x class units as the tertile rows
dr <- cell[, c(.(n_cells = .N, dataset = dataset[1]), lapply(.SD, mean)),
           by = .(donor_id, agtr1_detected),
           .SDcols = c(paste0(GENES, "_expr"), paste0(GENES, "_detect"))][n_cells >= opt$min_cells]
dr <- dr[donor_id %in% unique(du$donor_id)]          # the same paired donors as the models
for (g in GENES) dr[[paste0(g, "_z")]] <- z_within_dataset(dr[[paste0(g, "_expr")]], dr$dataset)
detrow <- rbindlist(lapply(GENES, function(g) dr[, .(
    gene = g, block = BLOCK_OF[[g]], n_donors = .N, n_pericytes = sum(n_cells),
    expr = mean(get(paste0(g, "_expr"))), expr_z = mean(get(paste0(g, "_z"))),
    detect = mean(get(paste0(g, "_detect")))),
    by = .(row = fifelse(agtr1_detected, "AGTR1 detected", "AGTR1 undetected"))]))
detrow[, row_set := "cells split by AGTR1 detection (depth-confounded)"]
rows <- rbind(tert, detrow)
write_tsv_safe(rows, O("dotplot_rows"))

## ---- (5) figure --------------------------------------------------------------------------
theme_ms <- function(base = 7) theme_bw(base_size = base) +
    theme(plot.title = element_blank(), panel.grid.minor = element_blank(),
          axis.text = element_text(colour = "black"), axis.title = element_text(colour = "black"),
          strip.background = element_blank())
BLOCK_COL <- c(basement_membrane = "#0072B2", fibrillar_core = "#D55E00",
               fibrillar_minor = "#E69F00", ambient_tracer = "#999999")
rows[, gene := factor(gene, levels = GENES)]
rows[, block := factor(block, levels = BLOCK_LEVELS, labels = BLOCK_LABS)]
Z_LIM <- c(-1, 1) * max(0.25, ceiling(max(abs(rows$expr_z)) * 20) / 20)
dot_rows <- function(d, levels, labs) {
    d <- copy(d)[, row := factor(row, levels = rev(levels), labels = rev(labs))]
    ggplot(d, aes(gene, row)) +
        geom_point(aes(size = detect, fill = expr_z), shape = 21, stroke = 0.15, colour = "grey30") +
        facet_grid(. ~ block, scales = "free_x", space = "free_x") +
        scale_fill_gradient2(low = "#3B4CC0", mid = "white", high = "#B40426", midpoint = 0,
                             limits = Z_LIM, oob = scales::squish,
                             name = "Expression\n(z within dataset,\npericytes only)") +
        scale_size_continuous(range = c(0.3, 3.4), limits = c(0, 1), name = "Detected\nfraction") +
        labs(x = NULL, y = NULL) + theme_ms() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.key.size = unit(0.3, "cm"),
              panel.spacing.x = unit(0.18, "cm"), strip.text = element_text(face = "bold", size = 6.5))
}
nt <- don[, .N, by = agtr1_tertile][order(agtr1_tertile)]
pA <- dot_rows(rows[row_set %like% "tertile"], c("high", "mid", "low"),
               sprintf("Pericytes, donor AGTR1 %s (n = %d)", c("high", "mid", "low"),
                       nt[match(c("high", "mid", "low"), agtr1_tertile), N]))
pB <- dot_rows(rows[row_set %like% "detection"], c("AGTR1 detected", "AGTR1 undetected"),
               sprintf("Pericytes, AGTR1 %s cells (n = %d donors)", c("detected", "undetected"),
                       uniqueN(dr$donor_id)))
cg <- cont[family != "panel_score"]
cg[, `:=`(gene = factor(feature, levels = GENES),
          block = factor(family, levels = BLOCK_LEVELS, labels = BLOCK_LABS), sig = p_BH < 0.05)]
pC <- ggplot(cg, aes(gene, estimate, colour = block)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_linerange(aes(ymin = ci_lo, ymax = ci_hi), linewidth = 0.35) +
    geom_point(aes(shape = sig), size = 1.3, fill = "white") +
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = setNames(BLOCK_COL, BLOCK_LABS[names(BLOCK_COL)]), guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), name = NULL,
                       labels = c(`TRUE` = "BH < 0.05", `FALSE` = "n.s."), drop = FALSE) +
    labs(x = NULL, y = "SD per SD of donor AGTR1\n(depth-adjusted)") + theme_ms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.key.size = unit(0.3, "cm"),
          panel.spacing.x = unit(0.18, "cm"), strip.text = element_text(face = "bold", size = 6.5))
dg <- dett[family != "panel_score"]
dg[, `:=`(gene = factor(feature, levels = GENES),
          block = factor(family, levels = BLOCK_LEVELS, labels = BLOCK_LABS),
          spec = factor(spec, levels = c("unadjusted", "depth_adjusted"),
                        labels = c("Unadjusted", "Depth-adjusted")))]
pD <- ggplot(dg, aes(gene, estimate_sd, colour = spec, group = spec)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_linerange(aes(ymin = (estimate - 1.96 * SE) / sd_outcome,
                       ymax = (estimate + 1.96 * SE) / sd_outcome),
                   position = position_dodge(width = 0.55), linewidth = 0.35) +
    geom_point(position = position_dodge(width = 0.55), size = 1.1) +
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    scale_colour_manual(values = c(Unadjusted = "#999999", `Depth-adjusted` = "#009E73"), name = NULL) +
    labs(x = NULL, y = "Detected - undetected (SD)") + theme_ms() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.key.size = unit(0.3, "cm"),
          panel.spacing.x = unit(0.18, "cm"), strip.text = element_text(face = "bold", size = 6.5))
fig <- pA / pC / pB / pD + plot_layout(heights = c(1.1, 1.3, 0.85, 1.3)) +
    plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 10))
dir.create(opt$figdir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(opt$figdir, "figureS_agtr1_depth_rows.pdf"), fig, width = 9.5, height = 8.2,
       device = cairo_pdf)
ggsave(file.path(opt$figdir, "figureS_agtr1_depth_rows.png"), fig, width = 9.5, height = 8.2, dpi = 350)
message("wrote figureS_agtr1_depth_rows.{pdf,png} to ", normalizePath(opt$figdir))

cat("\nReproducibility information:\n"); print(sessionInfo())
