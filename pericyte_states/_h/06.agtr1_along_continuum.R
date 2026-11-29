## Where does P3 sit on the pericyte continuum, and does AGTR1 fall along the
## continuum in the no-imputation count model?
##
## Why: Figure 2D shows AGTR1 highest in the basement-membrane subcluster P3 on the
## dropout-aware lenses, while Figure 2F shows AGTR1 declining along pseudotime on the
## raw and denoised lenses only. Two things were never computed: P3's numeric position
## on the axis, and the pseudotime trend on the count model that arbitrates every other
## AGTR1 claim in this repository.
##
## Unit and model follow basement_membrane/_h/10.agtr1_count_models.R: AGTR1 integer
## counts as the NB GLMM response with offset(log(library size)), depth as a covariate,
## (1|study) + (1|donor_id), and a Poisson + OLRE fallback recorded in `model`.
##
##   cell_overall       AGTR1_count ~ pseudotime
##   cell_mundlak       pseudotime split into donor mean and within-donor deviation
##                      (Figure 2F is a between-donor statistic; this separates the two)
##   cell_within_state  + pericyte_state fixed effect: is there a trend inside subclusters?
##   cell_state_<k>     the same slope fitted within each subcluster with enough donors
##   pseudobulk         donor x subcluster units, the unit of Figure 2D
##   detection          binomial GLMM on the same units; no count distribution assumed
##
## Reference: these are read against zero. The count model's matched-gene null was
## centred at about zero for the BM endpoints (agtr1_count_null_summary.tsv), but a
## matched null for THIS predictor needs null_gene_count_input.tsv.gz, which is not in
## the Tier 1 transfer list. Treat a marginal result as provisional until that is run.
##
## Run from pericyte_states/_m. Pseudotime orders transcriptional similarity; it is not
## time.

suppressPackageStartupMessages({ library(optparse); library(data.table); library(lme4) })

opt <- parse_args(OptionParser(option_list = list(
    make_option("--continuum", default = "./continuum_metadata.tsv.gz"),
    make_option("--counts", default = "../../basement_membrane/_m/agtr1_count_input.tsv.gz"),
    make_option("--common", default = "../../ras_circuit/_h/_stats_common.R",
                help = "shared tidy_row / read_req / write_tsv_safe helpers"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells"),
    make_option("--min-donors", type = "integer", default = 20L, dest = "min_donors",
                help = "donors a subcluster needs for its own slope (P4, P5 have 13 and 4)")
)))
source(opt$common)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

cont <- read_req(opt$continuum); setnames(cont, 1, "index")
cnt <- read_req(opt$counts)
d <- merge(cnt, cont[, .(index, state_cont = pericyte_state, dpt_pseudotime)], by = "index")
if (nrow(d) != nrow(cnt))
    stop(sprintf("joined %d of %d count-table cells; barcodes do not match", nrow(d), nrow(cnt)))
if (any(d$state_cont != d$pericyte_state)) stop("the two tables disagree on pericyte_state")
d <- d[is.finite(dpt_pseudotime)]
message(sprintf("cells: %d | donors: %d", nrow(d), uniqueN(d$donor_id)))

## ---- (A) where each subcluster sits ------------------------------------------------
Q <- function(x, p) as.numeric(quantile(x, p, names = FALSE))
by_state <- d[, .(n_cells = .N, n_donors = uniqueN(donor_id), pt_min = min(dpt_pseudotime),
                  pt_q25 = Q(dpt_pseudotime, .25), pt_median = median(dpt_pseudotime),
                  pt_q75 = Q(dpt_pseudotime, .75), pt_max = max(dpt_pseudotime)),
              by = pericyte_state]
## The donor-weighted median stops one large donor from setting a subcluster's position.
dm <- d[, .(n = .N, m = median(dpt_pseudotime)), by = .(donor_id, pericyte_state)][n >= opt$min_cells]
by_state <- merge(by_state, dm[, .(pt_median_of_donor_medians = median(m),
                                   n_donors_ge_min_cells = .N), by = pericyte_state],
                  by = "pericyte_state", all.x = TRUE)
setorder(by_state, pt_median)
write_tsv_safe(by_state, file.path(opt$outdir, "agtr1_continuum_by_state.tsv"))
print(by_state)

## ---- (B) AGTR1 along the axis -----------------------------------------------------
pt_mean <- mean(d$dpt_pseudotime); pt_sd <- sd(d$dpt_pseudotime)
d[, dpt_z := (dpt_pseudotime - pt_mean) / pt_sd]
d[, donor_pt := mean(dpt_pseudotime), by = donor_id]
d[, `:=`(pt_between = (donor_pt - pt_mean) / pt_sd, pt_within = (dpt_pseudotime - donor_pt) / pt_sd)]
d[, pericyte_state := factor(pericyte_state)]

fit_nb <- function(rhs, data, resp, off, preds, level, spec) {
    n <- nrow(data); nd <- uniqueN(data$donor_id)
    f_nb <- as.formula(sprintf("%s ~ %s + (1|study) + (1|donor_id) + offset(log(%s))", resp, rhs, off))
    f_po <- as.formula(sprintf("%s ~ %s + (1|study) + (1|donor_id) + (1|olre) + offset(log(%s))",
                               resp, rhs, off))
    fit <- tryCatch(suppressMessages(glmer.nb(f_nb, data = data)),
                    error = function(e) NULL, warning = function(w) NULL)
    model <- "NB GLMM"; note <- ""
    if (is.null(fit)) {
        message("  glmer.nb failed for ", spec, "; falling back to Poisson + OLRE")
        data <- copy(data)[, olre := factor(seq_len(.N))]
        fit <- tryCatch(suppressMessages(glmer(f_po, data = data, family = poisson)),
                        error = function(e) NULL)
        model <- "Poisson+OLRE"; note <- "glmer.nb did not converge"
    }
    rbindlist(lapply(preds, function(p) tidy_row(fit, p, level, model, n, nd, note = note, spec = spec)))
}

COV <- "log10_total_counts"
res <- list(
    fit_nb(paste("dpt_z +", COV), d, "AGTR1_count", "raw_total_counts", "dpt_z", "cell", "cell_overall"),
    fit_nb(paste("pt_between + pt_within +", COV), d, "AGTR1_count", "raw_total_counts",
           c("pt_between", "pt_within"), "cell", "cell_mundlak"),
    fit_nb(paste("dpt_z + pericyte_state +", COV), d, "AGTR1_count", "raw_total_counts", "dpt_z",
           "cell", "cell_within_state"))

for (k in by_state[n_donors_ge_min_cells >= opt$min_donors, as.character(pericyte_state)])
    res[[length(res) + 1]] <- fit_nb(paste("dpt_z +", COV), d[pericyte_state == k], "AGTR1_count",
                                     "raw_total_counts", "dpt_z", "cell", paste0("cell_state_", k))

## ---- (C) the donor x subcluster unit of Figure 2D ----------------------------------
pb <- d[, .(n_cells = .N, agtr1_sum = sum(AGTR1_count), n_pos = sum(AGTR1_count > 0),
            total_sum = sum(raw_total_counts), mean_log10_counts = mean(log10_total_counts),
            mean_pt = mean(dpt_pseudotime), study = study[1], dataset = dataset[1]),
        by = .(donor_id, pericyte_state)][n_cells >= opt$min_cells]
pb[, mean_pt_z := (mean_pt - mean(mean_pt)) / sd(mean_pt)]
res[[length(res) + 1]] <- fit_nb("mean_pt_z + mean_log10_counts", pb, "agtr1_sum", "total_sum",
                                 "mean_pt_z", "pseudobulk", "pseudobulk")
bin <- tryCatch(suppressMessages(glmer(
    cbind(n_pos, n_cells - n_pos) ~ mean_pt_z + mean_log10_counts + (1|study) + (1|donor_id),
    data = pb, family = binomial)), error = function(e) NULL)
res[[length(res) + 1]] <- tidy_row(bin, "mean_pt_z", "pseudobulk", "binomial GLMM", nrow(pb),
                                   uniqueN(pb$donor_id), spec = "detection")

out <- rbindlist(res, fill = TRUE)
out[, p_BH := p.adjust(p_value, "BH")]
write_tsv_safe(out, file.path(opt$outdir, "agtr1_continuum_count_models.tsv"))
print(out[, .(spec, predictor, model, estimate, SE, p_value, p_BH, n_units, n_donors)])

cat("\nReproducibility information:\n"); print(sessionInfo())
