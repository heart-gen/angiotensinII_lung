## EXPLORATORY -- matched-null reading of the TGF-beta readouts in 15.tgfb_angii_joint.R,
## and the same models for an independently derived TGF-beta score.
##
## 15 reads every TGF-beta coefficient against zero. Here each coefficient is compared with
## the coefficients of control readouts of equal sparsity, fitted through the IDENTICAL
## model (unit = donor x pericyte_state, >= 5 cells; scores z within dataset;
## lmer(outcome_z ~ predictors + mean_log10_counts + (1|donor_id) + (1|study))).
##
## Readouts and their nulls
##   progeny_TGFb, tf_SMAD2, tf_SMAD3   ULM activities; nulls keep the target weights and swap
##                                      each target for a detection-matched gene (17)
##   tgfb_smad_score, tgfb_ieg_score    curated arms; nulls from basement_membrane/_h/11
##                                      (1,000 detection-matched panels per arm)
##   hallmark_indep                     Hallmark TGF_BETA_SIGNALING pruned of every gene in the
##                                      Ang II signature, the state / matrix panels, PROGENy
##                                      TGFb and CollecTRI SMAD2/3 (17); 1,000 matched panels
##   hallmark_relaxed                   same set pruned as 03 prunes only; overlaps PROGENy, so
##                                      it is NOT independent; no null, read against zero
##
## For every readout x outcome:
##   single   outcome ~ readout                         null: outcome ~ null readout
##   joint    outcome ~ response + readout
##              readout term   null: outcome ~ response + null readout
##              response term  null: outcome ~ null Ang II panel (04) + readout
## p_emp is emp_p() of _stats_common.R: two-sided about the null centre. null_z is
## (estimate - null mean) / null SD.
##
## Outcomes: BM - fibrillar collagen, BM, fibrillar collagen, BM - broader fibrillar ECM, the
## activated/migratory, contractile and inflammatory programme scores, and (single only) the
## Ang II response itself.
##
## A readout whose null table is not on disk is fitted against zero only and flagged
## (null_available = FALSE), never dropped.
##
## Run from ras_circuit/_m.

suppressPackageStartupMessages({
    library(optparse); library(data.table); library(lme4); library(lmerTest); library(parallel)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--units", default = "./at1r_unit_pseudobulk.tsv.gz"),
    make_option("--readout-units", dest = "readout_units", default = "./tgfb_readout_units.tsv.gz"),
    make_option("--readout-null", dest = "readout_null", default = "./tgfb_readout_null_pseudobulk.tsv.gz"),
    make_option("--curated-null", dest = "curated_null",
                default = "../../basement_membrane/_m/tgfb_null_pseudobulk.tsv.gz"),
    make_option("--at1r-null", dest = "at1r_null", default = "./at1r_null_pseudobulk.tsv.gz"),
    make_option("--continuum", default = "../../pericyte_states/_m/continuum_metadata.tsv.gz"),
    make_option("--bm-meta", dest = "bm_meta", default = "../../basement_membrane/_m/bm_metadata.tsv.gz"),
    make_option("--ref-joint", dest = "ref_joint", default = "./stats_data/tgfb_angii_joint.tsv"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells"),
    make_option("--max-null", type = "integer", default = 1000L, dest = "max_null")
)))
source("../_h/_stats_common.R")
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
CORES <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
O <- function(f) file.path(opt$outdir, paste0("tgfb_null_", f, ".tsv"))

## ---- unit table: identical construction to 15 ------------------------------------------
pb <- read_req(opt$units)
key <- function(d) d[, `:=`(donor_id = as.character(donor_id),
                            pericyte_state = as.character(pericyte_state))]
key(pb)
cont <- read_req(opt$continuum); setnames(cont, 1, "index")
bmm <- read_req(opt$bm_meta)
PROG <- c("activated_migratory_score", "synthetic_contractile_score", "inflammatory_score")
CUR <- c("tgfb_smad_score", "tgfb_ieg_score")
cell <- merge(cont[, c("index", "donor_id", "pericyte_state", PROG), with = FALSE],
              bmm[, c("index", CUR), with = FALSE], by = "index")
add <- cell[, c(.(n_chk = .N), lapply(.SD, mean)), by = .(donor_id, pericyte_state),
            .SDcols = c(PROG, CUR)]
key(add)
pb <- merge(pb, add, by = c("donor_id", "pericyte_state"), all.x = TRUE)
if (anyNA(pb$n_chk) || any(pb$n_chk != pb$n_cells))
    stop("cell-level tables do not reproduce the unit sizes of at1r_unit_pseudobulk")
pb[, `:=`(bm_minus_fib = basement_membrane_score - fibrillar_collagen_score,
          bm_minus_fibecm = basement_membrane_score - fibrillar_ecm_score)]
HM <- character(0)
if (file.exists(opt$readout_units)) {
    ru <- key(read_req(opt$readout_units))
    pb <- merge(pb, ru, by = c("donor_id", "pericyte_state"), all.x = TRUE, suffixes = c("", "_ru"))
    if (anyNA(pb$n_cells_ru) || any(pb$n_cells_ru != pb$n_cells))
        stop("tgfb_readout_units does not reproduce the unit sizes")
    ## the recomputed ULM unit means must equal the stored ones
    for (v in c("progeny_TGFb", "tf_SMAD2", "tf_SMAD3")) {
        d <- max(abs(pb[[v]] - pb[[paste0("ulm_", v)]]))
        message(sprintf("unit-level reproduction of %s: max |diff| = %.3g", v, d))
        if (d > 1e-3) stop("recomputed ULM unit means differ from at1r_unit_pseudobulk: ", v)
    }
    HM <- c("hallmark_indep_score", "hallmark_relaxed_score")
} else message("no tgfb_readout_units.tsv.gz: Hallmark readouts skipped")
MATRIX <- c("bm_minus_fib", "basement_membrane_score", "fibrillar_collagen_score", "bm_minus_fibecm")
ULMR <- c("progeny_TGFb", "tf_SMAD2", "tf_SMAD3")
for (v in c(MATRIX, PROG, CUR, HM, "at1r_response_score"))
    pb[[paste0(v, "_z")]] <- z_within_dataset(pb[[v]], pb$dataset)
message(sprintf("units: %d from %d donors, %d studies", nrow(pb), uniqueN(pb$donor_id),
                uniqueN(pb$study)))
AT1R <- "at1r_response_score_z"

## ---- null tables, z-scored within dataset exactly like the readout they stand in for ------
## (the unit table carries progeny_*_z / tf_*_z, which are z_within_dataset of the unit means)
load_null <- function(file, prefix, zscore) {
    if (!file.exists(file)) return(NULL)
    hdr <- names(fread(file, nrows = 0))
    cols <- grep(paste0("^", prefix), hdr, value = TRUE)
    if (!length(cols)) return(NULL)
    cols <- head(cols, opt$max_null)
    nl <- key(fread(file, select = c("donor_id", "pericyte_state", cols)))
    m <- merge(pb[, .(donor_id, pericyte_state, dataset)], nl, by = c("donor_id", "pericyte_state"),
               sort = FALSE)
    if (nrow(m) != nrow(pb)) stop("null table ", file, " does not cover the units")
    m <- m[pb[, .(donor_id, pericyte_state)], on = c("donor_id", "pericyte_state")]
    M <- as.matrix(m[, ..cols])
    if (zscore) M <- apply(M, 2, z_within_dataset, g = m$dataset)
    M
}
READOUTS <- list(
    progeny_TGFb = list(col = "progeny_TGFb_z", null = load_null(opt$readout_null, "null_progeny_TGFb_", TRUE)),
    tf_SMAD2 = list(col = "tf_SMAD2_z", null = load_null(opt$readout_null, "null_tf_SMAD2_", TRUE)),
    tf_SMAD3 = list(col = "tf_SMAD3_z", null = load_null(opt$readout_null, "null_tf_SMAD3_", TRUE)),
    tgfb_smad_score = list(col = "tgfb_smad_score_z", null = load_null(opt$curated_null, "null_smad_", TRUE)),
    tgfb_ieg_score = list(col = "tgfb_ieg_score_z", null = load_null(opt$curated_null, "null_ieg_", TRUE)))
if (length(HM)) {
    READOUTS$hallmark_indep <- list(col = "hallmark_indep_score_z",
                                    null = load_null(opt$readout_null, "null_hallmark_indep_", TRUE))
    READOUTS$hallmark_relaxed <- list(col = "hallmark_relaxed_score_z", null = NULL)
}
A1N <- load_null(opt$at1r_null, "null_at1r_", TRUE)
if (is.null(A1N)) stop("Ang II null panels not found: ", opt$at1r_null)
for (r in names(READOUTS))
    message(sprintf("readout %-16s null panels: %s", r,
                    if (is.null(READOUTS[[r]]$null)) "NONE" else ncol(READOUTS[[r]]$null)))

fit1 <- function(y, X) {
    d <- cbind(pb[, .(donor_id, study, mean_log10_counts)], y = y, X)
    f <- as.formula(paste("y ~", paste(colnames(X), collapse = " + "),
                          "+ mean_log10_counts + (1|donor_id) + (1|study)"))
    suppressWarnings(suppressMessages(lmer(f, data = d)))
}
obs_row <- function(fit, term) {
    co <- summary(fit)$coefficients
    data.table(estimate = co[term, "Estimate"], SE = co[term, "Std. Error"],
               p_value = co[term, "Pr(>|t|)"], singular = isSingular(fit))
}
null_betas <- function(y, N, fixed = NULL) unlist(mclapply(seq_len(ncol(N)), function(k) {
    X <- cbind(nullx = N[, k], fixed)
    fit <- try(fit1(y, X), silent = TRUE)
    if (inherits(fit, "try-error")) NA_real_ else fixef(fit)[["nullx"]]
}, mc.cores = CORES))
add_null <- function(r, nv) {
    if (is.null(nv)) return(r[, `:=`(null_available = FALSE, n_null = 0L, null_mean = NA_real_,
                                     null_sd = NA_real_, null_z = NA_real_, p_emp = NA_real_)])
    r[, `:=`(null_available = TRUE, n_null = sum(is.finite(nv)), null_mean = mean(nv, na.rm = TRUE),
             null_sd = sd(nv, na.rm = TRUE),
             null_z = (estimate - mean(nv, na.rm = TRUE)) / sd(nv, na.rm = TRUE),
             p_emp = emp_p(estimate, nv))]
}

OUT_J <- paste0(c(MATRIX, PROG), "_z")
OUT_S <- c(OUT_J, AT1R)
single <- list(); joint <- list()
for (rn in names(READOUTS)) {
    R <- READOUTS[[rn]]; x <- pb[[R$col]]
    for (y in OUT_S) {
        f <- fit1(pb[[y]], cbind(readout = x))
        r <- cbind(data.table(readout = rn, outcome = y, spec = "single", term = "tgfb_readout"),
                   obs_row(f, "readout"))
        single[[length(single) + 1]] <- add_null(r, if (is.null(R$null)) NULL else null_betas(pb[[y]], R$null))
    }
    for (y in OUT_J) {
        f <- fit1(pb[[y]], cbind(response = pb[[AT1R]], readout = x))
        r1 <- cbind(data.table(readout = rn, outcome = y, spec = "joint", term = "tgfb_readout"),
                    obs_row(f, "readout"))
        r1 <- add_null(r1, if (is.null(R$null)) NULL else
            null_betas(pb[[y]], R$null, cbind(response = pb[[AT1R]])))
        r2 <- cbind(data.table(readout = rn, outcome = y, spec = "joint", term = "angII_response"),
                    obs_row(f, "response"))
        r2 <- add_null(r2, null_betas(pb[[y]], A1N, cbind(readout = x)))
        joint[[length(joint) + 1]] <- rbind(r1, r2)
    }
    message("done: ", rn)
}
single <- rbindlist(single); joint <- rbindlist(joint)
for (d in list(single, joint)) d[, `:=`(n_units = nrow(pb), n_donors = uniqueN(pb$donor_id))]

## ---- reproduction gate against 15 --------------------------------------------------------
ref <- read_req(opt$ref_joint)[spec == "joint"]
ref[, readout := sub("_z$", "", readout)]
ref[, term2 := fifelse(role == "angII_response", "angII_response", "tgfb_readout")]
g <- merge(joint[, .(readout, outcome, term, estimate)],
           ref[, .(readout, outcome, term = term2, ref = estimate)], by = c("readout", "outcome", "term"))
message(sprintf("joint-model reproduction of 15: %d rows, max |diff| = %.3g", nrow(g),
                max(abs(g$estimate - g$ref))))
if (nrow(g) < 20 || max(abs(g$estimate - g$ref)) > 1e-6)
    stop("joint coefficients do not reproduce tgfb_angii_joint.tsv")

note <- "p_emp two-sided about the null centre; null = detection-matched control readouts fitted through the same model"
single[, note := note]; joint[, note := note]
write_tsv_safe(single, O("single")); write_tsv_safe(joint, O("joint"))
options(width = 220)
print(single[, .(readout, outcome, estimate = round(estimate, 3), p = signif(p_value, 2),
                 null_mean = round(null_mean, 3), null_sd = round(null_sd, 3),
                 z = round(null_z, 2), p_emp = signif(p_emp, 2))], nrows = 200)
print(joint[, .(readout, outcome, term, estimate = round(estimate, 3), p = signif(p_value, 2),
                null_mean = round(null_mean, 3), null_sd = round(null_sd, 3),
                z = round(null_z, 2), p_emp = signif(p_emp, 2))], nrows = 400)

cat("\nReproducibility information:\n"); print(sessionInfo())
