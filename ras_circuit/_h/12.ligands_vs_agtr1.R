## Do donors with more pericyte AGTR1 express more of the Figure 5F ligands?
##
## Figure 5F was built on whole pericytes, with no AGTR1 split or weighting, so as drawn
## it says nothing about AGTR1. This asks the question directly. For each receiver's
## top-K ligands (the set 10.outgoing_donor_validation.R validated):
##
##   primary    lmer(ligand_z ~ AGTR1_z + sender_depth + (1|study))
##   _detect    same, with AGTR1 as donor detection fraction
##   _healthy   primary on Healthy donors only
##
## Null: 1,000 composites of the same size, each ligand replaced by a random gene from
## its detection-matched pool of pericyte-expressed NON-ligand genes (09 wrote the
## pools). A panel score read against zero is not a claim in this repository, and
## AGTR1 and the ligands are measured in the same cells, so shared depth and ambient
## RNA couple them; p_emp against the null's own centre is the test to read.
##
## Limits: this is an association across donors in transcript abundance. AGTR1 here is
## log1p(mean CP10K), not the count model. Receivers share ligands, so the six rows are
## not independent. A positive result would link receptor LEVEL to ligand EXPRESSION
## and would not show that AT1R signalling drives those ligands.
##
## Run from ras_circuit/_m. No disease claim is made; disease_group only selects _healthy.

suppressPackageStartupMessages({
    library(optparse); library(data.table); library(lme4); library(lmerTest)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--outgoing", default = "./outgoing_pseudobulk.tsv.gz"),
    make_option("--ras", default = "./ras_circuit_pseudobulk.tsv.gz"),
    make_option("--design", default = "./nichenet_outgoing/outgoing_validation_design.tsv"),
    make_option("--common", default = "../_h/_stats_common.R"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells"),
    make_option("--n-null", type = "integer", default = 1000L, dest = "n_null"),
    make_option("--seed", type = "integer", default = 13L)
)))
source(opt$common)
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)

SENDER <- "Pericytes"
out <- read_req(opt$outgoing)[ccc_group == SENDER & n_cells >= opt$min_cells]
ras <- read_req(opt$ras)[ccc_group == SENDER & n_cells >= opt$min_cells]
des <- read_req(opt$design)
if (!all(c("AGTR1__expr", "AGTR1__detect") %in% names(ras)))
    stop("AGTR1 columns are absent from the RAS pseudobulk")
if (uniqueN(out$donor_id) != nrow(out)) stop("expected one Pericytes row per donor")

units <- merge(out, ras[, .(donor_id, AGTR1__expr, AGTR1__detect)], by = "donor_id")
units[, `:=`(AGTR1_z = z_within_dataset(AGTR1__expr, dataset),
             AGTR1_detect_z = z_within_dataset(AGTR1__detect, dataset),
             sender_depth = mean_log10_total_counts)]
message(sprintf("pericyte donors with both tables: %d", nrow(units)))

composite <- function(u, genes) {
    genes <- genes[paste0(genes, "__expr") %in% names(u)]
    if (!length(genes)) return(rep(NA_real_, nrow(u)))
    m <- sapply(genes, function(g) z_within_dataset(u[[paste0(g, "__expr")]], u$dataset))
    rowMeans(as.matrix(m), na.rm = TRUE)
}
fit1 <- function(data, pred, spec) {
    f <- as.formula(sprintf("ligand_z ~ %s + sender_depth + (1 | study)", pred))
    m <- try(suppressMessages(lmer(f, data = data)), silent = TRUE)
    if (inherits(m, "try-error")) return(NULL)
    tidy_row(m, pred, "donor", "lmer(+1|study)", nrow(data), uniqueN(data$donor_id), spec = spec)
}

res <- list(); nulls <- list(); single <- list()
for (tgt in unique(des$target)) {
    dd <- des[target == tgt]
    ligs <- dd[role == "ligand", gene]
    u <- copy(units)[, ligand_z := composite(.SD, ligs)][is.finite(ligand_z)]
    if (nrow(u) < 15) { message(tgt, ": < 15 donors; skipped"); next }
    r <- rbindlist(list(fit1(u, "AGTR1_z", "primary"),
                        fit1(u, "AGTR1_detect_z", "_detect"),
                        if (nrow(u[disease_group == "Healthy"]) >= 15)
                            fit1(u[disease_group == "Healthy"], "AGTR1_z", "_healthy")), fill = TRUE)
    r[, `:=`(target = tgt, program = dd$program[1], ligands = paste(ligs, collapse = ";"))]

    pools <- lapply(ligs, function(l) dd[role == "null_pool" & matched_to == l, gene])
    nv <- rep(NA_real_, opt$n_null)
    if (all(lengths(pools) > 0)) {
        for (b in seq_len(opt$n_null)) {
            pick <- vapply(pools, function(p) p[sample.int(length(p), 1)], "")
            un <- copy(units)[, ligand_z := composite(.SD, pick)][is.finite(ligand_z)]
            m <- try(suppressMessages(lmer(ligand_z ~ AGTR1_z + sender_depth + (1 | study),
                                           data = un)), silent = TRUE)
            if (!inherits(m, "try-error")) nv[b] <- fixef(m)[["AGTR1_z"]]
        }
        nulls[[tgt]] <- data.table(target = tgt, draw = seq_len(opt$n_null), estimate = nv)
    } else message(tgt, ": a ligand has no matched pool; null skipped")
    r[, `:=`(null_mean = mean(nv, na.rm = TRUE), null_sd = sd(nv, na.rm = TRUE),
             n_null = sum(is.finite(nv)))]
    r[spec == "primary", p_emp := emp_p(estimate, nv)]
    res[[tgt]] <- r

    ## Per-ligand rows are descriptive: they say which ligand drives a composite.
    single[[tgt]] <- rbindlist(lapply(ligs, function(l) {
        v <- copy(units)[, ligand_z := composite(.SD, l)][is.finite(ligand_z)]
        x <- fit1(v, "AGTR1_z", "single_ligand")
        if (!is.null(x)) x[, `:=`(target = tgt, ligand = l)]
        x
    }), fill = TRUE)
}

res <- rbindlist(res, fill = TRUE)
if (!nrow(res)) stop("no receiver had enough donors")
res[spec == "primary", `:=`(p_BH = p.adjust(p_value, "BH"), p_emp_BH = p.adjust(p_emp, "BH"))]
write_tsv_safe(res, file.path(opt$outdir, "ligands_vs_agtr1.tsv"))
write_tsv_safe(rbindlist(nulls), file.path(opt$outdir, "ligands_vs_agtr1_null.tsv"))
single <- rbindlist(single, fill = TRUE)[, p_BH := p.adjust(p_value, "BH"), by = target]
write_tsv_safe(single, file.path(opt$outdir, "ligands_vs_agtr1_single.tsv"))
print(res[spec == "primary", .(target, estimate, SE, p_value, p_BH, null_mean, p_emp, p_emp_BH, n_donors)])

cat("\nReproducibility information:\n"); print(sessionInfo())
