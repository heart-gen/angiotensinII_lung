## EXPLORATORY -- does pericyte TGF-beta activity track the matrix programmes, and is it
## separable from the Ang II (AT1R) response programme?
##
## Why: the collaborator asked (2026-11-10) whether the basement-membrane profiles can be
## associated with TGF-beta signalling, and whether the behaviour programmes can be linked
## to BOTH TGF-beta and angiotensin signalling given that receptor transcripts do not track
## activity. Everything here runs on Tier 1 tables.
##
## TGF-beta readouts (all already on the unit table or cell metadata):
##   progeny_TGFb, tf_SMAD2, tf_SMAD3   decoupler ULM activities (03.at1r_response_score.py)
##   tgfb_smad_score, tgfb_ieg_score    the curated SMAD and immediate-early arms of
##                                      basement_membrane/_h/bm_panels.py (context; their
##                                      matched-null results are in 12.tgfb_specificity.R)
##
## Unit: donor x pericyte_state, >= 5 cells (214 units, 95 donors), scores z within dataset,
## models as 06.matrix_consequence_stats.R:
##   lmer(outcome_z ~ predictor_z + mean_log10_counts + (1|donor_id) + (1|study))
##
##   (A) single     each TGF-beta readout (and the Ang II response, as the reproduction
##                  gate against matrix_vs_at1r.tsv) on BM - fibrillar collagen, BM alone,
##                  fibrillar collagen alone, BM - broader fibrillar ECM
##   (B) coupling   Ang II response ~ each TGF-beta readout, with the 1,000 detection-matched
##                  AT1R null panels as the reference for how strongly ANY panel of that
##                  size and detection couples to the readout
##   (C) joint      outcome ~ response + readout, and ~ response * readout, for the matrix
##                  outcomes and the state-programme scores; for BM - fibrillar the response
##                  term is also refitted on every null panel WITH the readout in the model
##   (D) supply     donor-level TGF-beta ligand-supply indices, built like 07's AGT-source
##                  index (mean of depth/study-residualised z over the top sender cell
##                  types), against pericyte TGF-beta activity, the Ang II response and the
##                  matrix contrast: Spearman partial correlation + 1,000 donor bootstraps
##   (E) overlap    genes shared by the scored Ang II signature and the TGF-beta target sets
##
## What this is NOT. No matched null exists locally for the TGF-beta readouts themselves
## (it needs pericyte_states.h5ad), and panel scores share a positive general-expression
## null (memory: gene-set-score-null-not-zero), so (A) and (C) rows read against zero are
## descriptive. Activators (integrins, THBS1, LTBP1, FURIN) are not in the Tier 1
## pseudobulk; the supply index is ligand transcripts only. Ang II and active TGF-beta are
## unmeasured.
##
## Run from ras_circuit/_m.

suppressPackageStartupMessages({
    library(optparse); library(data.table); library(lme4); library(lmerTest); library(parallel)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--units", default = "./at1r_unit_pseudobulk.tsv.gz"),
    ## Cell-level response metadata (Tier 2): exact donor nodes for (D) when present;
    ## --meta NONE forces the unit rebuild.
    make_option("--meta", default = "./at1r_response_metadata.tsv.gz"),
    make_option("--null-pb", dest = "null_pb", default = "./at1r_null_pseudobulk.tsv.gz"),
    make_option("--continuum", default = "../../pericyte_states/_m/continuum_metadata.tsv.gz"),
    make_option("--bm-meta", dest = "bm_meta", default = "../../basement_membrane/_m/bm_metadata.tsv.gz"),
    make_option("--counts", default = "../../basement_membrane/_m/agtr1_count_input.tsv.gz"),
    make_option("--pseudobulk", default = "./ras_circuit_pseudobulk.tsv.gz"),
    make_option("--programs", default = "./receiver_programs.tsv"),
    make_option("--audit", default = "./stats_data/at1r_signature_audit.tsv"),
    make_option("--networks", default = "./networks"),
    make_option("--ref-matrix", dest = "ref_matrix", default = "./stats_data/matrix_vs_at1r.tsv"),
    make_option("--ref-edges", dest = "ref_edges", default = "./stats_data/ras_network_edges.tsv"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells"),
    make_option("--min-peri", type = "integer", default = 10L, dest = "min_peri"),
    make_option("--min-sender-units", type = "integer", default = 100L, dest = "min_sender"),
    make_option("--nboot", type = "integer", default = 1000L),
    make_option("--seed", type = "integer", default = 13L)
)))
source("../_h/_stats_common.R")
source("../_h/_donor_nodes_local.R")
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)
CORES <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
O <- function(f) file.path(opt$outdir, paste0("tgfb_angii_", f, ".tsv"))

## ---- unit table -------------------------------------------------------------------
pb <- read_req(opt$units)
pb[, `:=`(donor_id = as.character(donor_id), pericyte_state = as.character(pericyte_state))]
cont <- read_req(opt$continuum); setnames(cont, 1, "index")
bmm <- read_req(opt$bm_meta)
PROG <- c("activated_migratory_score", "synthetic_contractile_score", "inflammatory_score",
          "vascular_stabilizing_score", "fibroblast_like_score")
CUR <- c("tgfb_smad_score", "tgfb_ieg_score")
cell <- merge(cont[, c("index", "donor_id", "pericyte_state", PROG), with = FALSE],
              bmm[, c("index", CUR), with = FALSE], by = "index")
if (nrow(cell) != nrow(cont)) stop("bm_metadata does not cover the continuum cells")
add <- cell[, c(.(n_chk = .N), lapply(.SD, mean)), by = .(donor_id, pericyte_state),
            .SDcols = c(PROG, CUR)]
add[, `:=`(donor_id = as.character(donor_id), pericyte_state = as.character(pericyte_state))]
pb <- merge(pb, add, by = c("donor_id", "pericyte_state"), all.x = TRUE)
if (anyNA(pb$n_chk) || any(pb$n_chk != pb$n_cells))
    stop("cell-level tables do not reproduce the unit sizes of at1r_unit_pseudobulk")
pb[, `:=`(bm_minus_fib = basement_membrane_score - fibrillar_collagen_score,
          bm_minus_fibecm = basement_membrane_score - fibrillar_ecm_score)]
MATRIX <- c("bm_minus_fib", "basement_membrane_score", "fibrillar_collagen_score", "bm_minus_fibecm")
for (v in c(MATRIX, PROG, CUR, "at1r_response_score"))
    pb[[paste0(v, "_z")]] <- z_within_dataset(pb[[v]], pb$dataset)
message(sprintf("units: %d from %d donors, %d studies", nrow(pb), uniqueN(pb$donor_id),
                uniqueN(pb$study)))

AT1R <- "at1r_response_score_z"
TGFB <- c("progeny_TGFb_z", "tf_SMAD2_z", "tf_SMAD3_z", "tgfb_smad_score_z", "tgfb_ieg_score_z")
READOUT_CLASS <- c(progeny_TGFb_z = "decoupler", tf_SMAD2_z = "decoupler", tf_SMAD3_z = "decoupler",
                   tgfb_smad_score_z = "curated_panel", tgfb_ieg_score_z = "curated_panel")

rows <- function(fit, terms, outcome, spec, model_terms) {
    if (inherits(fit, "try-error") || is.null(fit)) return(NULL)
    co <- summary(fit)$coefficients
    terms <- intersect(terms, rownames(co))
    data.table(outcome = outcome, spec = spec, model_terms = model_terms, term = terms,
               estimate = co[terms, "Estimate"], SE = co[terms, "Std. Error"],
               ci_lo = co[terms, "Estimate"] - 1.96 * co[terms, "Std. Error"],
               ci_hi = co[terms, "Estimate"] + 1.96 * co[terms, "Std. Error"],
               p_value = co[terms, "Pr(>|t|)"], n_units = nrow(pb),
               n_donors = uniqueN(pb$donor_id), singular = isSingular(fit),
               fit_warning = attr(fit, "warn"))
}
## Warnings are muffled, kept and written next to the estimate (05's rule: a warning is
## recorded, never used to discard a fit).
fit_lmm <- function(y, rhs, data = pb) {
    warn <- character(0)
    fit <- try(withCallingHandlers(suppressMessages(lmer(as.formula(paste(y, "~", rhs,
        "+ mean_log10_counts + (1|donor_id) + (1|study)")), data = data)),
        warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") }),
        silent = TRUE)
    if (!inherits(fit, "try-error")) attr(fit, "warn") <- paste(unique(warn), collapse = " | ")
    fit
}

## ---- (A) single predictor -----------------------------------------------------------
A <- rbindlist(lapply(c(AT1R, TGFB), function(p) rbindlist(lapply(MATRIX, function(y)
    rows(fit_lmm(paste0(y, "_z"), p), p, paste0(y, "_z"), "single", p)))))
## reproduction gate: the response rows must equal 06's table
ref <- read_req(opt$ref_matrix)[covariates == "mean_log10_counts", .(outcome, ref = estimate)]
g <- merge(A[term == AT1R, .(outcome, estimate)], ref, by = "outcome")
print(g)
if (nrow(g) < 4 || max(abs(g$estimate - g$ref)) > 1e-6)
    stop("the response rows do not reproduce matrix_vs_at1r.tsv")
A[, readout_class := fifelse(term == AT1R, "angII_response", READOUT_CLASS[term])]
A[, p_BH := p.adjust(p_value, "BH"), by = readout_class]
A[, note := "read against zero; no matched null for TGF-beta readouts locally"]
write_tsv_safe(A, O("single"))

## ---- null panels ----------------------------------------------------------------------
nl <- read_req(opt$null_pb)
nl[, `:=`(donor_id = as.character(donor_id), pericyte_state = as.character(pericyte_state))]
null_cols <- grep("^null_", names(nl), value = TRUE)
pbn <- merge(pb, nl, by = c("donor_id", "pericyte_state"))
if (nrow(pbn) != nrow(pb)) stop("null pseudobulk does not cover the units")
for (cl in null_cols) pbn[[paste0(cl, "_z")]] <- z_within_dataset(pbn[[cl]], pbn$dataset)
null_coef <- function(y, extra = NULL) unlist(mclapply(null_cols, function(cl) {
    fit <- fit_lmm(y, paste(c(paste0(cl, "_z"), extra), collapse = " + "), pbn)
    if (inherits(fit, "try-error")) NA_real_ else fixef(fit)[[paste0(cl, "_z")]]
}, mc.cores = CORES))

## ---- (B) coupling of the response to each readout ---------------------------------------
B <- rbindlist(lapply(TGFB, function(p) {
    r <- rows(fit_lmm(p, AT1R), AT1R, p, "coupling", AT1R)
    nv <- null_coef(p)
    sp <- suppressWarnings(cor.test(pb[[AT1R]], pb[[p]], method = "spearman"))
    r[, `:=`(null_mean = mean(nv, na.rm = TRUE), null_sd = sd(nv, na.rm = TRUE),
             n_null = sum(is.finite(nv)), p_emp = emp_p(estimate, nv),
             unit_spearman_rho = unname(sp$estimate), readout_class = READOUT_CLASS[p])]
}))
B[, note := "outcome = TGF-beta readout, predictor = Ang II response; p_emp vs detection-matched panels"]
write_tsv_safe(B, O("coupling"))
print(B[, .(outcome, estimate, SE, p_value, null_mean, null_sd, p_emp, unit_spearman_rho)])

## ---- (C) joint and interaction ---------------------------------------------------------
OUTC <- paste0(c(MATRIX, PROG), "_z")
C <- rbindlist(lapply(TGFB, function(p) rbindlist(lapply(OUTC, function(y) {
    j <- rows(fit_lmm(y, paste(AT1R, "+", p)), c(AT1R, p), y, "joint", paste(AT1R, "+", p))
    ix <- paste0(AT1R, ":", p)
    k <- rows(fit_lmm(y, paste(AT1R, "*", p)), c(AT1R, p, ix), y, "interaction",
              paste(AT1R, "*", p))
    rbind(j, k)[, readout := p]
}))))
C[, role := fifelse(grepl(":", term), "interaction", fifelse(term == AT1R, "angII_response", "tgfb_readout"))]
C[, outcome_family := fifelse(outcome %in% paste0(MATRIX, "_z"), "matrix", "state_programme")]
C[, p_BH := p.adjust(p_value, "BH"), by = .(spec, readout, role, outcome_family)]
## the response term, TGF-beta-adjusted, against the null panels fitted the same way
C[, `:=`(null_mean = NA_real_, null_sd = NA_real_, p_emp = NA_real_)]
for (p in TGFB) {
    nv <- null_coef("bm_minus_fib_z", p)
    C[spec == "joint" & readout == p & outcome == "bm_minus_fib_z" & term == AT1R,
      `:=`(null_mean = mean(nv, na.rm = TRUE), null_sd = sd(nv, na.rm = TRUE),
           p_emp = emp_p(estimate, nv))]
}
C[, note := fifelse(outcome_family == "state_programme",
                    "descriptive: panel scores share a positive general-expression null",
                    "p_emp (response term only) is against null panels fitted with the readout in the model")]
write_tsv_safe(C, O("joint"))
print(C[spec == "joint" & outcome == "bm_minus_fib_z",
        .(readout, term, estimate, SE, p_value, null_mean, p_emp)])

## ---- (D) donor-level ligand supply -------------------------------------------------------
pbk <- read_req(opt$pseudobulk)[n_cells >= opt$min_cells]
LIG <- c("TGFB1", "TGFB2", "TGFB3")
prof <- melt(pbk[, c(.(n_units = .N), lapply(.SD, mean)), by = ccc_group,
                 .SDcols = paste0(LIG, "__expr")],
             id.vars = c("ccc_group", "n_units"), variable.name = "ligand", value.name = "mean_expr")
prof[, ligand := sub("__expr$", "", ligand)]
## Rule (fixed before any association was computed): the three non-pericyte cell types with
## the highest mean pseudobulk expression of the ligand among cell types profiled in at
## least --min-sender-units donors. Selection uses expression LEVEL only.
prof[, eligible := ccc_group != "Pericytes" & n_units >= opt$min_sender]
prof[, rank_eligible := NA_integer_]
prof[eligible == TRUE, rank_eligible := frank(-mean_expr, ties.method = "first"), by = ligand]
prof[, selected := !is.na(rank_eligible) & rank_eligible <= 3]
setorder(prof, ligand, -mean_expr)
write_tsv_safe(prof, O("supply_senders"))
sel <- prof[selected == TRUE]
print(sel)
abbr <- function(x) gsub("[^A-Za-z0-9]", "", x)
extra <- c(lapply(seq_len(nrow(sel)), function(i)
               c(sel$ccc_group[i], sel$ligand[i], paste0(abbr(sel$ccc_group[i]), "_", sel$ligand[i]))),
           lapply(LIG, function(l) c("Pericytes", l, paste0("Peri_", l))))
nd <- build_donor_nodes(opt$pseudobulk, opt$programs, opt$units, opt$counts, opt$continuum,
                        min_cells = opt$min_cells, min_peri = opt$min_peri, extra_spec = extra,
                        meta = if (file.exists(opt$meta)) opt$meta else NULL)
EXACT <- isTRUE(attr(nd, "exact"))
sup_nodes <- function(l) paste0(abbr(sel[ligand == l, ccc_group]), "_", l)
sets <- c(list(TGFB_supply_index = list(nodes = unlist(lapply(LIG, sup_nodes)), k = 5L)),
          setNames(lapply(LIG, function(l) list(nodes = sup_nodes(l), k = 2L)),
                   paste0(LIG, "_supply_index")))
arms <- list(primary = residualize_nodes(nd, index_sets = sets),
             `_disease_adj` = residualize_nodes(nd, adj_disease = TRUE, index_sets = sets),
             `_healthy` = residualize_nodes(nd[disease_group == "Healthy"], index_sets = sets))
gate <- check_against_07(arms$primary, opt$ref_edges)
print(gate[, .(from, to, rho_local, rho_07, diff, n_local, n_07)])
if (gate[uses_unit_reconstruction == FALSE, max(abs(diff))] > 1e-6)
    stop("edges that do not involve the response do not reproduce 07 exactly")
if (EXACT && gate[, max(abs(diff))] > 1e-3)
    stop("exact nodes do not reproduce 07's response edges")

SUP <- c("TGFB_supply_index", paste0(LIG, "_supply_index"), paste0("Peri_", LIG))
ACT <- c("progeny_TGFb", "tf_SMAD2", "tf_SMAD3")
E <- rbind(
    CJ(from = SUP, to = ACT, given = "", family = "supply_to_tgfb_activity"),
    CJ(from = SUP, to = "Peri_AT1R_response", given = "", family = "supply_to_angII_response"),
    CJ(from = SUP, to = "Peri_AT1R_response", given = "AGT_source_index+processing_index",
       family = "supply_to_angII_response_given_RAS"),
    CJ(from = c("AGT_source_index", "processing_index"), to = "Peri_AT1R_response",
       given = c("TGFB_supply_index"), family = "RAS_to_angII_response_given_TGFB_supply"),
    CJ(from = SUP, to = c("BM_minus_FIB", "FIB", "BM"), given = "", family = "supply_to_matrix"),
    CJ(from = c("AGT_source_index", "processing_index", "Peri_AGTR1"), to = ACT, given = "",
       family = "RAS_to_tgfb_activity"),
    CJ(from = ACT, to = "Peri_AT1R_response", given = "", family = "tgfb_activity_to_angII_response"),
    CJ(from = ACT, to = c("BM_minus_FIB", "FIB", "BM"), given = "", family = "tgfb_activity_to_matrix"),
    CJ(from = c("AGT_source_index", "processing_index"), to = "TGFB_supply_index", given = "",
       family = "RAS_supply_vs_TGFB_supply"))
D <- rbindlist(lapply(names(arms), function(a)
    edge_stats(arms[[a]], E, nboot = if (a == "primary") opt$nboot else 0L)[, arm := a]),
    fill = TRUE)
D[, p_BH := p.adjust(p_value, "BH"), by = .(arm, family)]
D[, note := paste("Spearman partial correlation of depth/study-residualised donor nodes; pericyte activity nodes are",
                  if (EXACT) "cell-level donor means (exact, as 07)" else "unit-reconstructed")]
write_tsv_safe(D, O("supply_edges"))
print(D[arm == "primary", .(family, from, to, given, rho = round(partial_rho, 3),
                            p = signif(p_value, 3), BH = signif(p_BH, 3), n_donors,
                            lo = round(boot_lo, 3), hi = round(boot_hi, 3))], nrows = 200)

## ---- (E) gene overlap -----------------------------------------------------------------
au <- read_req(opt$audit)
scored_mode <- if (au[kept == TRUE & direction == "down", .N] >= 5) "up_minus_down" else "up_only"
au[, scored := kept == TRUE & (scored_mode == "up_minus_down" | direction == "up")]
pg <- read_req(file.path(opt$networks, "progeny_human_top500.tsv"))[source == "TGFb"]
ct <- read_req(file.path(opt$networks, "collectri_human.tsv"))[source %in% c("SMAD2", "SMAD3")]
CURATED <- list(  # basement_membrane/_h/bm_panels.py, verbatim
    tgfb_smad = c("SMAD7", "SKIL", "SKI", "PMEPA1", "KLF10", "BAMBI", "TGIF1"),
    tgfb_ieg = c("JUNB", "ID1", "ID2", "ID3", "CCN1", "CCN2", "CDKN1A"))
sets_g <- c(list(progeny_TGFb = pg$target, tf_SMAD2 = ct[source == "SMAD2", target],
                 tf_SMAD3 = ct[source == "SMAD3", target]), CURATED)
ov <- rbindlist(lapply(names(sets_g), function(s) {
    tg <- unique(sets_g[[s]])
    f <- function(gs) paste(sort(intersect(gs, tg)), collapse = ",")
    data.table(target_set = s, n_targets = length(tg),
               n_signature_all = sum(au$gene %in% tg), n_signature_kept = sum(au[kept == TRUE, gene] %in% tg),
               n_signature_scored = sum(au[scored == TRUE, gene] %in% tg),
               scored_genes_shared = f(au[scored == TRUE, gene]),
               pruned_genes_shared = f(au[kept == FALSE, gene]))
}))
ov[, `:=`(n_scored_total = sum(au$scored), score_mode = scored_mode)]
pgw <- pg[target %in% au[scored == TRUE, gene], .(target, progeny_TGFb_weight = weight, padj)]
write_tsv_safe(ov, O("gene_overlap"))
write_tsv_safe(pgw, O("gene_overlap_progeny_weights"))
print(ov); print(pgw)
message(sprintf("signature: %d derived, %d kept after pruning, %d enter the score (%s)",
                nrow(au), sum(au$kept), sum(au$scored), scored_mode))

cat("\nReproducibility information:\n"); print(sessionInfo())
