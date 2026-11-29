## EXPLORATORY -- donor-level indices of TGF-beta ACTIVATION machinery, built like 07's
## AGT-source and processing indices, against pericyte TGF-beta activity and the Ang II
## response programme.
##
## Why: 15's TGF-beta supply index is ligand transcripts only, but latent TGF-beta has to be
## activated (alpha-v integrins, thrombospondin-1, the LTBP / GARP latent complexes, furin,
## MMP2/9). The collaborator asked (2026-11-10) whether the pathway links hold when ligand
## AVAILABILITY rather than receptor abundance is modelled; activation is the other half of
## availability.
##
## Input: tgfb_activator_pseudobulk.tsv.gz (19a, from ccc_niche.h5ad), same units as
## ras_circuit_pseudobulk.tsv.gz.
##
## Rule (fixed before any association is computed, identical to 15's supply rule): for each
## gene, the three NON-pericyte cell types with the highest mean pseudobulk expression among
## cell types profiled in at least --min-sender-units donors are its senders. Selection uses
## expression level only. Nodes are residualised on their own unit's depth with (1|study)
## and scaled, as in 07.
##   <GENE>_activator_index   mean z of the gene over its senders (>= 2 present)
##   integrin_index           all sender nodes of ITGAV, ITGB6, ITGB8, ITGB1, ITGB5
##   latent_complex_index     LTBP1, LTBP3, LRRC32
##   activator_index          every sender node (>= half present)
##   Peri_activator_index     the same genes measured IN pericytes (>= half present)
## Edges: Spearman partial correlations with 1,000 donor bootstraps (residuals held fixed).
##   index -> pericyte TGF-beta activity (progeny_TGFb, tf_SMAD2, tf_SMAD3)
##   index -> Ang II response, alone and given the AGT-source and processing indices
##   AGT-source / processing -> Ang II response GIVEN each index (do 07's two
##       ligand-availability edges survive adjustment for TGF-beta activation capacity?)
##   index -> BM - fibrillar, fibrillar collagen, BM
## BH within family. Observational; active TGF-beta and Ang II are unmeasured.
##
## Run from ras_circuit/_m.

suppressPackageStartupMessages({
    library(optparse); library(data.table); library(lme4)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--activator-pb", dest = "act_pb", default = "./tgfb_activator_pseudobulk.tsv.gz"),
    make_option("--panel", default = "../_h/tgfb_activator_panel.tsv"),
    make_option("--pseudobulk", default = "./ras_circuit_pseudobulk.tsv.gz"),
    make_option("--programs", default = "./receiver_programs.tsv"),
    make_option("--units", default = "./at1r_unit_pseudobulk.tsv.gz"),
    make_option("--meta", default = "./at1r_response_metadata.tsv.gz"),
    make_option("--counts", default = "../../basement_membrane/_m/agtr1_count_input.tsv.gz"),
    make_option("--continuum", default = "../../pericyte_states/_m/continuum_metadata.tsv.gz"),
    make_option("--ref-edges", dest = "ref_edges", default = "./stats_data/ras_network_edges.tsv"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--prefix", default = "tgfb_activator"),
    make_option("--min-cells", type = "integer", default = 5L, dest = "min_cells"),
    make_option("--min-peri", type = "integer", default = 10L, dest = "min_peri"),
    make_option("--min-sender-units", type = "integer", default = 100L, dest = "min_sender"),
    make_option("--nboot", type = "integer", default = 1000L),
    make_option("--seed", type = "integer", default = 13L)
)))
source("../_h/_stats_common.R")
source("../_h/_donor_nodes_local.R")
set.seed(opt$seed)
O <- function(f) file.path(opt$outdir, paste0(opt$prefix, "_", f, ".tsv"))

panel <- read_req(opt$panel)
pba <- read_req(opt$act_pb)
GENES <- panel$gene[paste0(panel$gene, "__expr") %in% names(pba)]
if (length(setdiff(panel$gene, GENES)))
    message("absent from the pseudobulk: ", paste(setdiff(panel$gene, GENES), collapse = ", "))
if (length(GENES) < 2) stop("fewer than two panel genes in ", opt$act_pb)

## ---- sender selection ---------------------------------------------------------------------
pk <- pba[n_cells >= opt$min_cells]
prof <- melt(pk[, c(.(n_units = .N), lapply(.SD, mean)), by = ccc_group,
                .SDcols = paste0(GENES, "__expr")],
             id.vars = c("ccc_group", "n_units"), variable.name = "gene", value.name = "mean_expr")
prof[, gene := sub("__expr$", "", gene)]
prof <- merge(prof, panel, by = "gene")
prof[, eligible := ccc_group != "Pericytes" & n_units >= opt$min_sender]
prof[, rank_eligible := NA_integer_]
prof[eligible == TRUE, rank_eligible := frank(-mean_expr, ties.method = "first"), by = gene]
prof[, selected := !is.na(rank_eligible) & rank_eligible <= 3]
setorder(prof, gene, -mean_expr)
write_tsv_safe(prof, O("senders"))
sel <- prof[selected == TRUE]
print(sel[, .(gene, role, ccc_group, n_units, mean_expr = round(mean_expr, 3))])

## ---- nodes: one pseudobulk table carrying both panels -------------------------------------
pbr <- read_req(opt$pseudobulk)
new_cols <- setdiff(grep("__(expr|detect)$", names(pba), value = TRUE), names(pbr))
both <- merge(pbr, pba[, c("ccc_group", "donor_id", new_cols), with = FALSE],
              by = c("ccc_group", "donor_id"), all.x = TRUE)
if (nrow(both) != nrow(pbr)) stop("activator pseudobulk units do not match ras_circuit_pseudobulk")
if (length(new_cols) && anyNA(both[[new_cols[1]]]))
    stop("activator pseudobulk does not cover every unit of ras_circuit_pseudobulk")
tmp <- tempfile(fileext = ".tsv.gz"); fwrite(both, tmp, sep = "\t")
abbr <- function(x) gsub("[^A-Za-z0-9]", "", x)
node <- function(ct, g) paste0(abbr(ct), "_", g)
extra <- c(lapply(seq_len(nrow(sel)), function(i)
               c(sel$ccc_group[i], sel$gene[i], node(sel$ccc_group[i], sel$gene[i]))),
           lapply(GENES, function(g) c("Pericytes", g, paste0("Peri_", g))))
nd <- build_donor_nodes(tmp, opt$programs, opt$units, opt$counts, opt$continuum,
                        min_cells = opt$min_cells, min_peri = opt$min_peri, extra_spec = extra,
                        meta = if (file.exists(opt$meta)) opt$meta else NULL)
unlink(tmp)
EXACT <- isTRUE(attr(nd, "exact"))
sn <- function(genes) unlist(lapply(genes, function(g) node(sel[gene == g, ccc_group], g)))
half <- function(v) max(2L, as.integer(ceiling(length(v) / 2)))
grp <- function(r) intersect(GENES, panel$gene[panel$role == r])   # not panel[role == r]: `role` is a column
sets <- setNames(lapply(GENES, function(g) list(nodes = sn(g), k = 2L)),
                 paste0(GENES, "_activator_index"))
if (length(grp("integrin")) >= 2)
    sets$integrin_index <- list(nodes = sn(grp("integrin")), k = half(sn(grp("integrin"))))
if (length(grp("latent_complex")) >= 2)
    sets$latent_complex_index <- list(nodes = sn(grp("latent_complex")),
                                      k = half(sn(grp("latent_complex"))))
sets$activator_index <- list(nodes = sn(GENES), k = half(sn(GENES)))
sets$Peri_activator_index <- list(nodes = paste0("Peri_", GENES), k = half(GENES))
arms <- list(primary = residualize_nodes(nd, index_sets = sets),
             `_disease_adj` = residualize_nodes(nd, adj_disease = TRUE, index_sets = sets),
             `_healthy` = residualize_nodes(nd[disease_group == "Healthy"], index_sets = sets))
gate <- check_against_07(arms$primary, opt$ref_edges)
if (gate[uses_unit_reconstruction == FALSE, max(abs(diff))] > 1e-6 ||
    (EXACT && gate[, max(abs(diff))] > 1e-3))
    stop("local nodes do not reproduce 07")
message(sprintf("07 reproduced (max |diff| = %.4f; response nodes %s)", gate[, max(abs(diff))],
                if (EXACT) "exact" else "unit-rebuilt"))

IDX <- names(sets)
MAIN <- intersect(c("activator_index", "integrin_index", "latent_complex_index",
                    "Peri_activator_index"), IDX)
ACT <- c("progeny_TGFb", "tf_SMAD2", "tf_SMAD3")
RESP <- "Peri_AT1R_response"
E <- rbind(
    CJ(from = IDX, to = ACT, given = "", family = "activator_to_tgfb_activity"),
    CJ(from = IDX, to = RESP, given = "", family = "activator_to_angII_response"),
    CJ(from = IDX, to = RESP, given = "AGT_source_index+processing_index",
       family = "activator_to_angII_response_given_RAS"),
    CJ(from = c("AGT_source_index", "processing_index"), to = RESP, given = MAIN,
       family = "RAS_to_angII_response_given_activator"),
    CJ(from = MAIN, to = c("BM_minus_FIB", "FIB", "BM"), given = "", family = "activator_to_matrix"),
    CJ(from = c("AGT_source_index", "processing_index"), to = MAIN, given = "",
       family = "RAS_supply_vs_activator"))
D <- rbindlist(lapply(names(arms), function(a)
    edge_stats(arms[[a]], E, nboot = if (a == "primary") opt$nboot else 0L)[, arm := a]),
    fill = TRUE)
D[, p_BH := p.adjust(p_value, "BH"), by = .(arm, family)]
D[, note := paste("Spearman partial correlation of depth/study-residualised donor nodes; response and",
                  "TGF-beta activity nodes", if (EXACT) "exact (cell-level means)" else "unit-rebuilt")]
write_tsv_safe(D, O("edges"))
options(width = 220)
print(D[arm == "primary" & (from %in% c(MAIN, "AGT_source_index", "processing_index")),
        .(family, from, to, given, rho = round(partial_rho, 3), lo = round(boot_lo, 2),
          hi = round(boot_hi, 2), p = signif(p_value, 3), BH = signif(p_BH, 3), n_donors)],
      nrows = 200)

cat("\nReproducibility information:\n"); print(sessionInfo())
