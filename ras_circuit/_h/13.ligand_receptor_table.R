## Name the receptors behind Figure 5F, and find who LIANA pairs with AGTR1.
##
## Three descriptive tables, no tests:
##   figure5F_ligand_receptors.tsv     for each receiver's top ligands: the prior-network
##                                     receptors expressed in that receiver (>= 0.10, the
##                                     threshold 09 used), and LIANA's Healthy rank for the pair
##   figure5F_incoming_edges.tsv       the supported edges INTO pericytes, by sender
##   agt_agtr1_liana_edges.tsv         every AGT -> AGTR1 row, in every receiver
##
## AGT is renin's substrate, not the AT1R ligand. The last table exists to answer "which
## cells does the database name upstream of AGTR1", and it must not be read as a
## signalling edge (agt_axis/_h/01.ras_landscape_stats.R, header).
##
## Run from ras_circuit/_m.

suppressPackageStartupMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
    make_option("--nichenet", default = "./nichenet_outgoing"),
    make_option("--outgoing", default = "./liana_pericyte_outgoing.tsv.gz"),
    make_option("--incoming", default = "./liana_pericyte_incoming.tsv.gz"),
    make_option("--liana-all", dest = "liana_all",
                default = "../../cell_communication/_m/liana_res_main_Healthy.tsv.gz"),
    make_option("--frac", default = "../../cell_communication/_m/expressed_fraction_per_group.tsv.gz"),
    make_option("--lr", default = "../../cell_communication/_m/nichenet_priors/lr_network_human_21122021.rds"),
    make_option("--outdir", default = "./stats_data"),
    make_option("--top-k", type = "integer", default = 3L, dest = "top_k"),
    make_option("--expr-thr", type = "double", default = 0.10, dest = "expr_thr"),
    make_option("--magnitude-thr", type = "double", default = 0.05, dest = "mag_thr")
)))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
req <- function(p) { if (!file.exists(p)) stop("missing input: ", p, call. = FALSE); p }

SENDER <- "Pericytes"
lr <- as.data.table(readRDS(req(opt$lr)))[, .(from, to)] |> unique()
frac <- fread(req(opt$frac)); setnames(frac, 1, "gene")
## 09's rule: a gene expressed in either AT2 stratum is expressed by AT2.
if (all(c("AT2_AGTR2det", "AT2_AGTR2undet") %in% names(frac)))
    frac[, AT2 := pmax(AT2_AGTR2det, AT2_AGTR2undet)]
get_frac <- function(g, cell) {
    i <- match(g, frac$gene)
    if (is.na(i) || !cell %in% names(frac)) return(NA_real_)
    frac[[cell]][i]
}
has_subunit <- function(complex, gene) grepl(paste0("(^|_)", gene, "(_|$)"), complex)

out <- fread(req(opt$outgoing))[disease_group == "Healthy"]
inc <- fread(req(opt$incoming))[disease_group == "Healthy"]
summ <- fread(req(file.path(opt$nichenet, "outgoing_nichenet_summary.tsv")))[status == "run"]

rows <- list()
for (tgt in summ$target) {
    safe <- gsub("[^A-Za-z0-9]+", "_", tgt)
    sp <- fread(req(file.path(opt$nichenet, paste0("specificity_", safe, ".tsv"))))
    sp <- sp[!not_a_ligand & !substrate_not_ligand][order(rank_by_z)][seq_len(min(opt$top_k, .N))]
    liana_tgt <- if (tgt == "AT2") "AT2 (either stratum)" else tgt
    for (i in seq_len(nrow(sp))) {
        l <- sp$test_ligand[i]
        recs <- lr[from == l, unique(to)]
        recs <- recs[vapply(recs, function(r) isTRUE(get_frac(r, tgt) >= opt$expr_thr), logical(1))]
        base <- data.table(target = tgt, ligand = l, z = sp$z[i], aupr_corrected = sp$aupr_corrected[i],
                           p_emp_BH = sp$p_emp_BH[i], pericyte_detect = get_frac(l, SENDER))
        if (!length(recs)) {
            rows[[length(rows) + 1]] <- cbind(base, receptor = NA_character_, receiver_detect = NA_real_,
                                              liana_magnitude_rank = NA_real_, liana_supported = NA)
            next
        }
        for (r in recs) {
            hit <- out[target == liana_tgt & ligand_complex == l & has_subunit(receptor_complex, r)]
            best <- if (nrow(hit)) min(hit$magnitude_rank, na.rm = TRUE) else NA_real_
            rows[[length(rows) + 1]] <- cbind(base, receptor = r, receiver_detect = get_frac(r, tgt),
                                              liana_magnitude_rank = best,
                                              liana_supported = !is.na(best) & best <= opt$mag_thr)
        }
    }
}
tab <- rbindlist(rows, fill = TRUE)
fwrite(tab, file.path(opt$outdir, "figure5F_ligand_receptors.tsv"), sep = "\t", na = "NA", quote = FALSE)

edges <- inc[displayable == TRUE & magnitude_rank <= opt$mag_thr,
             .(source, ligand_complex, receptor_complex, magnitude_rank)]
setorder(edges, source, magnitude_rank)
fwrite(edges, file.path(opt$outdir, "figure5F_incoming_edges.tsv"), sep = "\t", na = "NA", quote = FALSE)

all_h <- fread(req(opt$liana_all))
agt <- all_h[ligand_complex == "AGT" & has_subunit(receptor_complex, "AGTR1"),
             .(source, target, ligand_complex, receptor_complex, magnitude_rank)]
agt[, supported_if_it_were_a_ligand := magnitude_rank <= opt$mag_thr]
setorder(agt, target, magnitude_rank)
fwrite(agt, file.path(opt$outdir, "agt_agtr1_liana_edges.tsv"), sep = "\t", na = "NA", quote = FALSE)

message(sprintf("%d ligand-receptor rows; %d incoming edges; %d AGT->AGTR1 rows",
                nrow(tab), nrow(edges), nrow(agt)))
