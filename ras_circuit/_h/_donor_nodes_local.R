## Donor node table for scripts outside 07.ras_network.R.
##
## 07.ras_network.R builds its donor nodes from at1r_response_metadata.tsv.gz, a Tier 2
## (cell-level) file. This file rebuilds the same table in one of two modes:
##
##   meta = <at1r_response_metadata.tsv.gz>   EXACT. Peri_AT1R_response is the mean over all
##       of a donor's pericytes, as in 07, and the TGF-beta activity nodes (progeny_TGFb,
##       tf_SMAD2, tf_SMAD3; not nodes of 07) are built the same way. The unit-reconstructed
##       values are kept beside them as <node>__unit so the two can be compared.
##   meta = NULL (file not on disk)            APPROXIMATE for those four nodes: the
##       n_cells-weighted mean of the donor's donor x subcluster units (>= 5 cells each), so
##       cells in smaller units are missing (median 94% of a donor's pericytes covered).
##
## In both modes:
##   RAS / TGF-beta ligand nodes   ras_circuit_pseudobulk.tsv.gz        EXACT (same code as 07)
##   EC readout                    ras_circuit_pseudobulk + receiver_programs  EXACT
##   BM, FIB, BM_minus_FIB         agtr1_count_input.tsv.gz (cell level)       EXACT
##   state-programme scores        continuum_metadata.tsv.gz (cell level)      EXACT
##
## The donor floor is 07's: >= 10 pericytes for every pericyte score node. A script that
## sources this MUST print check_against_07() before using an estimate. With `meta`, every
## edge must reproduce 07 to rounding; without it, the edges that do not involve the response
## reproduce 07 exactly and the ones that do should agree to about the second decimal.
##
## Source AFTER _stats_common.R (uses read_req, z_within_dataset).

UNIT_ACTIVITY <- c("at1r_response_score", "progeny_TGFb", "tf_SMAD2", "tf_SMAD3")

## (cell type, gene, node name): identical to 07.ras_network.R `spec`
RAS_SPEC <- list(c("Vascular smooth muscle", "AGT", "VSMC_AGT"),
                 c("Alveolar fibroblasts", "AGT", "AlvFib_AGT"),
                 c("Adventitial fibroblasts", "AGT", "AdvFib_AGT"),
                 c("EC aerocyte capillary", "ACE", "ECaero_ACE"),
                 c("EC general capillary", "ACE", "ECgcap_ACE"),
                 c("Alveolar macrophages", "ACE", "AlvMac_ACE"),
                 c("Interstitial macrophages", "ACE", "IntMac_ACE"),
                 c("Mast cells", "CMA1", "Mast_CMA1"),
                 c("Mast cells", "CTSG", "Mast_CTSG"),
                 c("Pericytes", "AGTR1", "Peri_AGTR1"),
                 c("Pericytes", "ACE2", "Peri_ACE2"),
                 c("Pericytes", "MAS1", "Peri_MAS1"))
AGT_SOURCE_NODES <- c("VSMC_AGT", "AlvFib_AGT", "AdvFib_AGT")
PROCESSING_NODES <- c("ECaero_ACE", "ECgcap_ACE", "AlvMac_ACE", "IntMac_ACE",
                      "Mast_CMA1", "Mast_CTSG")

build_donor_nodes <- function(pseudobulk, programs, units, counts, continuum,
                              min_cells = 5L, min_peri = 10L, extra_spec = list(),
                              meta = NULL) {
    pb <- read_req(pseudobulk)[n_cells >= min_cells]
    prog <- read_req(programs)
    unit_node <- function(ct, g, nm) {
        col <- paste0(g, "__expr")
        x <- pb[ccc_group == ct, c("donor_id", col, "mean_log10_total_counts"), with = FALSE]
        setnames(x, c("donor_id", nm, paste0("depth__", nm))); x
    }
    tabs <- lapply(c(RAS_SPEC, extra_spec), function(s) unit_node(s[1], s[2], s[3]))
    ecg <- prog[program == "EC_readout", gene]
    ec <- rbindlist(lapply(c("EC aerocyte capillary", "EC general capillary"), function(ct) {
        x <- pb[ccc_group == ct]
        cols <- intersect(paste0(ecg, "__expr"), names(x))
        z <- sapply(cols, function(c) z_within_dataset(x[[c]], x$dataset))
        data.table(donor_id = x$donor_id, v = rowMeans(as.matrix(z), na.rm = TRUE),
                   dep = x$mean_log10_total_counts)
    }))
    tabs[[length(tabs) + 1]] <- ec[, .(EC_readout = mean(v), depth__EC_readout = mean(dep)),
                                   by = donor_id]

    ## pericyte score nodes
    cnt <- read_req(counts)
    cont <- read_req(continuum); setnames(cont, 1, "index")
    cell <- merge(cnt, cont[, .(index, synthetic_contractile_score, inflammatory_score,
                                activated_migratory_score, vascular_stabilizing_score)],
                  by = "index")
    if (nrow(cell) != nrow(cnt)) stop("continuum metadata does not cover the count table")
    peri <- cell[, .(n_peri = .N,
                     contractile = mean(synthetic_contractile_score),
                     inflammatory = mean(inflammatory_score),
                     activated_migratory = mean(activated_migratory_score),
                     vascular_stabilizing = mean(vascular_stabilizing_score),
                     BM = mean(basement_membrane_score), FIB = mean(fibrillar_collagen_score),
                     BM_minus_FIB = mean(basement_membrane_score - fibrillar_collagen_score),
                     depth_peri = mean(log10_total_counts)), by = donor_id]
    un <- read_req(units)
    act <- un[, c(.(n_unit_cells = sum(n_cells)),
                  lapply(.SD, function(v) weighted.mean(v, n_cells))),
              by = donor_id, .SDcols = UNIT_ACTIVITY]
    setnames(act, "at1r_response_score", "Peri_AT1R_response")
    ACT_NODES <- c("Peri_AT1R_response", "progeny_TGFb", "tf_SMAD2", "tf_SMAD3")
    exact <- !is.null(meta) && file.exists(meta)
    if (exact) {
        ## 07's construction: the mean over ALL of the donor's pericytes.
        m <- read_req(meta); setnames(m, 1, "index")
        if (nrow(m) != nrow(cnt) || !setequal(m$index, cnt$index))
            stop("response metadata and the count table do not hold the same cells")
        ex <- m[, .(Peri_AT1R_response = mean(at1r_response_score),
                    progeny_TGFb = mean(progeny_TGFb), tf_SMAD2 = mean(tf_SMAD2),
                    tf_SMAD3 = mean(tf_SMAD3)), by = donor_id]
        setnames(act, ACT_NODES, paste0(ACT_NODES, "__unit"))
        act <- merge(ex, act, by = "donor_id", all.x = TRUE)
        act[is.na(n_unit_cells), n_unit_cells := 0L]
    }
    attr(act, "exact") <- exact
    peri <- merge(peri, act, by = "donor_id", all.x = TRUE)[n_peri >= min_peri]
    message(sprintf("response / TGF-beta activity nodes: %s", if (exact)
        "EXACT (cell-level means from the response metadata, as 07)" else
        "APPROXIMATE (unit-reconstructed; response metadata not on disk)"))
    message(sprintf("pericyte score nodes: %d donors (>= %d pericytes); unit coverage of their cells: median %.0f%%, min %.0f%%",
                    nrow(peri), min_peri, 100 * median(peri$n_unit_cells / peri$n_peri),
                    100 * min(peri$n_unit_cells / peri$n_peri)))
    PERI <- c("Peri_AT1R_response", "progeny_TGFb", "tf_SMAD2", "tf_SMAD3", "contractile",
              "inflammatory", "activated_migratory", "vascular_stabilizing", "BM", "FIB",
              "BM_minus_FIB")
    for (v in PERI) peri[[paste0("depth__", v)]] <- peri$depth_peri
    unit_chk <- grep("__unit$", names(peri), value = TRUE)
    tabs[[length(tabs) + 1]] <- peri[, !c("n_peri", "depth_peri", "n_unit_cells", unit_chk),
                                     with = FALSE]

    meta_d <- unique(pb[ccc_group == "Pericytes", .(donor_id, study, dataset, disease_group)])
    nd <- Reduce(function(a, b) merge(a, b, by = "donor_id", all = TRUE), tabs)
    nd <- merge(meta_d, nd, by = "donor_id")          # pericyte-bearing donors only, as 07
    nd <- merge(nd, cell[, .(n_peri = .N), by = donor_id], by = "donor_id", all.x = TRUE)
    ## Exact-versus-unit comparison for the four activity nodes (donors above the floor).
    if (exact) attr(nd, "unit_check") <- peri[, c("donor_id", "n_peri", "n_unit_cells", ACT_NODES,
                                                  unit_chk), with = FALSE]
    attr(nd, "exact") <- exact
    nd
}

node_names <- function(nd) setdiff(grep("^depth__", names(nd), value = TRUE, invert = TRUE),
                                   c("donor_id", "study", "dataset", "disease_group", "n_peri"))

## 07's residualize(): every node on its own unit's depth with (1 | study), scaled to SD 1.
## `index_sets` adds mean-of-residual indices with a minimum number of present components.
residualize_nodes <- function(d, adj_disease = FALSE, index_sets = list()) {
    R <- d[, .(donor_id, study, dataset, disease_group)]
    for (v in node_names(d)) {
        dv <- d[is.finite(get(v)) & is.finite(get(paste0("depth__", v)))]
        if (nrow(dv) < 15) { R[, (v) := NA_real_]; next }
        dv[, y := get(v)]; dv[, dep := get(paste0("depth__", v))]
        f <- if (adj_disease && uniqueN(dv$disease_group) > 1)
            y ~ dep + disease_group + (1 | study) else y ~ dep + (1 | study)
        fit <- try(suppressMessages(lmer(f, data = dv)), silent = TRUE)
        r <- if (inherits(fit, "try-error"))
            resid(lm(update(nobars(f), . ~ . + study), data = dv)) else resid(fit)
        R[dv, (v) := r / sd(r), on = "donor_id"]
    }
    sets <- c(list(AGT_source_index = list(nodes = AGT_SOURCE_NODES, k = 2L),
                   processing_index = list(nodes = PROCESSING_NODES, k = 3L)), index_sets)
    for (nm in names(sets)) {
        M <- as.matrix(R[, sets[[nm]]$nodes, with = FALSE]); k <- rowSums(is.finite(M))
        R[, (nm) := fifelse(k >= sets[[nm]]$k, rowMeans(M, na.rm = TRUE), NA_real_)]
    }
    R
}

## Spearman partial correlation, verbatim from 07.ras_network.R
pcor <- function(R, from, to, given = "") {
    g <- if (nzchar(given)) strsplit(given, "\\+")[[1]] else character(0)
    cols <- c(from, to, g)
    X <- R[, ..cols]; X <- X[complete.cases(X)]
    n <- nrow(X)
    if (n < 15) return(list(rho = NA_real_, p = NA_real_, n = n))
    rk <- as.data.table(lapply(X, rank))
    if (length(g)) {
        fx <- resid(lm(reformulate(g, from), data = rk))
        fy <- resid(lm(reformulate(g, to), data = rk))
    } else { fx <- rk[[from]]; fy <- rk[[to]] }
    ct <- suppressWarnings(cor.test(fx, fy))
    r <- unname(ct$estimate); df <- n - 2 - length(g)
    tt <- r * sqrt(df / max(1e-12, 1 - r^2))
    list(rho = r, p = 2 * pt(-abs(tt), df), n = n)
}

## Edge table with a donor bootstrap (residuals held fixed, as 07).
edge_stats <- function(R, edges, nboot = 1000L) {
    one <- function(Rx) vapply(seq_len(nrow(edges)), function(i)
        pcor(Rx, edges$from[i], edges$to[i], edges$given[i])$rho, numeric(1))
    out <- copy(edges)
    st <- lapply(seq_len(nrow(out)), function(i) pcor(R, out$from[i], out$to[i], out$given[i]))
    out[, `:=`(partial_rho = sapply(st, `[[`, "rho"), p_value = sapply(st, `[[`, "p"),
               n_donors = sapply(st, `[[`, "n"))]
    if (nboot > 0) {
        B <- vapply(seq_len(nboot), function(b) one(R[sample.int(nrow(R), replace = TRUE)]),
                    numeric(nrow(edges)))
        B <- matrix(B, nrow = nrow(edges))
        out[, `:=`(boot_lo = apply(B, 1, quantile, 0.025, na.rm = TRUE),
                   boot_hi = apply(B, 1, quantile, 0.975, na.rm = TRUE))]
    }
    out
}

## The reproduction gate: 07's allowed and forbidden edges, recomputed on the local nodes,
## next to the values 07 wrote. Rows that do not touch the response must match exactly.
check_against_07 <- function(R, ref_file) {
    ref <- read_req(ref_file)[arm == "primary" & family %in% c("allowed", "forbidden")]
    ref[is.na(given), given := ""]
    e <- edge_stats(R, ref[, .(from, to, given, family)], nboot = 0L)
    m <- merge(e, ref[, .(from, to, family, rho_07 = partial_rho, n_07 = n_donors)],
               by = c("from", "to", "family"))
    m[, `:=`(diff = partial_rho - rho_07,
             uses_unit_reconstruction = from == "Peri_AT1R_response" | to == "Peri_AT1R_response" |
                 grepl("Peri_AT1R_response", given))]
    m[, .(family, from, to, given, rho_local = round(partial_rho, 4), rho_07 = round(rho_07, 4),
          diff = round(diff, 4), n_local = n_donors, n_07, uses_unit_reconstruction)]
}
