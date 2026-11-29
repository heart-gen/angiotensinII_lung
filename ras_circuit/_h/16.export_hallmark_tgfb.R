## Export an INDEPENDENT TGF-beta gene set for the readout-separability check (17/18).
##
## Why: the two TGF-beta readouts used so far are not independent of the Ang II response
## programme -- 4 of its 11 scored genes are PROGENy TGFb targets -- and the curated
## SMAD/IEG arms are this repository's own panels. A third readout is needed that (i) was
## derived elsewhere, (ii) is citable, and (iii) can be pruned to share no gene with the
## Ang II signature, the state / matrix / tracer / TGF-beta panels, the RAS panel, or the
## PROGENy TGFb and CollecTRI SMAD2/SMAD3 target sets already used.
##
## Source: MSigDB Hallmark HALLMARK_TGF_BETA_SIGNALING (Liberzon et al., Cell Syst 2015,
## doi:10.1016/j.cels.2015.12.004), read OFFLINE from the msigdbr cache on the workstation.
## Note the set mixes TGF-beta-induced genes with pathway components (receptors, SMADs,
## SMURFs); it is a pathway-membership readout, not a perturbation footprint.
##
## The pruning itself is done in 17 (it needs the same exclusion code 03 uses); this script
## only freezes the gene list and its provenance.
##
## Run from ras_circuit/_m with the SYSTEM R (msigdbr lives in ~/R/library, not in fig5_r):
##   Rscript ../_h/16.export_hallmark_tgfb.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages(library(msigdbr))

SET <- "HALLMARK_TGF_BETA_SIGNALING"
h <- msigdbr(species = "Homo sapiens", collection = "H")
x <- unique(h[h$gs_name == SET, c("gs_name", "gene_symbol", "ensembl_gene", "gs_id",
                                  "gs_pmid", "gs_url", "db_version")])
x <- x[!duplicated(x$gene_symbol), ]
x <- x[order(x$gene_symbol), ]
if (nrow(x) < 40) stop(SET, " has only ", nrow(x), " genes; expected 54")
dir.create("networks", showWarnings = FALSE)
out <- file.path("networks", "hallmark_tgf_beta_signaling.tsv")
write.table(x, out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%s\tsource=msigdbr %s (offline cache); MSigDB %s; set %s; n=%d; md5=%s; exported %s\n",
            basename(out), as.character(packageVersion("msigdbr")),
            paste(unique(x$db_version), collapse = ","), SET, nrow(x),
            unname(tools::md5sum(out)), format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    file = file.path("networks", "PROVENANCE.txt"), append = TRUE)
cat(sprintf("wrote %s: %d genes (MSigDB %s, PMID %s)\n", out, nrow(x),
            paste(unique(x$db_version), collapse = ","), paste(unique(x$gs_pmid), collapse = ",")))
