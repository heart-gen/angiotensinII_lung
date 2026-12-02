## Figure 3E (figure_ccc_nichenet): does the Ang II-response program track TGF-beta
## pathway activity in pericytes beyond matched controls?
##
## Unit: donor x pericyte state (>= 5 cells; 214 units, 95 donors). Scores are z within
## dataset; every estimate is the fixed effect of
##   lmer(y_z ~ x_z + mean_log10_counts + (1|donor_id) + (1|study))
## and is read against 1,000 matched controls fitted through the same model.
##
## Two control types, one facet each (they answer different questions):
##   signature-matched   readout ~ response; the response signature is swapped for
##                       detection-matched gene panels of the same size
##                       (ras_circuit/_m/stats_data/tgfb_angii_coupling.tsv, block B of
##                       ras_circuit/_h/15.tgfb_angii_joint.R)
##   readout-matched     response ~ readout; the readout's targets are swapped for
##                       detection-matched genes, weights kept
##                       (ras_circuit/_m/stats_data/tgfb_null_single.tsv, rows with
##                       outcome == at1r_response_score_z; ras_circuit/_h/18)
## The Hallmark set pruned of shared genes has only the second kind of control.
## The immediate-early arm (JUNB, ID1-3, CCN1, CCN2, CDKN1A) is drawn apart from the
## TGF-beta readouts: the analysis treats it as a dissociation/activation control
## (writings/BM_SUMMARY.md), not as a measure of TGF-beta signalling.
##
## Colour: vermillion where the empirical P (two-sided about the null centre) < 0.05.
## Grey band: null mean +/- 1.96 null SD. Bars: 95% CI of the estimate.
## ASCII only inside text (cairo_pdf mangles beta glyphs).
##
## Needs OKABE and .theme_ms from _fig_common.R in the calling environment.

tgfb_convergence_panel <- function(stats_dir) {
    req <- function(f) {
        p <- file.path(stats_dir, f)
        if (!file.exists(p)) stop("missing input: ", p, call. = FALSE)
        data.table::fread(p)
    }
    cp <- req("tgfb_angii_coupling.tsv")
    sn <- req("tgfb_null_single.tsv")[outcome == "at1r_response_score_z" &
                                          null_available == TRUE]

    a <- cp[, .(readout = sub("_z$", "", outcome), estimate, lo = ci_lo, hi = ci_hi,
                null_mean, null_sd, p_emp, n_units, n_donors,
                control = "Matched response signatures")]
    b <- sn[, .(readout, estimate, lo = estimate - 1.96 * SE, hi = estimate + 1.96 * SE,
                null_mean, null_sd, p_emp, n_units, n_donors,
                control = "Matched TGF-beta readouts")]
    d <- data.table::rbindlist(list(a, b))

    LAB <- c(tf_SMAD3 = "SMAD3 regulon", tf_SMAD2 = "SMAD2 regulon",
             progeny_TGFb = "PROGENy TGF-beta", tgfb_smad_score = "SMAD-proximal panel",
             hallmark_indep = "Hallmark TGF-beta (pruned)",
             tgfb_ieg_score = "Immediate-early panel")
    unknown <- setdiff(unique(d$readout), names(LAB))
    if (length(unknown)) stop("unlabelled readout(s): ", paste(unknown, collapse = ", "))
    if (length(unique(d$n_units)) != 1L || length(unique(d$n_donors)) != 1L)
        stop("readouts were fitted on different unit sets; the caption would be wrong")

    d[, lab := factor(LAB[readout], levels = rev(LAB))]
    d[, grp := factor(fifelse(readout == "tgfb_ieg_score", "Activation\ncontrol",
                              "TGF-beta\npathway"),
                      levels = c("TGF-beta\npathway", "Activation\ncontrol"))]
    d[, control := factor(control, levels = c("Matched response signatures",
                                              "Matched TGF-beta readouts"))]
    d[, sig := p_emp < 0.05]
    ## Formatted one value at a time: format() on a vector pads every entry to the
    ## longest one (0.39 would print as 0.390).
    d[, plab := sprintf("P = %s", vapply(p_emp, function(p)
        format(signif(p, 2), scientific = FALSE), ""))]
    xr <- range(c(d$lo, d$hi, d$null_mean - 1.96 * d$null_sd,
                  d$null_mean + 1.96 * d$null_sd), na.rm = TRUE)
    x_txt <- xr[2] + 0.06 * diff(xr)

    ggplot(d, aes(estimate, lab)) +
        geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.3) +
        geom_errorbarh(aes(xmin = null_mean - 1.96 * null_sd,
                           xmax = null_mean + 1.96 * null_sd),
                       height = 0, linewidth = 2.4, colour = "grey85") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.35) +
        geom_point(aes(colour = sig), size = 1.7) +
        geom_text(aes(x = x_txt, label = plab), hjust = 0, size = 2.1, colour = "grey25") +
        scale_colour_manual(values = c(`TRUE` = OKABE[4], `FALSE` = "grey55"),
                            labels = c(`TRUE` = "empirical P < 0.05",
                                       `FALSE` = "empirical P >= 0.05"),
                            name = NULL) +
        scale_x_continuous(expand = expansion(mult = c(0.04, 0.30))) +
        facet_grid(grp ~ control, scales = "free_y", space = "free_y") +
        labs(x = "Standardized coefficient, angiotensin II-response program and readout",
             y = NULL,
             caption = sprintf(paste0("%d donor x state units, %d donors; grey band, ",
                                      "1,000 matched controls (mean +/- 1.96 SD)"),
                               d$n_units[1], d$n_donors[1])) +
        .theme_ms(base = 8, legend = "bottom") +
        theme(strip.text = element_text(size = 6.5),
              strip.text.y = element_text(angle = 0, hjust = 0),
              axis.text.y = element_text(size = 6.5),
              legend.text = element_text(size = 6.5),
              legend.key.size = unit(3, "mm"),
              legend.margin = margin(0, 0, 0, 0),
              plot.caption = element_text(size = 5.5, hjust = 0))
}
