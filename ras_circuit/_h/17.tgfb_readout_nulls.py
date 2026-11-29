"""
Matched nulls for the TGF-beta readouts, and an independent TGF-beta score.

WHY. 15.tgfb_angii_joint.R reads every TGF-beta coefficient against zero, because the
detection-matched null panels on disk exist only for the Ang II signature (04) and for the
two curated arms (basement_membrane/_h/11). A panel score regressed on another panel score
has a positive null (memory: gene-set-score-null-not-zero), so "PROGENy TGFb tracks the
basement-membrane score" cannot be interpreted until the same model is fitted to control
readouts of equal sparsity. This script builds those controls from the pericyte object.

(1) ULM readouts (progeny_TGFb, tf_SMAD2, tf_SMAD3). The activity is decoupler's ULM: per
    cell, the t-value of the Pearson correlation, across genes, between log-normalised
    expression and the regulator's target weights (0 for non-targets). It is re-implemented
    here in closed form (decoupler is not installed on the workstation) and CHECKED against
    the values 03 stored in at1r_response_metadata.tsv.gz before anything else is used.
    Like decoupler, it fits over the genes detected in at least one cell (see main()).
    Null regulator k keeps every weight and swaps each target for a random gene drawn from
    the 40 pool genes nearest to it in pericyte detection (no gene twice in one regulator).
    This differs from 11's matcher, which takes the single nearest gene: with ~500 targets
    the nearest-gene rule gives almost the same panel every time.
(2) Independent score. MSigDB Hallmark TGF_BETA_SIGNALING (16.export_hallmark_tgfb.R),
    pruned of every gene in the Ang II signature, the state / matrix / tracer / TGF-beta /
    RAS panels (03's excluded()), the legacy AT1R_PROGRAM, PROGENy TGFb targets and
    CollecTRI SMAD2/SMAD3 targets ("hallmark_indep"). A second version prunes only what 03
    prunes plus the signature ("hallmark_relaxed"); it overlaps PROGENy and is NOT an
    independent readout, it shows what the pruning costs. Both are scored with the
    IDENTICAL sc.tl.score_genes call as 03, and hallmark_indep gets 1,000 detection-matched
    null panels with 11's matcher, unchanged (same design as the Ang II null).

All scores are aggregated to donor x pericyte_state means; 18.tgfb_null_models.R applies the
>= 5-cell floor and fits the models.

Outputs (ras_circuit/_m):
  tgfb_readout_units.tsv.gz             unit means of the recomputed ULM readouts and the
                                        two Hallmark scores
  tgfb_readout_null_pseudobulk.tsv.gz   unit means of every null readout
  stats_data/tgfb_readout_null_audit.tsv    ULM reproduction, detection matching, panel sizes
  stats_data/tgfb_hallmark_pruning.tsv      every Hallmark gene with its prune reasons
  tgfb_hallmark_null_panels.tsv             genes drawn for each hallmark_indep null panel

Run from ras_circuit/_m (micromamba env cos_local):
  python ../_h/17.tgfb_readout_nulls.py --adata ../../pericyte_states/_m/pericyte_states.h5ad
"""
import argparse
import importlib.util
import logging
import sys
import types
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "basement_membrane" / "_h"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
# 11.tgfb_null_panels.py imports session_info at module level; it is only used for the
# reproducibility footer of that script and is not installed in cos_local.
sys.modules.setdefault("session_info", types.ModuleType("session_info"))

ULM_SOURCES = [("progeny_human_top500.tsv", "TGFb", "progeny_TGFb"),
               ("collectri_human.tsv", "SMAD2", "tf_SMAD2"),
               ("collectri_human.tsv", "SMAD3", "tf_SMAD3")]


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ulm(X, W):
    """decoupler ULM. X cells x genes (csr), W genes x K (sparse or dense) -> cells x K t.

    r = Pearson correlation across genes; t = r * sqrt(df / ((1 - r)(1 + r))), df = G - 2.
    """
    G = X.shape[1]
    sx = np.asarray(X.sum(axis=1)).ravel()
    sxx = np.asarray(X.multiply(X).sum(axis=1)).ravel()
    mx = sx / G
    sdx = np.sqrt((sxx - G * mx ** 2) / (G - 1))
    W = sp.csc_matrix(W)
    sw = np.asarray(W.sum(axis=0)).ravel()
    sww = np.asarray(W.multiply(W).sum(axis=0)).ravel()
    mw = sw / G
    sdw = np.sqrt((sww - G * mw ** 2) / (G - 1))
    xw = np.asarray((X @ W).todense())
    cov = (xw - G * np.outer(mx, mw)) / (G - 1)
    r = cov / np.outer(sdx, sdw)
    return r * np.sqrt((G - 2) / ((1.0 - r + 1e-16) * (1.0 + r + 1e-16)))


def window_match(targets_det, pool_det_sorted, pool_idx_sorted, n_null, rng, half=20):
    """n_null x n_targets pool indices, each within the 2*half nearest by detection."""
    pos = np.searchsorted(pool_det_sorted, targets_det)
    n_pool = pool_det_sorted.size
    lo = np.clip(pos - half, 0, n_pool - 2 * half)
    out = np.empty((n_null, targets_det.size), dtype=np.int64)
    for k in range(n_null):
        used = set()
        order = rng.permutation(targets_det.size)   # no target systematically gets last pick
        for j in order:
            cand = lo[j] + rng.permutation(2 * half)
            pick = next((c for c in cand if c not in used), None)
            if pick is None:                         # window exhausted: widen
                wide = np.arange(max(0, lo[j] - 5 * half), min(n_pool, lo[j] + 7 * half))
                pick = next(c for c in rng.permutation(wide) if c not in used)
            used.add(pick)
            out[k, j] = pool_idx_sorted[pick]
    return out


def main():
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("--adata", type=Path, required=True)
    p.add_argument("--networks", type=Path, default=Path("./networks"))
    p.add_argument("--audit", type=Path, default=Path("./stats_data/at1r_signature_audit.tsv"))
    p.add_argument("--meta", type=Path, default=Path("./at1r_response_metadata.tsv.gz"))
    p.add_argument("--outdir", type=Path, default=Path("."))
    p.add_argument("--n-null", type=int, default=1000)
    p.add_argument("--seed", type=int, default=13)
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    (a.outdir / "stats_data").mkdir(parents=True, exist_ok=True)
    import scanpy as sc

    nm = load(ROOT / "basement_membrane" / "_h" / "11.tgfb_null_panels.py", "tgfb_null")
    sc3 = load(Path(__file__).resolve().parent / "03.at1r_response_score.py", "at1r03")
    rng = np.random.default_rng(a.seed)

    adata = nm.load_anndata(a.adata)
    det = nm.detection_frac(adata)
    genes = np.asarray(adata.var_names)
    gix = pd.Series(np.arange(genes.size), index=genes)
    X = sp.csr_matrix(adata.X).astype(np.float64)
    logging.info(f"pericytes: {adata.n_obs} x {adata.n_vars}")
    # decoupler (dc.mt.ulm, empty=True by default) drops features that are zero in every
    # cell before fitting, so 03's activities are correlations over the NON-EMPTY genes
    # only. Fitting over all 55,329 genes gives r ~0.993-0.998 against the stored values;
    # over the non-empty genes it reproduces them to ~1e-12. The ULM block below therefore
    # works in that universe; the Hallmark block (score_genes, as 03) keeps every gene.
    nonempty = np.asarray((X != 0).sum(axis=0)).ravel() > 0
    ugenes = genes[nonempty]
    ugix = pd.Series(np.arange(ugenes.size), index=ugenes)
    Xu = X[:, nonempty]
    det_u = det[ugenes].to_numpy()
    logging.info(f"ULM universe: {ugenes.size} non-empty of {genes.size} genes")

    aud = pd.read_csv(a.audit, sep="\t")
    ex03 = sc3.excluded()
    base_ex = set(ex03) | set(aud["gene"]) | set(sc3.AT1R_PROGRAM) | nm.excluded_genes()
    meta = pd.read_csv(a.meta, sep="\t", index_col=0)
    if not meta.index.equals(adata.obs_names):
        meta = meta.reindex(adata.obs_names)
    if meta["donor_id"].isna().any():
        raise AssertionError("response metadata does not cover the object")

    audit, store, null_store = [], {}, {}
    nets = {}
    for fname, source, col in ULM_SOURCES:
        net = pd.read_csv(a.networks / fname, sep="\t")
        net = net[(net["source"] == source) & net["target"].isin(genes)]
        net = net.drop_duplicates("target")
        nets[col] = net
    all_targets = set().union(*[set(n["target"]) for n in nets.values()])

    # ---- (1) ULM readouts: reproduce, then null -------------------------------------
    for col, net in nets.items():
        net = net[net["target"].isin(ugenes)]       # decoupler drops all-zero targets too
        tix = ugix[net["target"]].to_numpy()
        w = net["weight"].to_numpy(dtype=np.float64)
        W = sp.csc_matrix((w, (tix, np.zeros(tix.size, dtype=int))), shape=(ugenes.size, 1))
        obs = ulm(Xu, W)[:, 0]
        ref = meta[col].to_numpy()
        rr = float(np.corrcoef(obs, ref)[0, 1])
        mad = float(np.max(np.abs(obs - ref)))
        logging.info(f"[{col}] {tix.size} targets; reproduction of 03: r = {rr:.6f}, "
                     f"max |diff| = {mad:.4g}")
        if rr < 0.999:
            raise AssertionError(f"{col}: closed-form ULM does not reproduce the stored "
                                 f"activity (r = {rr:.4f}); the null would not be comparable")
        store["ulm_" + col] = obs

        pool = np.array([g for g in genes if g not in base_ex and g not in all_targets
                         and det[g] > 0])
        pdet = det[pool].to_numpy()
        o = np.argsort(pdet, kind="stable")
        # pool genes all have det > 0, so all are in the non-empty universe
        picks = window_match(det[net["target"]].to_numpy(), pdet[o], ugix[pool].to_numpy()[o],
                             a.n_null, rng)
        rows = picks.ravel()
        cols_ = np.repeat(np.arange(a.n_null), tix.size)
        Wn = sp.csc_matrix((np.tile(w, a.n_null), (rows, cols_)),
                           shape=(ugenes.size, a.n_null))
        T = ulm(Xu, Wn)
        for k in range(a.n_null):
            null_store[f"null_{col}_{k + 1:04d}"] = T[:, k].astype(np.float32)
        achieved = det_u[picks].mean(axis=1)
        audit.append({"readout": col, "kind": "ULM (weights kept, targets swapped)",
                      "n_genes": tix.size, "pool_size": pool.size,
                      "reproduction_r_vs_03": rr, "reproduction_max_abs_diff": mad,
                      "target_mean_detect": float(det[net["target"]].mean()),
                      "null_mean_detect": float(achieved.mean()),
                      "null_mean_detect_sd": float(achieved.std()),
                      "n_null": a.n_null})
        logging.info(f"[{col}] null: target detection {det[net['target']].mean():.4f}, "
                     f"achieved {achieved.mean():.4f}")

    # ---- (2) Hallmark scores ---------------------------------------------------------
    hm = pd.read_csv(a.networks / "hallmark_tgf_beta_signaling.tsv", sep="\t")
    pg = set(nets["progeny_TGFb"]["target"])
    ct = set(nets["tf_SMAD2"]["target"]) | set(nets["tf_SMAD3"]["target"])
    prn = []
    for g in hm["gene_symbol"]:
        why = []
        if g not in gix.index:
            why.append("absent")
        if g in ex03:
            why.append(ex03[g])
        if g in set(aud["gene"]):
            why.append("angII_signature")
        if g in sc3.AT1R_PROGRAM:
            why.append("legacy_AT1R_PROGRAM")
        strict = list(why)
        if g in pg:
            strict.append("progeny_TGFb")
        if g in ct:
            strict.append("collectri_SMAD2_SMAD3")
        prn.append({"gene": g, "pericyte_detect": float(det[g]) if g in gix.index else np.nan,
                    "pruned_relaxed": ";".join(why), "pruned_indep": ";".join(strict),
                    "in_hallmark_relaxed": not why, "in_hallmark_indep": not strict})
    prn = pd.DataFrame(prn)
    prn.to_csv(a.outdir / "stats_data" / "tgfb_hallmark_pruning.tsv", sep="\t", index=False)
    indep = prn.loc[prn["in_hallmark_indep"], "gene"].tolist()
    relaxed = prn.loc[prn["in_hallmark_relaxed"], "gene"].tolist()
    logging.info(f"Hallmark TGF-beta: {len(hm)} genes -> indep {len(indep)}, relaxed {len(relaxed)}")
    if len(indep) < 15:
        raise SystemExit(f"only {len(indep)} Hallmark genes survive pruning; too few to score")
    tmp = {}
    nm.score_into(adata, indep, "hallmark_indep_score", a.seed, tmp)
    nm.score_into(adata, relaxed, "hallmark_relaxed_score", a.seed, tmp)
    store.update(tmp)

    pool = [g for g in genes if g not in base_ex and g not in all_targets
            and g not in set(hm["gene_symbol"]) and det[g] > 0]
    panels = nm.matched_panels(indep, det, pool, a.n_null, rng)
    prow = []
    for k, panel in enumerate(panels, start=1):
        c = f"null_hallmark_indep_{k:04d}"
        nm.score_into(adata, panel, c, a.seed, null_store)
        prow.append({"panel": c, "genes": ",".join(panel),
                     "mean_detect": float(det[panel].mean())})
        if k % 100 == 0:
            logging.info(f"[hallmark_indep] scored {k}/{a.n_null}")
    pd.DataFrame(prow).to_csv(a.outdir / "tgfb_hallmark_null_panels.tsv", sep="\t", index=False)
    audit.append({"readout": "hallmark_indep", "kind": "score_genes (11's nearest-gene matcher)",
                  "n_genes": len(indep), "pool_size": len(pool),
                  "target_mean_detect": float(det[indep].mean()),
                  "null_mean_detect": float(np.mean([r["mean_detect"] for r in prow])),
                  "null_mean_detect_sd": float(np.std([r["mean_detect"] for r in prow])),
                  "n_null": a.n_null})
    audit.append({"readout": "hallmark_relaxed", "kind": "score_genes (no null; overlaps PROGENy)",
                  "n_genes": len(relaxed),
                  "target_mean_detect": float(det[relaxed].mean()), "n_null": 0})
    pd.DataFrame(audit).to_csv(a.outdir / "stats_data" / "tgfb_readout_null_audit.tsv",
                               sep="\t", index=False)

    # ---- unit means ------------------------------------------------------------------
    key = adata.obs[["donor_id", "pericyte_state"]].reset_index(drop=True)
    un = pd.concat([key, pd.DataFrame(store)], axis=1)
    g = un.groupby(["donor_id", "pericyte_state"], observed=True)
    units = g[list(store)].mean()
    units.insert(0, "n_cells", g.size())
    units.reset_index().to_csv(a.outdir / "tgfb_readout_units.tsv.gz", sep="\t", index=False)
    nl = pd.concat([key, pd.DataFrame(null_store)], axis=1)
    nl.groupby(["donor_id", "pericyte_state"], observed=True)[list(null_store)].mean() \
        .reset_index().to_csv(a.outdir / "tgfb_readout_null_pseudobulk.tsv.gz", sep="\t",
                              index=False)
    logging.info(f"units: {units.shape[0]}; null readouts: {len(null_store)}")
    print(pd.DataFrame(audit).to_string(index=False))


if __name__ == "__main__":
    main()
