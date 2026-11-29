#!/bin/bash
## Donor x cell-type pseudobulk of the TGF-beta activation machinery over the CCC niche.
## Needs cell_communication/_m/ccc_niche.h5ad (Tier 2, 12.3 GB). Run from ras_circuit/_m:
##     bash ../_h/19a.tgfb_activator_pseudobulk.sh
## Uses the generic aggregator basement_membrane/_h/02.niche_pseudobulk.py unchanged, so the
## table has the same units, normalisation (expm1 -> mean -> log1p) and covariates as
## ras_circuit_pseudobulk.tsv.gz. session_info is stubbed because it is not installed in the
## workstation environment (cos_local) and is used only for that script's footer.
set -euo pipefail
ADATA=../../cell_communication/_m/ccc_niche.h5ad
[[ -s $ADATA ]] || { echo "missing $ADATA" >&2; exit 1; }
mkdir -p logs
micromamba run -n cos_local python - "$ADATA" <<'PY' 2>&1 | tee logs/tgfb_activator_pseudobulk.log
import runpy, sys, types
stub = types.ModuleType("session_info"); stub.show = lambda *a, **k: None
sys.modules["session_info"] = stub
sys.argv = ["02.niche_pseudobulk.py", "--adata", sys.argv[1],
            "--genes", "../_h/tgfb_activator_panel.tsv",
            "--outfile", "./tgfb_activator_pseudobulk.tsv.gz"]
runpy.run_path("../../basement_membrane/_h/02.niche_pseudobulk.py", run_name="__main__")
PY
