#!/bin/bash
#SBATCH --account=bio250020p
#SBATCH --partition=RM-small
#SBATCH --job-name=assemble_figures
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=kj.benjamin90@gmail.com
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:45:00
#SBATCH --output=logs/assemble_figures.log

log_message() { echo "$(date '+%Y-%m-%d %H:%M:%S') - $1"; }
log_message "**** Job starts ****"; echo "Job id: ${SLURM_JOBID}"
source /etc/profile.d/modules.sh
module purge; module load anaconda3/2024.10-1; module list
eval "$(conda shell.bash hook)"

# Submitted from figures/_m so getwd()/../.. resolves to project root.
log_message "**** Export pericyte UMAP coords (scRNA_env) ****"
conda activate /ocean/projects/bio250020p/shared/opt/env/scRNA_env
python ../_h/00.export_pericyte_umap.py \
       --adata ../../pericyte_states/_m/pericyte_states.h5ad --outdir ./
if [ $? -ne 0 ]; then log_message "Error: UMAP export failed"; exit 1; fi
conda deactivate

conda activate /ocean/projects/bio250020p/shared/opt/env/R_env

log_message "**** Integrated pericyte-layer figure (main + supplement) ****"
Rscript ../_h/pericyte_layer_figure.R
if [ $? -ne 0 ]; then log_message "Error: pericyte-layer figure failed"; exit 1; fi

log_message "**** S3: pericyte-state stability + annotation ****"
Rscript ../_h/state_annotation_figure.R
if [ $? -ne 0 ]; then log_message "Error: state annotation figure failed"; exit 1; fi

log_message "**** S4: AGTR1 dropout vs distinct population ****"
Rscript ../_h/agtr1_dropout_figure.R
if [ $? -ne 0 ]; then log_message "Error: AGTR1 dropout figure failed"; exit 1; fi

log_message "**** S6: unsupervised CoGAPS validation of the programs ****"
Rscript ../_h/cogaps_validation_figure.R
if [ $? -ne 0 ]; then log_message "Error: CoGAPS validation figure failed"; exit 1; fi

log_message "**** Basement-membrane figure + S10, S15 ****"
Rscript ../_h/basement_membrane_figure.R
if [ $? -ne 0 ]; then log_message "Error: basement-membrane figure failed"; exit 1; fi

log_message "**** S7: pericyte continuum stability ****"
Rscript ../_h/continuum_stability_figure.R
if [ $? -ne 0 ]; then log_message "Error: continuum stability figure failed"; exit 1; fi

log_message "**** S8: NicheNet specificity + donor validation ****"
Rscript ../_h/nichenet_specificity_figure.R
if [ $? -ne 0 ]; then log_message "Error: nichenet specificity figure failed"; exit 1; fi

log_message "**** S9: receiver robustness + BM-restricted signaling ****"
Rscript ../_h/receiver_robustness_figure.R
if [ $? -ne 0 ]; then log_message "Error: receiver robustness figure failed"; exit 1; fi

log_message "**** S11: discrete state composition by disease ****"
Rscript ../_h/state_composition_figure.R
if [ $? -ne 0 ]; then log_message "Error: state composition figure failed"; exit 1; fi

log_message "**** Manuscript figures (main + CCC/NicheNet + supplements) ****"
Rscript ../_h/manuscript_mechanism_figure.R
if [ $? -ne 0 ]; then log_message "Error: manuscript figures failed"; exit 1; fi

## The disease main figure, S16 (figureS_disease_robustness) and S12
## (figureS_sensitivity) used to be built here. They moved to
## heart-gen/lung-pericyte-analysis on 2026-09-10 with the disease analyses, and
## are built there by `figures/_h/step_figures.sh`. The gaps at S12 and S16 in
## the manifest below are deliberate; it reports what exists on disk.

log_message "**** Figure 5 + S18: RAS circuit (ras_circuit/_m) ****"
Rscript ../_h/ras_circuit_figure.R
if [ $? -ne 0 ]; then log_message "Error: RAS-circuit figure failed"; exit 1; fi

## Manuscript Figure 2 re-evaluates the pericyte-layer, continuum and RAS-circuit
## scripts for their panel objects, so it runs after all three.
log_message "**** Manuscript Figure 2 composite (pericyte programs) ****"
Rscript ../_h/pericyte_programs_composite.R
if [ $? -ne 0 ]; then log_message "Error: Figure 2 composite failed"; exit 1; fi

## Manifest last: it records which supplements actually exist on disk.
log_message "**** Panel manifest ****"
Rscript ../_h/assemble_mechanism_figures.R
if [ $? -ne 0 ]; then log_message "Error: manifest failed"; exit 1; fi
conda deactivate
log_message "**** Job ends ****"
