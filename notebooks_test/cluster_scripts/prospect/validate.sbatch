#!/bin/bash
#SBATCH --job-name=val
#SBATCH --account=plgnewphyscmb-cpu
#SBATCH --partition=plgrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
# Helios (Slurm) port of validate.pbs: CLASS correction of one PROSPECT profile (validate.py): chi^2 at
# the profile best fits with the emulator and with CLASS, then the CLASS profile and limits in
# validation/limits.txt. submit_mass_helios.sh sets -c (2 x points), --mem, --time and the dependency:
#   sbatch -J val_m11 -c 24 --mem 48G -t 02:00:00 -o $RUN/validate.log -d afterany:<prof> --export=ALL,RUN=$RUN validate.sbatch
# Results already present (chi2_chunk*.txt) are not recomputed.
: "${RUN:?set via --export=ALL,RUN=<run folder>}"
export ACCDM_ROOT=$WORK
P=$WORK/prospect
SCRIPT=$WORK/class_accDM_refactor/notebooks_test/cluster_scripts/emulator_chi2_validation.py
V=$RUN/validation
echo "start $(date)  host $(hostname)  job ${SLURM_JOB_ID:-?}  run $RUN"

source "$WORK/software/helios_env.sh"
conda activate "$WORK/envs/accDM"
python $P/validate.py prepare "$RUN" || exit 1
PARAM=$(ls "$RUN"/m*.param)
N=$(grep -vc '^#' "$V/points.txt")

source "$WORK/MontePython/planck/code/plc_3.0/plc-3.01/bin/clik_profile.sh"
export PYTHONPATH=$PYTHONPATH:$WORK/MontePython:$WORK/MontePython/montepython
export PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $WORK/MontePython || exit 1      # the evaluation script needs default.conf from here

conda activate "$WORK/envs/Connect_accDM"
OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 \
    python -u "$SCRIPT" evaluate --param "$PARAM" --points "$V/points.txt" \
    --results-dir "$V/chi2_connect" --chunk-size 1000 > "$V/connect_eval.log" 2>&1 \
    || { echo "emulator evaluation failed, see $V/connect_eval.log"; exit 1; }

# eftdes (pyfowl) adds 'non linear': 'halofit' but reads only pk_lin; the emulators are linear
DROP=
grep -q "'eftdes'" "$V/class.param" && DROP="--drop-cosmo-arg 'non linear'"

conda activate "$WORK/envs/accDM"
seq 0 $((N - 1)) | xargs -P "$N" -I{} sh -c \
    "OMP_NUM_THREADS=2 python -u '$SCRIPT' evaluate --param '$V/class.param' --points '$V/points.txt' \
     --results-dir '$V/chi2_class' --chunk-size 1 --index {} $DROP > '$V/class_eval_{}.log' 2>&1"

python $P/validate.py compare "$RUN"
echo "end $(date)"
