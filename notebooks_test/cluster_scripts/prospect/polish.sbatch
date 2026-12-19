#!/bin/bash
#SBATCH --job-name=polish
#SBATCH --account=plgnewphyscmb-cpu
#SBATCH --partition=plgrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
# Helios (Slurm) port of polish.pbs: finish a PROSPECT profile in CLASS (polish_class.py): one CLASS
# minimisation per profile point, started from the emulator best fit, plus restarts from perturbed
# starts at RESTARTS (convergence check); then the CLASS-minimised profile and limits in polish/.
# submit_mass_helios.sh sets -c (OMP x (points + restarts)), --mem, --time and the dependency:
#   sbatch -J pol_m11 -c 30 --mem 60G -t 12:00:00 -o $RUN/polish.log -d afterany:<val> \
#          --export="ALL,RUN=$RUN,RESTARTS=0 5 10,MAXFEV=400" polish.sbatch
: "${RUN:?set via --export=ALL,RUN=<run folder>}"
export ACCDM_ROOT=$WORK
P=$WORK/prospect
OMP=${OMP:-2}
RESTARTS=${RESTARTS:-}
MAXFEV=${MAXFEV:-300}
SUBSET=${SUBSET:-all}                     # all, or cosmo (cosmological + A_planck; others fixed)
DIR=polish; [ "$SUBSET" = all ] || DIR=polish_$SUBSET
LOG10M=${LOG10M:-}                        # optional: another mass, from this run's points
MASSARG=; [ -n "$LOG10M" ] && { MASSARG="--log10m $LOG10M"; DIR=${DIR}_m$LOG10M; }
echo "start $(date)  host $(hostname)  job ${SLURM_JOB_ID:-?}  run $RUN  subset $SUBSET  restarts '$RESTARTS'  maxfev $MAXFEV"

source "$WORK/software/helios_env.sh"
conda activate "$WORK/envs/accDM"
[ -f "$RUN/validation/points.txt" ] || python $P/validate.py prepare "$RUN" || exit 1
N=$(grep -vc '^#' "$RUN/validation/points.txt")

source "$WORK/MontePython/planck/code/plc_3.0/plc-3.01/bin/clik_profile.sh"
export PYTHONPATH=$PYTHONPATH:$WORK/MontePython:$WORK/MontePython/montepython
export PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=$OMP
cd $WORK/MontePython || exit 1      # MontePython needs default.conf from here
mkdir -p "$RUN/$DIR"

{ seq 0 $((N - 1)) | sed 's/$/ 0/'; for i in $RESTARTS; do echo "$i 1"; done; } | \
    xargs -P $((N + $(echo $RESTARTS | wc -w))) -L 1 sh -c \
    'if [ "$1" = 1 ]; then extra="--perturb 1.0 --seed 7"; tag=_s7; else extra=""; tag=; fi
     python -u '"$P"'/polish_class.py minimise "'"$RUN"'" $0 --maxfev '"$MAXFEV"' --subset '"$SUBSET"' '"$MASSARG"' $extra \
         > "'"$RUN"'/'"$DIR"'/stdout_$0$tag.txt" 2>&1'

[ -n "$LOG10M" ] && { echo "end $(date) (other mass: no compare)"; exit 0; }
python $P/polish_class.py compare "$RUN" --dir $DIR
echo "end $(date)"
