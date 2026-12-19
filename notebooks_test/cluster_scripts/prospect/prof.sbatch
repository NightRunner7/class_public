#!/bin/bash
#SBATCH --job-name=prof
#SBATCH --account=plgnewphyscmb-cpu
#SBATCH --partition=plgrid
#SBATCH --nodes=1
#SBATCH --ntasks=1
# Helios (Slurm) port of prof.pbs: PROSPECT f_tilde profile for one run folder made by setup_mass.py.
# submit_mass_helios.sh sets -c NP, --mem, --time and passes RUN, RUN_MIN, NP:
#   sbatch -J prof_m11 -c 37 --mem 74G -t 00:50:00 -o $RUN/prof.log --export=ALL,RUN=$RUN,RUN_MIN=40,NP=37 prof.sbatch
# NP = values x repetitions + 1 ranks on one node; MPICH from the Connect_accDM env with
# HYDRA_LAUNCHER=fork (srun/scontrol do not run on the compute nodes). PROSPECT never stops on its own
# (max_iterations only sets the cooling rate), so it is stopped after RUN_MIN minutes and the profile
# is then written by analyse_profile.py.
: "${RUN:?set via --export=ALL,RUN=<run folder>}"
export ACCDM_ROOT=$WORK
P=$WORK/prospect
cd "$RUN" || exit 1
# helios_env.sh only: OpenMPI/CFITSIO modules break clik (OpenSSL clash)
source "$WORK/software/helios_env.sh"
conda activate "$WORK/envs/Connect_accDM"
source "$WORK/MontePython/planck/code/plc_3.0/plc-3.01/bin/clik_profile.sh"
export OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONUNBUFFERED=1 HYDRA_LAUNCHER=fork
YAML=${YAML:-$(ls m*.yaml | head -n 1)}
OUT=$(sed -n 's/^ *dir: *"\(.*\)"/\1/p' "$YAML")
NP=${NP:-$(python -c "import yaml; p = yaml.safe_load(open('$YAML'))['profile']; print(len(p['values']) * p['repetitions'] + 1)")}
RUN_MIN=${RUN_MIN:-40}
echo "start $(date)  host $(hostname)  job ${SLURM_JOB_ID:-?}  run $RUN  yaml $YAML  out $OUT  np $NP  ${RUN_MIN} min"
echo "mpirun is $(command -v mpirun); prospect is $(command -v prospect)"
LIVE="$RUN/prospect_$(basename "$OUT").log"
echo "live log: $LIVE"
timeout --signal=TERM --kill-after=60 "${RUN_MIN}m" mpirun -n "$NP" prospect "$YAML" > "$LIVE" 2>&1
echo "prospect stopped (exit $?) $(date)"
python "$P/analyse_profile.py" "$OUT"
echo "end $(date)"
