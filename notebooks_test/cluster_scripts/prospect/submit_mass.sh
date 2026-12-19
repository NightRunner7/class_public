#!/bin/bash
# Set up, profile and CLASS-correct f_tilde at fixed accDM masses (CONNECT emulators).
#   ./submit_mass.sh 11 12 13 14 15.301 15.699
#   MODEL_SUFFIX=_g ./submit_mass.sh 16 16.301                       # Planck+BAO on the _g models
#   FAMILY=planck_bao_des GRID_CHAINS=wl RUN_MIN=600 WALLTIME=11:00:00 VALIDATE=0 ./submit_mass.sh 16
# Per mass: setup_mass.py -> prof.pbs (PROSPECT, RUN_MIN minutes on 37 cores) -> validate.pbs
# (CLASS correction, starts when the profile job ends; VALIDATE=0 skips it). Results:
# m<M>_<family>/validation/limits.txt; overview: /opt/anaconda3/bin/python validate.py summary
P=$HOME/Workplace/prospect
FAMILY=${FAMILY:-planck_bao}
RUN_MIN=${RUN_MIN:-40}
WALLTIME=${WALLTIME:-00:50:00}
VALIDATE=${VALIDATE:-1}
cd "$P" || exit 1
for mass in "$@"; do
    run=$P/m${mass}_${FAMILY}
    if [ -d "$run/output/m$mass" ]; then
        echo "skip $mass: $run/output/m$mass exists"
        continue
    fi
    /opt/anaconda3/bin/python setup_mass.py --family "$FAMILY" --model-suffix "${MODEL_SUFFIX:-}" \
        ${GRID_CHAINS:+--grid-chains "$GRID_CHAINS"} "$mass" || exit 1
    np=$(/opt/anaconda3/bin/python -c "import yaml; p = yaml.safe_load(open('$run/m$mass.yaml'))['profile']; print(len(p['values']) * p['repetitions'] + 1)")
    prof=$(qsub -N "prof_m${mass}" -o "$run/prof.log" -l "walltime=$WALLTIME,nodes=1:ppn=$np" \
        -v "RUN=$run,RUN_MIN=$RUN_MIN,NP=$np" prof.pbs) || exit 1
    if [ "$VALIDATE" = 1 ]; then
        val=$(qsub -N "val_m${mass}" -o "$run/validate.log" -W "depend=afterany:${prof}" -v "RUN=$run" validate.pbs) || exit 1
        echo "$mass ($FAMILY): profile ${prof%%.*}, validation ${val%%.*}"
    else
        echo "$mass ($FAMILY): profile ${prof%%.*} (no validation)"
    fi
done
