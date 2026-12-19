#!/bin/bash
# Helios (Slurm) counterpart of submit_mass.sh: set up, profile, CLASS-correct and CLASS-polish f_tilde
# at fixed accDM masses (CONNECT emulators). Run from $WORK/prospect on the login node, no conda env needed.
#   CONNECT_DIR=connect_k10.0a0.1 ./submit_mass_helios.sh 11 13 15 17                      # P+D
#   CONNECT_DIR=connect_k10.0a0.1 FAMILY=planck_bao_des ./submit_mass_helios.sh 11 13 15 17   # P+D+W
#   DRY_RUN=1 ...                    set up the run folders, print the sbatch lines, submit nothing
# Per mass: setup_mass.py -> prof.sbatch (PROSPECT, RUN_MIN minutes on NP cores) -> validate.sbatch
# (CLASS at the profile best fits) -> polish.sbatch (CLASS minimisation per point + restarts), each
# starting when the previous ends (afterany). POLISH=0 stops after validate.
# CONNECT_DIR: chains in MontePython/chains/accDM/fixed_masses/<CONNECT_DIR>/{wl_control,wl,wl_inputs}/<M>;
# run folders $WORK/prospect/<CONNECT_DIR>/m<M>_<family>/ (empty CONNECT_DIR: fixed_masses/connect, as on kruk).
# Family defaults (from the kruk runs): planck_bao 12 values x 3 reps (37 ranks), RUN_MIN 40, polish of all
# parameters, restarts at points 0 5 10; planck_bao_des 8 x 2 (17 ranks), RUN_MIN 1200, grid from the wl
# chains, polish of cosmology + A_planck (SUBSET=cosmo), restarts at 0 3 7. Billing is per core and memory
# above 2 GB/core counts as extra cores, so --mem is 2G x cores.
set -euo pipefail
export ACCDM_ROOT=$WORK
P=$WORK/prospect
PY=$WORK/envs/accDM/bin/python
FAMILY=${FAMILY:-planck_bao}
CONNECT_DIR=${CONNECT_DIR:-}
PARTITION=${PARTITION:-plgrid}
DRY_RUN=${DRY_RUN:-0}
POLISH=${POLISH:-1}
case $FAMILY in
    planck_bao)     d_run_min=40;   d_prof_wall=00:50:00; d_subset=all;   d_restarts="0 5 10"; d_pol_wall=12:00:00; d_grid= ;;
    planck_bao_des) d_run_min=1200; d_prof_wall=21:00:00; d_subset=cosmo; d_restarts="0 3 7";  d_pol_wall=24:00:00; d_grid=wl ;;
    *) echo "family $FAMILY: use setup_mass.py and the sbatch scripts by hand"; exit 1 ;;
esac
RUN_MIN=${RUN_MIN:-$d_run_min}
PROF_WALL=${PROF_WALL:-$d_prof_wall}
VAL_WALL=${VAL_WALL:-02:00:00}
POL_WALL=${POL_WALL:-$d_pol_wall}
SUBSET=${SUBSET:-$d_subset}
RESTARTS=${RESTARTS:-$d_restarts}
MAXFEV=${MAXFEV:-400}
OMP=${OMP:-2}
GRID_CHAINS=${GRID_CHAINS:-$d_grid}
[ $# -gt 0 ] || { echo "usage: [CONNECT_DIR=...] [FAMILY=...] $0 <mass> [mass ...]"; exit 1; }
cd "$P"
tag=${CONNECT_DIR#connect_}; tag=${tag:+_$tag}
for mass in "$@"; do
    run=$P/${CONNECT_DIR:+$CONNECT_DIR/}m${mass}_${FAMILY}
    name=m${mass}${tag}_${FAMILY}
    if [ -d "$run/output/m$mass" ]; then
        echo "skip $mass: $run/output/m$mass exists"
        continue
    fi
    if squeue --me --noheader --format %j | grep -qx "prof_$name\|val_$name\|pol_$name"; then
        echo "skip $mass: a prof_/val_/pol_ job named $name is queued or running"
        continue
    fi
    $PY setup_mass.py --family "$FAMILY" ${CONNECT_DIR:+--connect-dir "$CONNECT_DIR"} \
        ${GRID_CHAINS:+--grid-chains "$GRID_CHAINS"} "$mass"
    read -r np nvalues < <($PY -c "import yaml; p = yaml.safe_load(open('$run/m$mass.yaml'))['profile']; print(len(p['values']) * p['repetitions'] + 1, len(p['values']))")
    nrest=$(echo $RESTARTS | wc -w)
    val_cores=$((2 * nvalues))
    pol_cores=$((OMP * (nvalues + nrest)))
    prof_cmd=(sbatch --parsable -J "prof_$name" -p "$PARTITION" -o "$run/prof.log" -c "$np" --mem "$((2 * np))G"
              -t "$PROF_WALL" --export "ALL,RUN=$run,RUN_MIN=$RUN_MIN,NP=$np" "$P/prof.sbatch")
    val_cmd=(sbatch --parsable -J "val_$name" -p "$PARTITION" -o "$run/validate.log" -c "$val_cores"
             --mem "$((2 * val_cores))G" -t "$VAL_WALL" --export "ALL,RUN=$run" "$P/validate.sbatch")
    pol_cmd=(sbatch --parsable -J "pol_$name" -p "$PARTITION" -o "$run/polish.log" -c "$pol_cores"
             --mem "$((2 * pol_cores))G" -t "$POL_WALL"
             --export "ALL,RUN=$run,SUBSET=$SUBSET,RESTARTS=$RESTARTS,MAXFEV=$MAXFEV,OMP=$OMP" "$P/polish.sbatch")
    if [ "$DRY_RUN" = 1 ]; then
        echo "would: ${prof_cmd[*]}"
        echo "would: ${val_cmd[*]:0:2} -d afterany:<prof> ${val_cmd[*]:2}"
        [ "$POLISH" = 1 ] && echo "would: ${pol_cmd[*]:0:2} -d afterany:<val> ${pol_cmd[*]:2}"
        continue
    fi
    prof=$("${prof_cmd[@]}"); prof=${prof%%;*}
    val=$("${val_cmd[@]:0:2}" -d "afterany:$prof" "${val_cmd[@]:2}"); val=${val%%;*}
    pol=-
    if [ "$POLISH" = 1 ]; then
        pol=$("${pol_cmd[@]:0:2}" -d "afterany:$val" "${pol_cmd[@]:2}"); pol=${pol%%;*}
    fi
    echo "$mass ($FAMILY${CONNECT_DIR:+, $CONNECT_DIR}): prof $prof ($np cores), val $val, polish $pol"
done
