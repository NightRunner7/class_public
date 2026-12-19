#!/bin/bash
# CLASS importance reweighting of the fixed-mass CONNECT chains: does the emulator's chi^2 error
# move the Bayesian f_tilde limits? One run per mass in $HOME/Workplace/reweight/<FAMILY>/<MASS>:
#   connect.param  the chain's log.param
#   class.param    the same with CLASS in place of the CONNECT plugin (as validate.py prepare)
#   points.txt     N posterior draws after 30% burn-in (emulator_chi2_validation.py extract)
# then a reweight.pbs array evaluates chi^2 at the draws with both. The weights and limits are
# computed on the laptop (project_monopoles/src/class_reweight.py).
#
#   ./submit.sh FAMILY MASS [MASS ...]        e.g. ./submit.sh wl_control 13 15.699 16 16.301 16.699
# env: N (points, default 3000), CHUNK (points per array task, default 25), SEED (default 20261013)
# A run whose points.txt exists keeps it; finished chunks are skipped, so resubmitting redoes
# only what is missing.
set -e
FAMILY=${1:?usage: submit.sh FAMILY MASS [MASS ...]}; shift
N=${N:-3000}; CHUNK=${CHUNK:-25}; SEED=${SEED:-20261013}
HERE=$(cd "$(dirname "$0")" && pwd)
CHAINS=$HOME/Workplace/MontePython/chains/accDM/fixed_masses/connect/$FAMILY
ECV=$HOME/Workplace/class_accDM_refactor/notebooks_test/cluster_scripts/emulator_chi2_validation.py
CLASS_PATH=$HOME/Workplace/class_accDM_refactor
PY=/opt/anaconda3/bin/python

for MASS in "$@"; do
    RUN=$HOME/Workplace/reweight/$FAMILY/$MASS
    mkdir -p "$RUN/logs"
    cp "$CHAINS/$MASS/log.param" "$RUN/connect.param"
    $PY - "$RUN/connect.param" "$RUN/class.param" "$CLASS_PATH" <<'EOF'
import re, sys
src, dst, class_path = sys.argv[1:]
lines = []
for line in open(src).read().splitlines():
    if line.startswith("data.cosmo_arguments['connect_model']"):
        continue
    if line.startswith("data.path['cosmo']"):
        line = "data.path['cosmo']\t= '{}'".format(class_path)
    if line.startswith('data.cosmo_arguments.update('):
        line = re.sub(r",\s*'connect_model':\s*'[^']*'", '', line)
    lines.append(line)
text = '\n'.join(lines) + '\n'
if 'connect_model' in text:
    raise SystemExit('{}: could not remove connect_model'.format(src))
open(dst, 'w').write(text)
EOF
    [ -f "$RUN/points.txt" ] || $PY "$ECV" extract --chain-dir "$CHAINS/$MASS" \
        --points "$RUN/points.txt" --number-of-points "$N" --seed "$SEED" > "$RUN/extract.log"
    NPTS=$(grep -vc '^#' "$RUN/points.txt")
    NCHUNK=$(( (NPTS + CHUNK - 1) / CHUNK ))
    JOB=$(qsub -N rw_${FAMILY}_$MASS -t 0-$((NCHUNK - 1)) -o "$RUN/logs/" \
          -v RUN="$RUN",CHUNK="$CHUNK" "$HERE/reweight.pbs")
    echo "$FAMILY $MASS: $NPTS points, $NCHUNK chunks -> $JOB"
done
