#!/bin/bash
# Real-likelihood check of notebook 25 (kappa >= 4 at the limit), on kruk:
#   DRY_RUN=1 ./kappa_check.sh      set up $RUN, list the chunks, print the qsub line
#   ./kappa_check.sh                the same, then submit
# RUN gets class.param (the 4-param CLASS scan's log.param, unchanged), points.txt and labels.txt
# (kappa_check.py). Finished chunks are skipped, so resubmitting redoes only what is missing.
# env: CHUNK (points per array task, default 7: one mass each)
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
RUN=$HOME/Workplace/reweight/kappa_check_at0.133
SCAN=$HOME/Workplace/MontePython/chains/accDM/var_all/class/ft_m_k_at_m3_cut
ECV=$HOME/Workplace/class_accDM_refactor/notebooks_test/cluster_scripts/emulator_chi2_validation.py
PY=/opt/anaconda3/bin/python
CHUNK=${CHUNK:-7}

mkdir -p "$RUN/logs"
cp "$SCAN/log.param" "$RUN/class.param"
$PY "$HERE/kappa_check.py" "$RUN"
$PY "$ECV" evaluate --param "$RUN/class.param" --points "$RUN/points.txt" \
    --results-dir "$RUN/chi2_class" --chunk-size "$CHUNK" --list
NPTS=$(grep -vc '^#' "$RUN/points.txt")
NCHUNK=$(( (NPTS + CHUNK - 1) / CHUNK ))
CMD=(qsub -N kappa_check -t 0-$((NCHUNK - 1)) -o "$RUN/logs/" -v RUN="$RUN",CHUNK="$CHUNK" "$HERE/kappa_check.pbs")
if [ -n "$DRY_RUN" ]; then
    echo "DRY_RUN: ${CMD[*]}"
else
    echo "$("${CMD[@]}")"
fi
