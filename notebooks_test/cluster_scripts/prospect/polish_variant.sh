#!/bin/bash
# A CLASS-only variant of a finished profile run, for polish.pbs: same PROSPECT points, chain covmat
# and emulator tables, but a changed validation/class.param. Lives in ~/Workplace/prospect/tests/
# so validate.py summary/collect (which glob prospect/m*_<family>) never pick it up.
#   polish_variant.sh RUN VARIANT [--submit]
#     nobao      drop bao_desi_all from data.experiments
#     mnu<M>     m_ncdm__1 fixed at M eV instead of 0.06 (one massive state; N_ur unchanged)
# Prints the class.param diff and the qsub line; submits only with --submit.
# The variant's m*.param is the original (emulator) one: only its name is used, for the mass.
set -euo pipefail
P=$HOME/Workplace/prospect
RUN=$(readlink -f "$1"); VARIANT=$2; SUBMIT=${3:-}
NAME=$(basename "$RUN")_$VARIANT
DEST=$P/tests/$NAME
[ -e "$DEST" ] && { echo "$DEST exists; remove it first"; exit 1; }
[ -f "$RUN/validation/points.txt" ] || { echo "$RUN: no validation/points.txt"; exit 1; }

case $VARIANT in
    nobao) EDIT="/^data.experiments/ { s/, *'bao_desi_all'//; s/'bao_desi_all', *// }" ;;
    mnu*)  M=${VARIANT#mnu}
           EDIT="s/^\(data.parameters\['m_ncdm__1'\] *= *\[\) *0\.06, *0\.06, *0\.06,/\1 $M,  $M, $M,/" ;;
    *)     echo "unknown variant $VARIANT"; exit 1 ;;
esac

mkdir -p "$DEST/validation"
cp "$RUN"/m*.param "$RUN"/m*.yaml "$DEST"/
ln -s "$RUN/output" "$DEST/output"
cp "$RUN/validation/points.txt" "$DEST/validation/"
ln -s "$RUN/validation/chi2_connect" "$RUN/validation/chi2_class" "$DEST/validation/"
sed -e "$EDIT" "$RUN/validation/class.param" > "$DEST/validation/class.param"
echo "variant $VARIANT of $RUN ($(date -u))" > "$DEST/VARIANT.txt"

CHANGED=$(diff "$RUN/validation/class.param" "$DEST/validation/class.param" | grep -c '^>' || true)
diff "$RUN/validation/class.param" "$DEST/validation/class.param" || true
[ "$CHANGED" = 1 ] || { echo "expected exactly one changed line, got $CHANGED"; rm -r "$DEST"; exit 1; }

CMD=(qsub -N "polish_$NAME" -v "RUN=$DEST,RESTARTS=0 6 11,MAXFEV=400" "$P/polish.pbs")
echo "${CMD[*]}"
[ "$SUBMIT" = --submit ] && "${CMD[@]}" || echo "(not submitted)"
