#!/bin/bash
# Emulator chi^2 validation under the FULL Planck 2018 plik TTTEEE likelihood. Reuses the
# plik-lite reweighting draws: for each mass, copies $HOME/Workplace/reweight/wl_control/<MASS>
# (connect.param, points.txt) to $HOME/Workplace/reweight/wl_control_fullplik/<MASS>, with
# Planck_highl_TTTEEE_lite replaced by Planck_highl_TTTEEE, and runs reweight.pbs on it.
#
# The foreground nuisance block is FIXED at the Planck 2018 starting values (sigma = 0), so the
# varying list -- and therefore points.txt -- stays the lite one (A_planck still varies). Both
# sides use the same nuisance values, so Delta chi^2 = chi2_emu - chi2_CLASS is a pure emulator
# error. With nothing marginalised it is if anything stricter than the error in a full-plik chain.
# The points sit in the lite posterior, which matches the full-plik cosmological posterior closely.
#
#   ./fullplik.sh MASS [MASS ...]          e.g. ./fullplik.sh 11 12 13 14 15 15.301 15.699 16
# env: CHUNK (points per array task, default 25); TEST=1 only writes the run folders
set -e
CHUNK=${CHUNK:-25}
HERE=$(cd "$(dirname "$0")" && pwd)
CLASS_PATH=$HOME/Workplace/class_accDM_refactor
PY=/opt/anaconda3/bin/python

for MASS in "$@"; do
    LITE=$HOME/Workplace/reweight/wl_control/$MASS
    RUN=$HOME/Workplace/reweight/wl_control_fullplik/$MASS
    [ -f "$LITE/points.txt" ] || { echo "$MASS: no $LITE/points.txt"; exit 1; }
    mkdir -p "$RUN/logs"
    cp "$LITE/points.txt" "$RUN/points.txt"
    $PY - "$LITE/connect.param" "$RUN/connect.param" "$RUN/class.param" "$CLASS_PATH" <<'EOF'
import re, sys
src, connect_dst, class_dst, class_path = sys.argv[1:]

# Planck 2018 TTTEEE starting values (MontePython base2018TTTEEE / plik_recommended_priors),
# all fixed. calib_*T are written unscaled (scale 1) to avoid the 0.001 rescaling convention.
NUISANCE = [
    ('A_cib_217', 47.2), ('cib_index', -1.3), ('xi_sz_cib', 0.42), ('A_sz', 7.23),
    ('ps_A_100_100', 251.0), ('ps_A_143_143', 47.4), ('ps_A_143_217', 47.3),
    ('ps_A_217_217', 119.8), ('ksz_norm', 0.01),
    ('gal545_A_100', 8.86), ('gal545_A_143', 11.10), ('gal545_A_143_217', 19.8),
    ('gal545_A_217', 95.1),
    ('galf_EE_A_100', 0.055), ('galf_EE_A_100_143', 0.040), ('galf_EE_A_100_217', 0.094),
    ('galf_EE_A_143', 0.086), ('galf_EE_A_143_217', 0.21), ('galf_EE_A_217', 0.70),
    ('galf_EE_index', -2.4),
    ('galf_TE_A_100', 0.114), ('galf_TE_A_100_143', 0.134), ('galf_TE_A_100_217', 0.482),
    ('galf_TE_A_143', 0.224), ('galf_TE_A_143_217', 0.664), ('galf_TE_A_217', 2.08),
    ('galf_TE_index', -2.4),
    ('calib_100T', 0.99969), ('calib_217T', 0.99816),
    ('calib_100P', 1.021), ('calib_143P', 0.966), ('calib_217P', 1.040),
    ('A_cnoise_e2e_100_100_EE', 1), ('A_cnoise_e2e_143_143_EE', 1), ('A_cnoise_e2e_217_217_EE', 1),
    ('A_sbpx_100_100_TT', 1), ('A_sbpx_143_143_TT', 1), ('A_sbpx_143_217_TT', 1),
    ('A_sbpx_217_217_TT', 1), ('A_sbpx_100_100_EE', 1), ('A_sbpx_100_143_EE', 1),
    ('A_sbpx_100_217_EE', 1), ('A_sbpx_143_143_EE', 1), ('A_sbpx_143_217_EE', 1),
    ('A_sbpx_217_217_EE', 1), ('A_pol', 1),
]

lines, have_a_planck = [], False
for line in open(src).read().splitlines():
    if line.startswith('Planck_highl_TTTEEE_lite.') or line == '#-----Likelihood-Planck_highl_TTTEEE_lite-----':
        continue                                   # lite clik path and A_planck prior
    if line.startswith('data.experiments'):
        if "'Planck_highl_TTTEEE_lite'" not in line:
            raise SystemExit('{}: not a plik-lite run'.format(src))
        line = line.replace("'Planck_highl_TTTEEE_lite'", "'Planck_highl_TTTEEE'")
    lines.append(line)
    if line.startswith("data.parameters['A_planck']"):
        have_a_planck = True
        lines.append('# full plik foreground/calibration block, FIXED at Planck 2018 values')
        for name, value in NUISANCE:
            lines.append("data.parameters['{}'] = [{}, {}, {}, 0, 1, 'nuisance']".format(
                name, value, value, value))
if not have_a_planck:
    raise SystemExit('{}: no A_planck line to anchor the nuisance block'.format(src))
connect_text = '\n'.join(lines) + '\n'
open(connect_dst, 'w').write(connect_text)

# CLASS twin, as in submit.sh
class_lines = []
for line in connect_text.splitlines():
    if line.startswith("data.cosmo_arguments['connect_model']"):
        continue
    if line.startswith("data.path['cosmo']"):
        line = "data.path['cosmo']\t= '{}'".format(class_path)
    if line.startswith('data.cosmo_arguments.update('):
        line = re.sub(r",\s*'connect_model':\s*'[^']*'", '', line)
    class_lines.append(line)
class_text = '\n'.join(class_lines) + '\n'
if 'connect_model' in class_text:
    raise SystemExit('{}: could not remove connect_model'.format(src))
open(class_dst, 'w').write(class_text)
EOF
    NPTS=$(grep -vc '^#' "$RUN/points.txt")
    NCHUNK=$(( (NPTS + CHUNK - 1) / CHUNK ))
    if [ -n "$TEST" ]; then echo "$MASS: $NPTS points, $NCHUNK chunks (TEST, not submitted)"; continue; fi
    JOB=$(qsub -N rwfp_$MASS -t 0-$((NCHUNK - 1)) -o "$RUN/logs/" \
          -v RUN="$RUN",CHUNK="$CHUNK" "$HERE/reweight.pbs")
    echo "fullplik $MASS: $NPTS points, $NCHUNK chunks -> $JOB"
done
