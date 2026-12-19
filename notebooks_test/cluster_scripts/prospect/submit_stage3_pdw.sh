# usage: submit_stage3_pdw.sh <mass> [log10 a_t ...]   (run in ~/Workplace/prospect on kruk)
# P+D+W fixed-a_t profiles (family var_a_t_pdw, docs/specs/2026-11-18-a-t-profile-likelihood-plan.md):
# prof (17 ranks, RUN_MIN 1200, 21 h) -> validate (2 h) -> polish of cosmology + A_planck
# (SUBSET=cosmo, restarts at points 0 3 7, MAXFEV 400, into polish_cosmo/), chained with afterany.
# Polish walltime: the P+D value in walltimes_stage3.txt (mass a_t walltime) x 1.5, rounded up to hours.
# Without a_t arguments: every a_t of that mass in walltimes_stage3.txt.
cd ~/Workplace/prospect || exit 1
M=$1; shift
want=" $* "
grep "^$M " walltimes_stage3.txt | while read m c wt; do
  [ $# -gt 0 ] && [ "${want#* $c }" = "$want" ] && continue
  run=$HOME/Workplace/prospect/m${m}_at${c}_var_a_t_pdw
  [ -d $run ] || { echo "missing $run"; continue; }
  [ -d $run/output ] && { echo "skip $run: output/ exists"; continue; }
  h=${wt%%:*}; h=$(( (10#$h * 3 + 1) / 2 )); pwt=$(printf '%02d:00:00' $h)
  prof=$(qsub -N prof_m${m}_at${c}_w -o $run/prof.log -l walltime=21:00:00,nodes=1:ppn=17 \
         -v RUN=$run,RUN_MIN=1200,NP=17 prof.pbs) || exit 1
  val=$(qsub -N val_m${m}_at${c}_w -o $run/validate.log -l walltime=02:00:00 -W depend=afterany:$prof \
        -v RUN=$run validate.pbs)
  pol=$(qsub -N pol_m${m}_at${c}_w -o $run/polish.log -l walltime=$pwt -W depend=afterany:$val \
        -v "RUN=$run,SUBSET=cosmo,RESTARTS=0 3 7,MAXFEV=400" polish.pbs)
  echo "$m $c prof ${prof%%.*} val ${val%%.*} pol ${pol%%.*} wt $pwt"
done
