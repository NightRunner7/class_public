# ACT DR6 lensing for accDM

`act_dr6_lenslike_accdm/` is a MontePython likelihood for ACT DR6 + Planck PR4 CMB lensing
(`actplanck_baseline`, with ACT's likelihood corrections). It is written for the linear accDM chains
and the CONNECT emulators.

## Non-linear lensing

accDM runs are linear, and halofit and HMcode cannot be used for accDM:
- CLASS halofit puts the daughters into its neutrino fraction (`external/Halofit/halofit.c:90`). At
  the Planck+BAO limits that fraction is 0.06 at 10¹⁵ GeV and 0.60 at 10¹⁶·³, and it adds a spurious
  10–60% boost.
- HMcode does not converge at m ≥ 10¹⁵·³.

The likelihood therefore uses

    C_L^κκ = C_L^κκ,lin(accDM) × [1 + alpha_nl (B_L − 1)]

where B_L is the ΛCDM non-linear boost at the Planck 2018 best fit (`make_nl_template.py`, HMcode;
halofit is the second column). B_L is 1.015 at L = 200, 1.037 at L = 339 and 1.126 at L = 763.

The template gets accDM's own non-linear response wrong only at second order,
c (B_L − 1)(R_L − 1), where R is the linear accDM/ΛCDM ratio. HMcode, where it converges, puts c at
1.3–3.5. That makes the error at most about 0.7% of C_L at the current limits, about 0.4σ of the
ACT+Planck amplitude. Its sign makes the f̃ upper limits conservative. The formalism is in
Nishimichi, Bernardeau & Taruya 2017 (arXiv:1708.08946); the decaying-DM analogue is
Hubert et al. 2021 (arXiv:2104.07675).

| set-up | lmax_cut | alpha_nl | bins (ACT + Planck) |
|---|---|---|---|
| baseline | 339 | fixed to 1 | 6 + 7 |
| robustness | 763 | free, flat on [0, 2] | 10 + 9 |

At m ≤ 14, about 90% of the lensing information on f̃ lies below L = 339. At m ≥ 15, half or more
lies above it, which is where the baseline gives up constraining power that rests on non-linear
scales.

## Emulator input

The `_wl` emulators give TT, TE, EE and φφ up to ℓ = 2500, and no BB. ACT's normalisation and N1
corrections need spectra to 3000:
- CONNECT's `lensed_cl` spline-extrapolates above 2500, and that is off by Δχ² ~ 50. The stock
  `act_dr6_lenslike` wrapper's `lensed_cl(4000)` is therefore unusable with the emulators.
- `extend()` instead continues C^φφ as a power law, and TT/EE as the fiducial × exp(quadratic in ℓ)
  fitted on 1500–2500. TE becomes fiducial × √(r_TT r_EE). The constant BB placeholder is replaced by
  the fiducial BB.
- Against CLASS to 3000, the continuation is off by Δχ² +0.04 (ΛCDM) to +0.16 (accDM at the limits)
  for lmax_cut 339, and +0.10 to +0.26 for 763. That is ≤ 0.12 relative to ΛCDM, inside the
  emulator's own χ² scatter (0.35–0.85).
- Dropping the corrections instead (`lens_only`, CMB-marginalised covariance) needs no CMB spectra.
  But it moves Δχ²(accDM − ΛCDM) by about 0.6 and widens σ(A_lens) from 1.9% to 2.2%. ACT also
  advise against it when the primary CMB is in the fit.
- For CLASS runs with `l_max_scalars` ≥ 3000, set `lmax_theory = 2999`; the likelihood is then exact.

`check_act_likelihood.py ACT_DATA_DIR` reproduces these numbers. It checks the precomputed
corrections against `act_dr6_lenslike.generic_lnlike` (equal to 2e-15). One call takes about 0.2 ms.

## Set-up on kruk

- Package: `act_dr6_lenslike` 1.2.1 in the `accDM` and `Connect_accDM` envs (`pip install --no-deps`).
  Loading it takes about 30 s and peaks at 1.7 GB RSS before the large matrices are dropped, so
  give chains `JOB_MEM=6gb`.
- Data: `~/Workplace/MontePython/data/act_dr6_lenslike/v1.2` (2.7 GB, from LAMBDA).
- Likelihood: `~/Workplace/MontePython/montepython/likelihoods/act_dr6_lenslike_accdm/`, copied from
  here with `rsync -av --exclude __pycache__ act_dr6_lenslike_accdm kruk:Workplace/MontePython/montepython/likelihoods/`.
- Chain folders: `make_act_chain_folders.py` turns the Planck+BAO folders into ACT ones. It swaps
  `Planck_lensing` for `act_dr6_lenslike_accdm`, because PR4 lensing is already inside
  `actplanck_baseline`, and adds alpha_nl and lmax_cut:

```
cd ~/Workplace/MontePython/chains/accDM/fixed_masses/connect
/opt/anaconda3/bin/python ~/Workplace/jobs/act_lensing/make_act_chain_folders.py wl_control wl_control_act baseline
/opt/anaconda3/bin/python ~/Workplace/jobs/act_lensing/make_act_chain_folders.py wl_control wl_control_act_full robustness
cd ~/Workplace/jobs
MAIN_FOLDER=fixed_masses/connect/wl_control_act BESTFITS_FOLDER=fixed_masses/connect/wl_control_act_inputs \
    JOB_MEM=6gb DRY_RUN=1 ./connect_fixed_masses.sh 11 12 13 14 15 15.301 16 16.301
```

`connect/wl_control_act_inputs/` holds `<mass>.covmat` and `<mass>.bestfit` for every mass:
- Where `wl_control/<mass>/` has them, they are symlinks to those files.
- For 11, 15, 16, 17, 17.301, 17.699 and 18, the covmats were made from the `wl_control` chains
  (30% burn-in, weighted). They are in physical units: chain values × the parameter's scale, as
  MontePython writes them.

End-to-end test (2026-10-20, `~/Workplace/reweight/act_test{,_full}/15.301`): 20 posterior draws of
the 15.301 Planck+BAO chain through `reweight.pbs`. The ACT χ² from CONNECT minus the ACT χ² from
CLASS (to ℓ = 3000, `lmax_theory` 2999) has mean +0.03 and scatter 0.10, max 0.30 (L ≤ 339). For
L ≤ 763 it is −0.02 ± 0.10, max 0.24. Neither correlates with f̃. The total χ² scatter of the
emulator is 0.55.
