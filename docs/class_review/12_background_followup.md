# Phase 8: background follow-up on master (v3.4.1, 814ce59)

The warm-up (`00_background.md`) reviewed v3.3.0. `git diff v3.3.0 HEAD -- source/background.c` shows only 6 added lines: the two output columns Ω_r(z) and Ω_m(z). Every warm-up line reference shifts by at most 3 lines, and the read-only findings are unchanged code.

Tests (`p18`), run with the master build:
- The stored p_tot_prime against a numerical derivative (ΛCDM, idr, dcdm → dr).
- The EDE fluid.
- The N_eff printout.
- Closure of the new Ω columns.
- D and f from CLASS against an independent RK4 solution of the same growth equation, with the full clustering matter. The solver reproduces CLASS's D and f to 1e-7 when given CLASS's ρ_M.
- The same growth comparison with the fork binary on two accDM models.

## Findings (warm-up IDs kept; severities re-checked)

| # | Sev. | Finding | Master evidence | accDM |
|---|---|---|---|---|
| B9 | **5** (was 4) | **The growth factor D and growth rate f leave decaying DM out of the clustering density.** `background_derivs` (l.2628–2634) sums ρ_M over b + cdm + idm only, but dcdm clusters like cdm. With a long-lived dcdm (Γ = 1e-8, the same background as ΛCDM to 1e-12), CLASS gives **f(0) = 0.151 instead of 0.525 (−71%)** and D(z = 1)/D₀ = 0.865 instead of 0.608. With Γ = 2000, f is −54% at z = 0 and −72% at z = 1. The consumers are the background file and classy's `scale_independent_growth_factor(_f)`. `effective_f_sigma8` and HMcode don't use it: HMcode fills `growtable` from D, but only commented-out code reads it. Massive ν are also left out of ρ_M. That looks deliberate (the small-scale cb limit): f is −1.4% for a 0.3 eV ν compared with counting ν as clustering. | tested | **yes, reaches the WL chains**. The fork's ρ_M also leaves out `rho_acc_cdm` and the daughter, and pyfowl's patched `set_cosmo` reads `gr.fac. f` for the RSD term (CLASS and emulator). Checked against f(k) = −(1+z)/2 · dlnP/dz from the fork's own linear P(k) (`p19`, z = 0.3 and 0.7). **m = 1e16 GeV:** the daughter clusters at k ≲ 0.05 h/Mpc (P_m/P_cb = 0.997), so `gr.fac. f` is low by **0.6% / 5% / 28%** at f̃ = 0.01 / 0.1 / 0.5. That's at k = 0.01–0.05 h/Mpc, and the bias falls to 0.4 / 3 / 20% at 0.2 h/Mpc. **m = 1e11 GeV:** the daughter is effectively hot (P_m/P_cb ≈ (1 − f_d)², flat in k), so `gr.fac. f` matches the P_cb growth to ≤ 0.3% at k = 0.01 and ≤ 4% at 0.05–0.2 h/Mpc, even at f̃ = 0.5. So the bias is roughly −0.55 f̃ for heavy masses and small for light ones: a systematic correlated with (m, f̃). The minimal ρ_M fix is to always include the parent, and include the daughter's non-relativistic part only when it clusters. That's mass-dependent, and still ~2% off for hot daughters at f̃ = 0.5. f from P_cb(k, z) at the relevant k avoids both problems. **The parent (`rho_acc_cdm`) is cold for every mass and should always be in ρ_M.** Perturbation output at k = 0.007/Mpc confirms it: before the transition (z = 10–30) the true f_cdm is 0.92–0.96. That matches the ODE with the parent (0.93–0.99), not CLASS (0.66–0.71). By z ≲ 1 the parent has converted (ρ_acc_cdm/ρ_cdm = 5e-4 at z = 3). The ODE with the parent is then above CLASS by only +0.04% / +0.15% / +1.9–2.8% at f̃ = 0.01 / 0.1 / 0.5. For m = 1e11 the true f at z = 0.3–1 sits at the no-parent value (0.4612 vs 0.4616 vs 0.4703 with the parent at z = 0.3). The daughter is born clustered (δ_d/δ_cdm ≈ 0.9 at z = 15) and free-streams away by z ≈ 3, so the true f falls faster than the ODE's memory allows. That's a ~2% residual at f̃ = 0.5 that no scale-independent ODE captures. For m = 1e16, parent + daughter in ρ_M matches P_cb to 0.1%. Side note: at m = 1e11, P_m/P_cb changes by ~1% per Δz = 0.01 with a k-dependent sign, so f from P_m is unusable there (physical daughter oscillation or truncation noise; not resolved). |
| B1 | 4 | idr is missing −(4/3)ρ_idr in `dp_dloga`, so p_tot_prime is wrong. | N_idr = 1: **−11.8% at every z** (unchanged) | no |
| B2 | 4 | dr is missing the decay source Γρ_dcdm/(3H) in `dp_dloga`. | Ω_dcdmdr = 0.25, Γ = 2000: +0.33% at z = 1000, **+63% at z = 100, +120% at z = 10**, +0.8% at z = 1 (ΛCDM baseline 2–3e-6) | no |
| B3 | 4 | The EDE fluid can never run. `background_checks` (l.1780) calls `background_w_fld`, which `class_stop`s in the `integral_fld` branch (l.741). | "EDE implementation not finished" | no |
| B7 | 3 | `background_functions` ignores `short_info` and writes up to `bg_size_normal`. | unchanged code | latent |
| B8 | 3 | `background_find_equality` reads `pvecback` uninitialised if the table bracket is already narrower than `tol_tau_eq`. Also, with no equality it silently returns an endpoint, and bisection assumes Ω_m/Ω_r is monotonic. | l.2378–2398, unchanged | latent |
| B4 | 2 | The scf IC check tests `isfinite(phi)` twice and never phi′; the message prints phi twice. | l.2287–2292 | no |
| B5 | 2 | `background_ncdm_M_from_Omega` reports a failure when Newton converges on the last allowed iteration (`iter >= maxiter` after `break`), and the return status of `background_ncdm_momenta` is not checked. | l.1697–1722 | possibly (ncdm) |
| B10 | 2 | Growth IC D′ = 2aH excites the ln a mode, so f at very high z is not meaningful. | l.2326–2327 | as master |
| B11 | 2 | r_s carries a √(1 − K r_s²) factor, marked "TBC" (l.2627): ~1e-6 effect, but NaN if K r_s² > 1. | read | no (flat) |
| B12 | 2 | `varconst_instant` is cubic-splined across its step, so thermodynamics reads an overshoot near the transition. | TH-6 | no |
| B13 | 2 | `background_free_input` frees `scf_parameters` only if Ω0_scf ≠ 0 (l.950), so classy leaks them on reuse. | read | no |
| B6 | 1 | The N_eff printout says "summed over all species that are **non**-relativistic at early times". | printed by every run on master | cosmetic |
| B14 | 1 | The DR IC uses Ω_rad without the relativistic ncdm part, which `rho_rad` includes. HMcode's `growtable` (D sampled at `ng` points) is filled but never used. | read | — |

## Verified correct (new in master)

- **Ω_r(z) and Ω_m(z) columns.**
  - They are aligned with their headers.
  - Ω_r + Ω_m + Ω_Λ + Ω_fld = ρ_tot/ρ_crit to ≤ 1e-12 for ΛCDM, a 0.3 eV ν, w₀w_a with Ω_k = 0.05, dcdm and idr.
  - Ω_r(z = 1e8) = 1, and Ω_m(0) equals the derived Ω0_m.
  - Massive ν are split as 3p into Ω_r and ρ − 3p into Ω_m. At z = 1e4 the ν contribute 0.1012 to Ω_r and 4.6e-4 to Ω_m; at z = 1 essentially all of their 0.0174 is in Ω_m.
  - The scf field is split the same way. The fluid is in neither column, even for w ≈ 0; this is a definition, documented only by the code.
- **N_eff** = N_ur + ΔN_eff(ncdm) is right (3.044 for ΛCDM, 3.046 with one 0.3 eV ν). Only the wording is wrong (B6).

## accDM

The fork's `background.c` has every finding above. B9 is the one that reaches production: pyfowl's `set_cosmo` takes the RSD growth rate from `gr.fac. f`, and the emulator reproduces the same column. For heavy daughters `gr.fac. f` is low by about 0.55 f̃ (0.6% at f̃ = 0.01, 28% at f̃ = 0.5). For m ~ 1e11 GeV it's close to the cb growth. How much this moves the maglim χ² depends on the size of the RSD term in pyfowl's angular clustering; that has to be measured on kruk. The p_tot_prime birth term (00) stays unfixed by choice.
