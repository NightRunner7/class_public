# Warm-up: `background.c` (v3.3.0, 0ceb7a9a)

Reviewed on v3.3.0; re-tested on master in phase 8, see `12_background_followup.md` (B9–B14 numbered there; growth factor raised to 5). Master (v3.4.1) only adds two output columns (Ω_r(z), Ω_m(z)), so every finding below is still present on master. All are also present in the accDM fork.

## Bugs

| # | Finding | How found | Evidence | Affects accDM |
|---|---|---|---|---|
| B1 | idr missing −(4/3)ρ_idr in `dp_dloga` → `p_tot_prime` wrong | tested | N_idr=1: −11.8% at all z | no (no idr) |
| B2 | dr missing decay source Γρ_dcdm/(3H) in `dp_dloga` | tested | Γ=2000: +16% z=100, +71% z=10 | no (no dcdm) |
| B3 | EDE fluid can never run (`integral_fld` → class_stop; `background_checks` always calls it); dw/da also sets d²Ω/da² = 0 | tested | "EDE implementation not finished" | no |
| B4 | scf IC check tests `isfinite(phi)` twice, never phi'; message prints phi twice | read | l.2287 | no |
| B5 | `background_ncdm_M_from_Omega`: `iter>=maxiter` flags convergence on last iteration as failure; momenta calls unchecked | read | l.1721 | possibly (ncdm) |
| B6 | N_eff printout says "non-relativistic at early times" (should be relativistic) | tested | verbose output | cosmetic |
| B7 | `background_functions` ignores `short_info` and writes up to `bg_size_normal` | read | no current caller passes short_info | latent |
| B8 | `background_find_equality`: if bracket < tol_tau_eq, `pvecback` read uninitialised; no equality → silent endpoint | read | l.2380 | latent |

**accDM analogue of B1/B2:** daughter births missing from `dp_dloga` (born-weighted bins). Up to −195% at m ≤ 1e12 GeV. Only PPF and N-body gauge read `p_tot_prime`, so production runs are unaffected; left unfixed by choice (2026-10-10).

**Severity (1–10):** B1 4, B2 4, B3 4, B4 2, B5 2, B6 1, B7 3, B8 3; accDM birth term 4. (B1, B2 and the birth term lowered from 6 after phase 1 session 3 showed `p_tot_prime` does not reach C_ℓ or P(k) at all — only N-body-gauge transfers and h″-based TCA schemes.) Physics/numerics below: growth factor without dcdm 4, D initial condition 2, r_s curvature factor 2, varconst spline overshoot 2 (lowered from 3 in phase 2, TH-6), DR initial condition 1.

## Physics / numerics

- Growth factor D: ρ_M omits dcdm (which Ω_nfsm includes); IC D' = 2aH excites the ln a mode of the subhorizon equation, so f(z) at high z is meaningless.
- r_s carries a √(1−K r_s²) factor (marked "TBC"): conformal distance turned into sin_K coordinate. ~1e-6 effect; NaN if K r_s² > 1.
- `varconst_instant` step is cubic-splined in the table; thermodynamics reads the interpolated value (`thermodynamics.c:2607`) → overshoot near transition (not measured).
- DR IC uses Ω_rad without ncdm relativistic part although `rho_rad` includes it (negligible).

## Design / performance

- `background_at_tau` goes τ → z → log a through two splines; τ→z always bisects, defeating `inter_closeby`.
- 40,000-row table uniform in log a (~25 MB with second derivatives); runtime negligible (~20 ms).
- Model-specific code hard-coded in core routines (scf potential, mixing-matrix example under `if (_FALSE_)`, EDE stub); adding a species touches ~6 places.
- `background_free_input` frees `scf_parameters` only if Ω_scf ≠ 0 (leak on repeated classy runs); psd-file reader lacks size/monotonicity/zero checks; typos ("Bayrons").

## Tests

`check_ptot.py` (scratchpad, 2026-10-10): stored vs numerical p_tot_prime. ΛCDM baseline agreement 2–3e-6.
