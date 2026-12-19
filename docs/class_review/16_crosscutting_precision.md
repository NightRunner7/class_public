# Cross-cutting pass 4: precision convergence (master v3.4.1, 814ce59)

Default precision against CLASS's own reference files (`cl_ref.pre`, `pk_ref.pre`, and a corrected `pk_ref_fix.pre`, see PC-3). This is 12 models × 4 precision variants, run as one Torque job on kruk (plain `-O3` master build, `OMP_NUM_THREADS = 8`; `~/Workplace/class_review/conv/`).

Models (all with tCl,pCl,lCl,mPk, lensing, ℓ_max = 2508, P_k_max = 10 h/Mpc, z = 0, 1, 3):
- ΛCDM; 0.06 eV and 0.3 eV ν; Ω_k = ±0.05; w₀w_a = (−0.9, 0.1); N_ur = 3.6;
- tensors (r = 0.1); Halofit; HMcode (with 0.06 eV ν); Newtonian gauge;
- number counts (two Gaussian bins at z = 0.5, 1, all four contributions).

Metrics:
- C_ℓ: max |ΔC/C| for ℓ ∈ [2,29], [30,499], [500,2500]. TE is normalised by √(TT·EE). For TT/EE/TE there's also the full-sky cosmic-variance Δχ² = Σ_{ℓ≤2500} (2ℓ+1)/2 (ΔC/C)².
- P(k): max |ΔP/P| for k ∈ [1e-4,0.1], [0.1,1], [1,10] h/Mpc.

## Default precision vs reference

| Quantity | Default error (all models, typical / worst) | CV Δχ² |
|---|---|---|
| TT (unlensed / lensed) | 0.8–1.2e-3 / 1.5e-3 (Ω_k = +0.05, ℓ > 500) | 0.5–1.3 |
| EE | 1–2.3e-3 / 3.2e-3 (open, ℓ < 30) | 0.75–1.0 |
| TE (norm. √TT·EE) | 1–1.7e-3 / 2.3e-3 (open) | 1.0–1.6 |
| lensed BB | 0.5–1.2e-3 (ℓ 30–500); **2–2.5%** at ℓ > 500; 6–9e-3 at ℓ < 30 | — |
| φφ | ≤ 1.3e-3; 3.5–4.5e-3 at ℓ > 500 for Halofit and the 0.3 eV ν | — |
| P_lin(k), z = 0–3 | 1.2–1.7e-3; **4.7e-3** with the 0.3 eV ν; **3.9e-3** at k < 0.1 h/Mpc for Ω_k = +0.05 | — |
| P_NL (Halofit/HMcode) | 1–2.8e-3; 4.3e-3 for Halofit at z = 3 | — |
| number counts dens–dens | ≤ 5e-3 | — |
| galaxy lensing lens–lens | **2–3e-2 at ℓ 30–500, 0.2–0.3 at ℓ > 500** (TR-1; the reference itself uses `k_max_tau0_over_l_max = 3`, below the ≳ 12 TR-1 needs, so it isn't converged either) | — |

The default-vs-reference pattern is nearly identical across models (TT ≈ 1.2e-3 everywhere), so most of it is a common offset rather than model-dependent noise. A CV Δχ² ≈ 1 per spectrum is fine for Planck (noise-dominated above ℓ ~ 1500) but marginal for a cosmic-variance-limited experiment (CMB-S4, Simons Observatory). (TPhi/Ephi relative differences are meaningless because those spectra cross zero; they aren't shown.)

**Reference self-consistency:** `cl_ref` and `pk_ref_fix` agree on P(k) to ≤ 5e-10.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| PC-1 | **4** | **HMcode 2020 silently returns the linear spectrum from z ≈ 2.8, and its warning gives the wrong redshift.** With the defaults (`nonlinear_min_k_max` = 5/Mpc), P_NL = P_L for z ≥ 2.8, while z = 2.7 is still correctly boosted (1.21 at k = 0.5 h/Mpc). P_k_max = 10 h/Mpc doesn't help; P_k_max = 50 h/Mpc does (boost 1.19 at z = 2.8 … 1.13 at z = 3.5). The warning (only with `fourier_verbose > 0`) says corrections fail at z = 3.10 and higher. Missing boost: −16% at k = 0.5 h/Mpc (z = 2.8), −35% at k = 1 h/Mpc (z = 3). HMcode 2015 still works at z = 3 (1.53) and Halofit at z = 3.45 (FO-1). This extends FO-1 to a lower redshift for the default HMcode version. | tested | no (linear P(k)) |
| PC-2 | 3 | **The reference precision files can't run closed universes.** Both set `hyper_flat_approximation_nu = 1e6`, so TR-3's condition q_max < ν_flat·√K holds for every Ω_k < 0. Ω_k = −0.05 fails at `cl_ref`, `pk_ref` and `pk_ref_fix` with "index_start_spline outside of range" (after 5–8 min). There's no shipped reference for closed models. | tested | no (flat) |
| PC-3 | 3 | **`cl_ref.pre` fails with tensors.** `modes = s,t` aborts with "stepsize underflow at x = 74.25" in the rk evolver (cl_ref sets `evolver = 0` and `l_max_g_ten = 50`, `l_max_pol_g_ten = 25`, `l_max_ur_ten = 50`). `pk_ref_fix`, which leaves the tensor hierarchies at their defaults, runs. There's no shipped reference for BB from tensors. | tested | no (no tensors) |
| PC-4 | 1 | **The reference files contain obsolete parameter names, silently ignored:** `recfast_Nz0` (both), and `tol_perturb_integration` and `perturb_sampling_stepsize` in `pk_ref.pre` (now `tol_perturbations_integration`, `perturbations_sampling_stepsize`). This is IN-2 hitting CLASS's own files. The measured impact is negligible: shipped vs corrected pk_ref ≤ 2e-8 (linear), ≤ 9e-5 (Halofit z = 3). | tested (`write_warnings`) | — |

## accDM

Production is flat and linear, with no tensors and default precision plus the fork's ν settings (see the "ordinary ν precision" memory). So PC-1 to PC-4 don't apply. The relevant numbers are the default-precision floor: TT/EE/TE errors of 1–2e-3 with CV Δχ² ≈ 1 per spectrum (fine for Planck), and P_lin 1.2–1.7e-3 for ΛCDM and 0.06 eV ν. These come on top of the fork's own ν-precision bias on P(k) (−0.17% to −0.36% at k = 1–10/Mpc).
