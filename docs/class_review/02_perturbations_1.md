# Phase 1, session 1: perturbations — photons, baryons, tight coupling (master v3.4.1, 814ce59)

Source read from the clean checkout `/Users/adam/Workplace/_Projects/class_public`; runs use a scratchpad build of the same commit.

Read in full: `perturbations_derivs` scalar γ/b block (l.10008–10735), `perturbations_tca_slip_and_shear`, `perturbations_approximations`, `perturbations_timescale`, `perturbations_find_approximation_number/_switches`, `perturbations_einstein`, the γ/b part of `perturbations_total_stress_energy`, `perturbations_rsa_delta_and_theta`, the TCA switch-off initialisation in `perturbations_vector_init`, and the `used_in_sources` flags. Vector/tensor photon equations are left for session 4.

## Tests

Defaults: ΛCDM, lensed TT/EE/TE/φφ to ℓ = 2500, P(k) to 1/Mpc. Numbers are max relative differences (TE relative to √(TT·EE)).

| Comparison | TT | EE | TE | φφ | P(k) |
|---|---|---|---|---|---|
| synchronous vs Newtonian, flat | 3e-5 | 8e-5 | 2e-5 | 2e-4 | 8.5e-3 at k_min, ≤1e-4 for k > 1e-4 h/Mpc |
| same, Ω_k = +0.02 | 2e-5 | 8e-5 | 2e-5 | 2e-4 | 1e-3 |
| same, Ω_k = −0.02 | 2e-5 | 8e-5 | 2e-5 | 2e-4 | 1e-3 |
| TCA triggers ÷10 (default scheme) | 4e-5 | **7e-4** | 2e-4 | 1e-6 | 1e-5 (sync) |
| first-order TCA (MB, CAMB or CLASS) vs default | 8e-5 | **1.9e-2** | 7e-3 | 6e-6 | 1e-5 |
| first-order CLASS + triggers ÷10 vs default + triggers ÷10 | — | 1e-7 | — | — | — |
| second-order CRS / CLASS vs default | 6e-5 | 2e-5 | 3e-5 | 4e-7 | 7e-6 |
| TAM hierarchy vs optimal | 7e-5 | 5e-4 | 2e-4 | 2e-7 | 9e-6 |
| l_max_g = l_max_pol_g = 30 vs 12 | 2e-4 | 1.9e-3 | 1.3e-3 | 2e-4 | 8e-4 |
| default vs `cl_ref.pre` (lensed) | 1.2e-3 | 1.9e-3 | — | — | — |

Newtonian-gauge Poisson constraint k²φ = −(3/2)a²[δρ + 3aH(ρ+p)θ/k²], with φ evolved from φ': residual ≤ 7e-5 at k = 0.001, 0.02, 0.2 /Mpc from a = 1e-6 to today.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| P1-1 | **4** | First-order tight-coupling schemes (`first_order_MB/CAMB/CLASS`) at default triggers bias EE by up to **1.9%** at ℓ ≈ 20–50 (EE trough), TE by 0.7%. Converges to the default with triggers ÷10, so it's the first-order truncation at the switch. `input.c:3218` **silently forces `first_order_CLASS` when idm–baryon scattering is on**, so every idm_b run carries this. Cosmic variance at those ℓ is ~20%, so the impact on τ_reio is small. | table above | no (no idm_b) |
| P1-2 | 2 | Default `compromise_CLASS` at default triggers: EE −5e-4 to −7e-4 at ℓ 20–50 vs converged. Within the default precision budget (1–2e-3 vs `cl_ref.pre`). | table | same in fork |
| P1-3 | 2 | Newtonian-gauge P(k) at k ≲ 5e-5 h/Mpc changes by up to **18%** under tight-coupling settings that leave everything else at 1e-5, and disagrees with synchronous by 0.85% at k_min: cancellation in δ_N + 3aHθ/k² when converting to the gauge-invariant δ_m. Far superhorizon; only matters for anyone reading P(k) at the very first k. | k-resolved comparison | same in fork |
| P1-4 | 2 | `perturbations_rsa_delta_and_theta` l.12136: `class_test` arguments in the wrong order (message passed as the output buffer). If the guard ever fires, it writes into a string literal → crash. Unreachable today. | read | same |
| P1-5 | 2 | Default photon hierarchy (`l_max_g = 12`) truncation: 1.9e-3 in low-ℓ EE, 1.3e-3 in TE when raised to 30; same order as default precision. | table | same |
| P1-6 | 1 | `compromise_CLASS` builds on the CAMB first-order slip, which omits the `dcb2·δb` term that `first_order_CLASS` has; c_b² ≈ 1e-9 during tight coupling. | read | — |
| P1-7 | 1 | Radiation-streaming formulas marked "TBC for curvature". Curved-space gauge comparison agrees to 1e-4, so no visible effect. In synchronous gauge h' is computed before the streaming photon density exists (by construction; photons negligible by then). | read + test | — |
| P1-8 | 1 | `perturbations_find_approximation_number` calls `perturbations_approximations` 2× per approximation instead of 2× in total (performance). | read | — |
| P0 follow-up | 1 | ndf15 stale `yinterp` entries (01_tools): the sources step only reads entries flagged in `used_in_sources` (l ≤ 2 multipoles, which are interpolated), so no stale data is used. | read | — |

## Verified correct

Against Ma & Bertschinger (astro-ph/9506072) and Lesgourgues & Tram (1305.3261) for curvature: photon continuity, Euler (s₂² factor), shear with the Π = F₂+G₀+G₂ collision term (reproduces MB's −9/10 κ'σ + 1/20 κ'(G₀+G₂)), ℓ = 3 and ℓ > 3 hierarchy with s_ℓ factors, free-streaming closure, polarization G₀–G₂ and higher ℓ, TAM hierarchy coefficients; baryon continuity and Euler; both tight-coupling Euler forms (θ_b' with slip, θ_γ' from θ_b'); first- and second-order slip (CLASS paper 1104.2933), first-order shear 16/45 τ_c(θ+k²α) and its second-order correction; synchronous and Newtonian Einstein equations with curvature; TCA switch-off values for shear, F₃, G₀–G₃ (with s₂, s₃) and TAM E₂, all equal to the tight-coupling steady state; δT_b = δ_b/3 at switch-off; perturbed-recombination units (Compton rate in Mpc⁻¹, recombination rate conversion).
