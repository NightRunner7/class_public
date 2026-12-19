# Phase 1, session 4: perturbations — sources, vector/tensor modes, sampling, curvature (master v3.4.1, 814ce59)

Read in full: `perturbations_sources` (scalar, vector, tensor), `perturbations_timesampling_for_sources`, `perturbations_get_k_list`, vector and tensor blocks of `perturbations_derivs` (optimal and TAM hierarchies), vector/tensor stress-energy, vector initial conditions.

Tests (`p4/`): tensors (r = 0.1) optimal vs TAM at default and l_max = 20, flat and Ω_k = ±0.05; vectors (iso and octupolar ICs) in both gauges and both hierarchies; source time-sampling ×5 finer; a patched build removing the double gauge shift.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| P4-1 | **5** | **Vector modes in Newtonian gauge: velocities shifted by 2V instead of V.** The iso and oct IC blocks already add `V_init` to `l1_ur` and `theta_b` for Newtonian gauge (l.6371–6374, 6394–6397), and the generic block at l.6419–6422 adds it again. Newtonian vs synchronous: iso spectra differ by ~80% at all ℓ, oct by up to 10⁶. Removing the second shift (patched build) brings EE and BB to 1e-5–1e-4 agreement. | tested + patched | no |
| P4-2 | 4 | **Residual vector TT gauge mismatch** after the P4-1 fix: iso +1.2% at ℓ = 2 falling to 1e-4 at ℓ = 1000; oct +17% at ℓ = 2, −8% at ℓ = 200. Unchanged with 5× finer source sampling, so systematic — in the vector temperature sources (V′e^{−κ} as an ℓ = 1 source in Newtonian vs kVe^{−κ} as ℓ = 2 in synchronous) or their transfer counterparts. Which gauge is right not determined (needs 2410.03612). Open item. | tested | no |
| P4-3 | 4 | **Closed-universe tensor runs fail** at default precision: `array_integrate_all_trapzd_or_spline: index_start_spline outside of range` in `harmonic_compute_cl`, for Ω_k = −0.01 and −0.05, both hierarchies. Closed-universe scalars run. Loud failure. **Diagnosed in phase 3 (TR-3 in `07_transfer_harmonic_lensing.md`)**: the q grid never reaches the flat-approximation threshold, so the spline start index equals q_size; it also hits closed scalar runs with small ℓ_max. | tested | no |
| P4-4 | 4 | **Tensor hierarchies disagree in curved space**: optimal vs TAM at l_max = 20 differ by 2.5% (EE) and 2.7% (BB) for Ω_k = +0.05, vs 6e-4 in flat space. One hierarchy mishandles curvature for tensors. Open item. | tested | no |
| P4-5 | 4 | **Default tensor hierarchy is short** (`l_max_g_ten = l_max_pol_g_ten = 5`): with the default (optimal) hierarchy, tensor BB is off by 1.3% and EE by 2.9% at ℓ ≤ 100 vs converged (TAM default: 0.5% / 0.8%). Biases r at the ~1% level. | tested | no |
| P4-6 | 2 | Sources: `theta_tot` is set twice with different normalisations (l.8742 with background ρ+p, l.8758 with the perturbation sum; the second wins); `delta_tot` N-body correction uses (1+p/ρ) with Λ included while ρ_tot excludes it; time-sampling comment describes 1/(1/t₁+1/t₂) but the code uses a quadrature sum; counting and filling loops duplicated. | read | — |
| P4-7 | 2 | k list: vector/tensor allocation bound has only +1 slack (one-element overflow possible if every step is the minimum); a `k_output_values` entry equal to a grid k creates a zero-width interval; `index_k_output_values` (int) allocated with `sizeof(double)`. | read | — |

## Verified correct

Scalar CMB sources in both gauges (SW, early/late ISW split, Doppler by parts, polarisation Π, synchronous → Newtonian conversion through α, α′); TCA polarisation Π = 5s₂σ/8; tensor TCA P = −h′/(3κ′); tensor optimal vs TAM agree to 6e-4 in flat space when converged (so the TAM closure's E–B term is fine); vector iso/oct optimal vs TAM agree within each gauge to ≤ 2e-4; source time sampling converged to ~1e-4 for vectors; k-list allocation bound for scalars (incl. idm_dr boost).

## Phase 1 summary

Perturbations reviewed in four sessions (`02`–`05`). Open items: P2-2 (Newtonian ncdm high-k discretisation sensitivity), P4-2 (vector TT gauge residual), P4-4 (tensor hierarchies in curved space). P4-3 to be diagnosed in phase 3.
