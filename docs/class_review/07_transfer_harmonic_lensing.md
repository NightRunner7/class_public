# Phase 3: transfer, harmonic, lensing (master v3.4.1, 814ce59)

Read in full: `transfer.c` (5502 lines), `harmonic.c` (1761), `lensing.c` (1536, including the v3.4.0 higher-order lensing and the generic Wigner-d recurrence).

Tests (`p6`–`p13`):
- Default vs `cl_ref.pre`, and `cl_ref.pre` with 32 Bessel samples per wavelength as a converged reference.
- ℓ-interpolation isolated: default precision with the reference ℓ-sampling.
- Flat Bessel sampling 8 → 32.
- Lensing: fast vs accurate; C₂ order 2 vs 4 with C₀ order 1; full Limber on/off; `l_switch_limber` 30 vs 100; with or without P(k) up to 20/Mpc.
- h changed by 1e-10 and 2e-10.
- Ω_k = 0, ±1e-5, ±1e-4, ±1e-3, with default and fine ℓ-sampling.
- Closed universes: tensors only, scalars+tensors, Ω_k down to −0.2, ℓ_max = 500.
- Number counts (density + RSD + lensing + GR, two Gaussian bins): Limber vs exact, and density vs a converged run.
- Galaxy-lensing C_ℓ vs `k_max_tau0_over_l_max` (1.8 to 48), linear and halofit, ℓ_lss_max = 1000 and 2000.
- Correlated adiabatic+CDI number counts with a patched symmetrisation.
- The Bessel-truncation sign, with a patched build.
- ASan/UBSan: default lensed CMB + P(k); accurate lensing at order 4; closed s+t; full Limber at ℓ_max = 100.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| TR-1 | **7** | **Galaxy-lensing C_ℓ (`sCl`, and the lensing/magnification part of `nCl`) are truncated in k at default precision.** `perturbations_get_k_list` sets the LSS k_max to `k_max_tau0_over_l_max`·ℓ_lss_max/χ(z̄ of the first bin) (perturbations.c:2292). That suits the density term, but the lensing kernel extends to z → 0, where ℓ/χ ≫ k_max. The CMB-lensing potential got its own full-Limber k grid in v3.2.2; galaxy lensing did not. Two Gaussian source bins (z̄ = 0.5, 1.0), default (1.8) vs converged (`k_max_tau0_over_l_max` = 24, stable to 1e-3 from 12 on):<br>• **linear:** z̄ = 0.5 bin −1.5% at ℓ = 300, −11% at 600, **−41% at ℓ = ℓ_lss_max = 1000**; z̄ = 1 bin −2% at 600, −9% at 1000;<br>• **halofit:** z̄ = 0.5 bin −8% at ℓ = 300, −29% at 600, **−61% at 1000**; z̄ = 1 bin −3%, −11%, −27%.<br>The bias depends on ℓ/ℓ_lss_max (ℓ_lss_max = 2000: −6% at 1000, −40% at 2000). It is silent, and the C_ℓ are always too low, more so for low-z sources and with non-linear corrections. Workarounds: `k_max_tau0_over_l_max` ≳ 12 for LSS runs, or ℓ_lss_max several times the largest ℓ used. Severity 7 rather than 8 only because most shear pipelines project P(k) themselves rather than using `sCl`. | tested | no (WL via pyfowl on P(k)) |
| TR-2 | **5** | **C_ℓ sampling flips with roundoff in flat space.** `transfer_get_l_list` truncates `(int)(l·(l_logstep^ar − 1))` and `(int)(l_linstep·ar)`, with ar = `angular_rescaling` = r_a(z_rec)/(τ₀ − τ_rec). In flat space ar is 1 only up to roundoff (1 − 8e-16 or 1 − 1.2e-15), so the linear ℓ-step is 39 or 40 depending on the inputs. Changing h by 2e-10 moves EE by 1.2e-3 and TT by 3.5e-4 (h + 1e-10: ≤ 3e-5), i.e. Δχ² ≈ 0.04 jumps in chains and emulators. In curved space the truncation also gives open models (ar > 1) step 40 and closed models step 39, which is most of the high-ℓ part of TR-6. | tested | **fixed in fork** (cbeb3e86, flat only) |
| TR-3 | 4 | **Closed universes crash when q_max < `hyper_flat_approximation_nu`·√K.** `index_q_flat_approximation` is then set to `q_size`, and `harmonic_compute_cl` passes it as the spline start index → `array_integrate_all_trapzd_or_spline: index_start_spline outside of range`. This is **P4-3, now diagnosed**. Tensor-only runs at Ω_k = −0.01 fail (q_max 0.066 < 0.090). Scalar runs with ℓ_max = 500 at Ω_k = −0.02 also fail. Scalars+tensors and default-ℓ_max scalars down to Ω_k = −0.2 run. `hyper_flat_approximation_nu = 300` is a workaround. The verbose message prints the inequality backwards ("q_max = 6.6e-02 > q_start_approximation = 9.0e-02"). Fix: cap the start index at q_size − 1 (pure trapezoid). | tested | no (flat) |
| TR-4 | 4 | **Number counts: the default Limber switch is percent-level for narrow bins.** The switch is at ℓ > 100·z̄ for local terms and ℓ > 30·z̄ for line-of-sight terms. Two Gaussian bins (z̄ = 0.5, σ = 0.05; z̄ = 1, σ = 0.1), all contributions, Limber vs exact at the same precision: the auto spectrum of the narrow bin is off by **1.5%** at ℓ = 30–200 (wide bin 0.4%, then 0.2% at ℓ > 200). The density × lensing crosses are off by 5–7%, and more where they cross zero; shear autos by 3e-3 at ℓ < 30. A converged density-only run confirms it: Limber is off by 1.2%, while the exact integral at default precision is good to 1e-3. These are documented precision parameters, but the defaults are silently percent-level for spectroscopic-like bins. | tested | no |
| TR-5 | 3 | **The full-Limber CMB-lensing path indexes the normal q/k arrays with the Limber index.** `transfer_compute_for_each_q(…, use_full_limber=TRUE)` calls `transfer_radial_coordinates` (uses `ptr->k[index_md][index_q]`) and passes `ptr->q[index_q]` to `transfer_can_be_neglected`, with index_q up to `q_size_limber − 1`. When the Limber grid is longer than the normal one (small ℓ_max), this is a heap-buffer-overflow: ASan aborts at transfer.c:2265 with `output = tCl,lCl`, ℓ_max = 100. The values read are unused for the lensing type, so normal builds give correct numbers but rely on UB. Not triggered at ℓ_max = 2508 (ASan clean). | tested (ASan) | no (ℓ_max 2508) |
| TR-6 | 3 | **C_ℓ are discontinuous at Ω_k → 0.** Ω_k = ±1e-5 vs 0: TT 7.6e-4, EE 1.6e-3, φφ 1.3e-3 at ℓ ≤ 30, the same for either sign and *larger* than at ±1e-4. This is an offset of the curved-space machinery (hyperspherical Bessels, curved q-grid). At high ℓ, TR-2 adds up to 2e-3 (EE), which vanishes with fine ℓ-sampling. It matters only for the smoothness of Ω_k posteriors near zero; low-ℓ cosmic variance is far larger. | tested | no (flat) |
| TR-7 | 3 | **`lensing_dm1m2` reads `dlm1` uninitialised** (new in v3.4.0). Inside the parallel region a local `double m1` shadows the parameter, and the start-up line `m1=0.; /*l=lmin-1*/` was meant to be `dlm1=0.`. The first recurrence step computes `fac3[lmin]*dlm1` with garbage; it is saved only because fac3[lmin] = 0, and becomes NaN if the stack garbage is NaN/Inf. Clang: "variable 'm1' set but not used" (lensing.c:1507). | read + compiler | no (fork has v3.3.0 lensing) |
| TR-8 | 2 | **Default CMB precision budget (informational).** Unlensed C_ℓ vs a converged reference (`cl_ref.pre` + 32 Bessel samples): TT 1.2e-3 and EE 2.0e-3 at ℓ = 30–2000; TT 9e-4 and EE 1.9e-3 at ℓ ≤ 30. ℓ-interpolation at the default step accounts for about 4e-4 (TT) and 5e-4 (EE) of the maximum. **Flat Bessel Hermite4 at `hyper_sampling_flat` = 8** contributes up to 6.5e-4 (TT) and 2e-3 (EE at ℓ ≤ 30) (the open question from `01_tools.md`). `cl_ref` itself is converged in Bessel sampling to 1e-4 (TT) and 6e-4 (low-ℓ EE). | tested | applies (production uses default precision) |
| TR-9 | 2 | CMB lensing details. Fast lensing (default `accurate_lensing = 0`) puts BB 0.5% off accurate (documented). Lensing C₂ order 2 → 4 with C₀ order 1 changes BB by 9.4e-4 and EE by 1.2e-4 at ℓ > 2000, the same in fast and accurate modes. `l_switch_limber` 30 → 100 changes φφ by 7e-4 (ℓ = 30–100) and by 3e-4 at ℓ ≤ 30 (finer lensing time sampling). C_ℓ^φφ at ℓ = 2500 moves by 2.8e-4 when P(k) up to 20/Mpc is also requested, because the full-Limber k_max follows the perturbation k grid (bit-identical for 1/Mpc). Full Limber off (old scheme): φφ 20% at high ℓ, BB 4.6% (as documented). | tested | applies weakly |
| TR-10 | 1 | **Wrong sign in the Bessel-truncation correction** of `transfer_integrate` (l.3722). It should subtract `0.5·(x_c − x_{i+1})·f_i`; it adds it. The term multiplies j_ℓ within one sample of its 1e-10 cutoff, so flipping the sign changes C_ℓ by at most 2.3e-5 (EE at ℓ ≤ 30), and by ≤ 1e-6 elsewhere. | patched build (clean rebuild, see note) | no effect |
| TR-11 | 1 | Nits: <br>• `transfer_limber2` is unused and can index `[-1]`. <br>• The closed-space Limber point uses √(ℓ(ℓ+1)) while open uses ℓ + ½. <br>• The T1 and RSD Limber formulas are flat even in curved space ("TBC"). <br>• The top-hat + n(z)-file selection has no z-range check (the Gaussian one does). <br>• n_evo(z) takes log of the file values (zeros → −inf). <br>• `ct_size` is assigned twice. <br>• Workspaces are allocated per q. <br>• Cross-bin dd/ll/dl integrands aren't symmetrised over IC pairs (unlike TE and pd); the symmetrised version changes a correlated ad+CDI run by ≤ 5e-6 (1e-4 in a cross that passes near zero), because late-time transfers share the growing mode, so the bin-ratio is IC-independent. | read / tested | — |

## Verified correct

- **Number-count windows** (ClassGAL):
  - density;
  - RSD (θ j_ℓ″ / 𝓗);
  - Doppler d0 (f_evo − 3)𝓗 and d1 (𝓗′/𝓗² + (2 − 5s)/(r𝓗) + 5s − f_evo);
  - the five GR terms;
  - f_evo = −(1/a) dln(dN/dz)/dz + H′/(aH²) + 2 cot_K/(aH), which follows from n_com = (dN/dz)·H/χ²;
  - lensing/convergence kernels with curvature, excluding lenses behind the source.
- **Transfer integrals.**
  - The Limber normalisation `IPhiFlat` is the exact ∫j_ℓ (Γ-function asymptotics), better than √(π/(2ℓ+1)).
  - The C_ℓ integrand is 4π dk/k 𝒫 Δ₁Δ₂.
  - The closed-universe first-point correction to the discrete ν-sum is exact.
- **Lensing** (Challinor–Lewis):
  - The X_ijk expansions match their exponentials to the stated order.
  - The 3rd- and 4th-order C_gl,2 terms equal the I_n(x) Bessel expansion of 0601594 eq. 9.12 (checked for TT).
  - The generic Wigner recurrence matches Kostelec–Rockmore with the √((2l+1)/2) scaling, including the d^j_{jm} start value and the l = 0 case.
- **Robustness.**
  - Repeated runs are bit-identical (including correlated ICs).
  - Duplicate parameters are refused.
  - ASan is clean on the default lensed CMB+P(k), accurate lensing at order 4, and closed s+t runs.

## Phase-1 open items

- **P4-3** is diagnosed as TR-3.
- **P4-2** (vector TT gauge residual) and **P4-4** (tensor hierarchies in curved space) stay open. Both hierarchies share the same transfer code, so P4-4 is on the perturbation side.

## accDM

Production is flat, ℓ_max = 2508, lensed, with P(k) to 1/Mpc and default precision. The fork is v3.3.0, so it has the old lensing module (no TR-7, no higher-order terms, fixed `delta_l_max = 500`).
- TR-2 is already fixed in the fork.
- TR-8 (≈1e-3 TT, 2e-3 EE default precision) and the small TR-9 items apply.
- TR-1 (galaxy lensing) is not reached: WL goes through pyfowl on P(k), not `sCl`. TR-3, TR-4, TR-5 and TR-6 are not reached either.
- TR-10 and TR-11 have no effect.


## Correction (2026-10-11)

The two patched builds for TR-10 and TR-11 were first made with `cp -R` + `touch`, and `make` reported 'up to date', so the patches were never compiled and the first 'bit-identical' results were void. Clean rebuilds give the numbers now in the table; the conclusions (both harmless) are unchanged. The phase-1 patched builds were real: their outputs changed (p_tot_prime by 71% in P3-6; vector EE/BB in P4-1).
