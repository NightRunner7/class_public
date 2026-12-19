# Phase 4: fourier, Halofit, HMcode (master v3.4.1, 814ce59)

Read in full: `fourier.c` (2822 lines), `external/Halofit/halofit.c` (550), `external/HMcode/hmcode.c` (2756), and the Pk_equal precomputation in `input.c` (`input_prepare_pk_eq`).

Tests (`p14`), with patched builds `p4patch` (Pk_equal Ω_m kept; HMcode curvature term = Ω_k) and `p4cb` (HMcode σ-table from the exact P_cb). Both were clean rebuilds, see the note in `07`:
- σ8 vs P_k_max (0.1 to 50 h/Mpc).
- P_m vs P_cb with a 0.3 eV neutrino.
- Λ vs a w = −1 PPF fluid for Halofit, HMcode 2015 and HMcode 2020 (with 0.1 eV ν).
- Pk_equal on/off and patched (w₀ = −0.9, w_a = 0.2).
- HMcode 2020 at Ω_k = ±0.05, master vs patched.
- P_NL vs P_k_max (1, 10, 100 h/Mpc).
- P_NL above the last redshift where k_NL can be found.
- Halofit vs HMcode 2015/2020.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| FO-1 | **5** | **P_NL silently falls back to linear above the highest redshift where Halofit/HMcode can find k_NL.** The internal k_max is max(P_k_max, `nonlinear_min_k_max` = 5/Mpc), so Halofit gives up at z ≈ 3.45. Above that, `fourier_pk_at_z` returns P_L for P_NL, and `nl_corr_density` = 1 for lensing sources. The warning is printed only with `fourier_verbose > 0`; classy's `pk()` is silent. Compared with Halofit actually computed there (`nonlinear_min_k_max = 200`), the returned P_NL is **−28% at k = 1 h/Mpc**, −11% at 0.5 and −5% at 0.3 (z = 4), and −14% at k = 1 (z = 6). This matters for high-z P_NL users (Lyα, 21 cm, line intensity mapping). | tested | no (linear P(k)) |
| FO-2 | 4 | **σ8 (and σ(R,z), σ8_cb) are silently truncated at P_k_max.** `fourier_sigmas` integrates only up to the computed k_max, and nothing checks convergence (the docstring asks for P_k_max ≳ 1 h/Mpc). σ8 = 0.389 / 0.767 / 0.8243 / 0.8250 for P_k_max = 0.1 / 0.3 / 1 / ≥ 3 h/Mpc. A BAO/RSD setup with P_k_max = 0.3 h/Mpc gets a 7% low σ8 (and fσ8 via σ(R,z)), with only the verbose line "computed till k = …" as a hint. | tested | negligible (−1.4e-4 at P_k_max = 1/Mpc; derived σ8 unused) |
| FO-3 | 4 | **HMcode ignores spatial curvature in its internal expansion history.** `hmcode_noradiation_growth_init` sets `phg->Omega_m = 1 − Ω_Λ − Ω_fld`, so the curvature term `(1 − Ω_m − Ω_v − Ω_w)/a²` in H²_norad is identically zero. H²(a = 1) = 1 − Ω_k, and Ω_m(z = 0) = Ω_m/(1 − Ω_k). This feeds the growth factor, δ_c, Δ_v and the concentrations. Restoring Ω_k (patch) changes P_NL by **±1% at k = 1/Mpc and ±4% at k ≈ 9/Mpc** for Ω_k = ±0.05 at z = 0 (±1.7% at z = 1); linear P(k) is unchanged. Whether Mead's Fortran HMcode treats curvature the same way was not checked. | tested (patched build) | no (flat) |
| FO-4 | 3 | **Halofit with `pk_eq = yes` discards the Pk_equal effective Ω_m.** The pk_eq branch reads (w_eff, Ω_m,eff) from the table built in `input_prepare_pk_eq`, but halofit.c:204–209 then unconditionally overwrites Ω_m and Ω_v with the real background values. Only w_eff survives. Keeping Ω_m,eff changes P_NL by up to 5e-3 (k ≈ 8/Mpc, z = 1) and 3e-4 at k = 1/Mpc, against a total Pk_equal effect of 1.4%. Introduced in v3.0 (a2111e25). | tested (patched build) | no |
| FO-5 | 2 | Latent edges: <br>• P_NL requested at exactly the first stored τ (z = z_max_pk + 1, reachable from classy) reads row 0 of `ln_pk_nl`, which is uninitialised when NL failed there. <br>• The NL failure flag is shared by the cb and m loops at a given τ, so one can store R_NL ≠ 1 and the other 1. <br>• HMcode's r_nl bracket uses `r_real[index_nl−1]` and `[index_nl+2]` without bounds (OOB if ν crosses 1 at a table edge). <br>• The τ-range tolerance is asymmetric (100ε below, ε above). | read | — |
| FO-6 | 2 | Approximations and design points, all small: <br>• For P_m with massive ν, HMcode 2020 builds σ(R) from P_m × a *fitted* cb/ν growth ratio (as in Mead's code) although CLASS has the exact P_cb: ≤ 1e-4 at 0.06 eV, 1.4e-3 at 0.3 eV. <br>• The HMcode 2020 Dolag factor includes g(z_∞)/g_Λ(z_∞) only when a fluid exists: Λ vs w = −1 fluid differs by 6e-5 (identical for Halofit and HMcode 2015). <br>• Halofit's Ω_v = 1 − Ω_m − Ω_r includes curvature (open models get the flat Takahashi interpolation). <br>• The Eisenstein–Hu no-wiggle uses ω_m = (1 − Ω_Λ − Ω_fld)h² (divided out again). <br>• `fourier_pk_at_k_and_z` re-splines all of P(k) on every call. <br>• "sigma_prime" is dσ²/dR. | tested / read | — |
| FO-7 | 1 | Nits: `sizeof(double*)` for double arrays (harmless on 64-bit); a redundant background call in Halofit; `t` is computed before the 0.9999999 k-shrink in `fourier_sigmas`. | read | — |

## Verified correct

- **Halofit.** The Takahashi (2012) coefficients a…ν, f₁–f₃ and the Bird (2012) ν terms (β, 0.977 f_ν, 47.48 k²/(1+1.5k²) in (h/Mpc)²) match the papers. n_eff and C from the Gaussian-window σ integrals are correct.
- **HMcode 2020.** The coefficients (f_damp, k_d, n_d, k*, η, B, α) match Mead et al. 2021 Table 2. Sheth–Tormen (A = 0.21616, p = 0.3, q = 0.707), the NFW window, and the (1 − f_ν) window factor are right.
- **Fourier integrals.** The σ(R) change of variable t = 1/(1+k), W and W′, and σ_disp normalisation are correct.
- **Neutrinos.** P_m/P_cb → 1 at low k and → (1 − f_ν)² at high k (0.95632 vs 0.95628).
- **Robustness.** P_NL is independent of P_k_max to ≤ 4e-6 (Halofit and HMcode). Halofit/HMcode 2015 are bit-consistent between Λ and a w = −1 fluid.
- **Pk_equal** iteration logic in `input.c`.
- **Model spread.** HMcode 2020/2015 vs Halofit ≤ 6% at k ≤ 10 h/Mpc, the expected spread.

## accDM

Production requests linear P(k) to 1/Mpc, with no `non_linear`, and WL uses pyfowl's EFT on linear P(k). Only FO-2 touches the fork (σ8 −1.4e-4, derived but unused). If non-linear spectra are ever used for accDM, FO-1 applies at z ≳ 3.5. Note also that Halofit/HMcode print a warning for ncdm species heavier than `_M_EV_TOO_BIG_FOR_HALOFIT_`, which the accDM daughter is.
