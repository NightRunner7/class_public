# Phase 2: thermodynamics — `thermodynamics.c`, RecfastCLASS, HyRec 2020 wrapper, injection (master v3.4.1, 814ce59)

Read in full: `thermodynamics.c` (4774 lines), `external/RecfastCLASS/wrap_recfast.c`, `external/HyRec2020/wrap_hyrec.c`. Targeted reading: HyRec `hydrogen.c` (TLA, EMLA, SWIFT derivatives), `helium.c` (inputs used), `history.c` (stiff/post-Saha path), `heating/injection.c` (rates, deposition functions, tables). Skimmed: `noninjection.c`, PBH routines.

Tests (`p5/`):
- HyRec vs Recfast, and Recfast with photo-ionisation from T_mat vs T_rad (x_e(z), T_b, C_ℓ, P(k)).
- An independent recomputation of z_rec, z_*, z_d, r_s(z_*), r_s(z_d), θ_s and θ_* from the output tables.
- The τ_reio ↔ z_reio round trip.
- All six reionisation schemes, plus tau_reio given together with each scheme.
- DM annihilation (CK and Galli-2013 deposition) with both recombination codes.
- Varying α and m_e with both codes.
- r_d at z_*, computed from the table.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| TH-1 | **6** | **z_* and everything derived from it include the reionisation optical depth.** `z_star` is where the *total* κ(z) = 1 (l.3846). κ is counted from today, so reionisation pulls z_* down. The same goes for `tau_star`, `rs_star`, `ds_star`, `da_star`, `ra_star`, `rd_star` and `100*theta_star` (classy derived parameters and the verbose printout). Default model: z_* = 1085.13 and 100θ_* = 1.044146. Without reionisation: z_* = 1089.88 and 100θ_* = 1.041088, which matches Planck 2018's quoted values (1089.92, 1.04110). The difference is 0.29%, about 10σ of Planck's θ_* error. θ_* also depends on τ_reio: 1.04109 / 1.04415 / 1.04565 / 1.04646 for τ = 0 / 0.054 / 0.080 / 0.094. C_ℓ are unaffected (θ_s, `100*theta_s` shooting and z_d use other definitions). Anyone comparing CLASS's θ_* or r_s(z_*) to Planck/CAMB values (compressed CMB priors, BAO+CMB combinations) is off. | tested | no (chains derive only z_reio, A_s, YHe, Ω_Λ, σ8) |
| TH-2 | 4 | **Injected He-ionisation energy is handled differently by the two recombination codes.** Recfast adds `chi_ionHe` to hydrogen ionisation, at 13.6 eV per ionisation (`wrap_recfast.c:182`). HyRec drops it: the He wrapper sets `inj_params->ion` from `ionHe` (`wrap_hyrec.c:183`), but HyRec's helium code never reads `inj_params`, and the H wrapper uses `ionH` only. Neither code ionises helium. Test with DM annihilation at 1e-24 m³/s/J (about the Planck bound): with the Galli 2013 tables (which have a He channel), the change in EE from annihilation differs between the codes by **6% of the effect**, and x_e at z = 20–800 by 1–2%. With CK 2004 (no He channel) the differences are 3% and 0.5%, the baseline code-to-code difference. This biases annihilation constraints by a few % depending on the recombination code. | tested + read | no (no injection) |
| TH-3 | 3 | **`conf_time_reio` is wrong unless z_reio is the input.** It is computed from `pth->z_reio` at l.1514, before the τ_reio bisection sets z_reio. The result is τ(z = 7.6711, the default z_reio) = 5127.54 Mpc for every tau_reio input: τ_reio = 0.08 (z_reio = 10.12) still reports 5127.54, whereas z_reio = 10.75 as input gives 4369.2. For `reio_bins_tanh`, `reio_many_tanh` and `reio_inter` the value is likewise meaningless. Exposed via the verbose printout and classy `conf_time_reio`; nothing else in CLASS reads it. | tested | no (not used) |
| TH-4 | 3 | `tau_reio` is silently ignored with `reio_bins_tanh`, `reio_many_tanh` and `reio_inter`. Only `reio_camb` and `reio_half_tanh` read it; the C binary warns only if `write_warnings = yes` (classy errors on unread input). Example: `reio_many_tanh` with τ_reio = 0.06 gives 0.0935. To be revisited in phase 5 (input). | tested | no |
| TH-5 | 2 | c²_idm before the thermo table starts (l.152) uses `(1 − (1+z)/3/H)`, which is dimensionally inconsistent. It should be 4/3 for T_idm ∝ (1+z). At z ~ 1e7 this gives about 0.98 instead of 1.33, but only where idm is tightly coupled and its sound speed is negligible. | read | no |
| TH-6 | 2 | Varying constants. `thermodynamics_derivs` takes α and m_e from the background spline table (l.2605), where the instantaneous step is cubic-splined and overshoots next to z_t; `sources` and `ionization_fractions` use the exact value. (This is the background note in `00_background.md`, lowered from 3: the overshoot lasts Δz ≈ 0.04 at z_t = 50.) Recfast leaves A_2P (singlet and triplet) unrescaled and uses the rescaled T_mat in the He Doppler width. HyRec SWIFT computes `T0fid_T0` from the rescaled T_R, which scales its correction-function offsets by (α²m_e)³. Net result: HyRec and Recfast agree on the effect of α + 1% or m_e + 2% to 0.6–1.0% of the effect (ΔC_ℓ ≲ 3e-3). z_* scales as α² m_e as expected. | tested + read | no |
| TH-7 | 2 | Recfast's default photo-ionisation uses T_mat (`recfast_photoion_mode = Tmat`); detailed balance requires T_rad, which is what HyRec uses. Switching changes C_ℓ by up to 1e-3 (TT) and 1.5e-3 (EE), about the same as the HyRec–Recfast difference. The Recfast fudge factors were calibrated with T_mat, so this is a design point. Default recombination is HyRec. | tested | no (HyRec) |
| TH-8 | 1 | Recombination-quantity nits, each harmless: <br>• `rd_star` interpolates on [i, i+1] while z_* lies in [i−1, i] (l.3869), a one-step extrapolation that changes r_d(z_*) by 3e-6. <br>• `g_max` and `index_tau_max` refer to the point next to the visibility maximum (used only for the `tau_cut` threshold). <br>• The z_rec comment says "cubic"; the code fits a parabola. <br>• The z_* and z_d searches test `table[index_tau]` before `index_tau < tt_size` (possible out-of-bounds read; latent). <br>• In the idm_dr block, the same spline call is made twice under a wrong comment (l.3632–3653). <br>• The idm steady-state initial temperature uses only one interaction (else-if chain) when several are on. <br>• The BBN file reader does not check its row count. | tested (rd_star) / read | — |

## Verified correct

- **Derived quantities.** z_rec, z_*, z_d, r_s(z_*), r_s(z_d), θ_s and θ_* recomputed from the output tables agree with CLASS to every printed digit (e.g. z_* 1085.1257, r_s(z_d) 147.0716 Mpc), for HyRec, Recfast and Recfast-T_rad. r_s from ∫c_s dτ matches the background column.
- **τ_reio.** The round trip works: τ_reio = 0.08 → z_reio = 10.120758 → τ = 0.079996. For every scheme, the printed τ equals the extra κ(z = 40) relative to `reio_none` to ≤ 5e-4.
- **Recfast and HyRec.** The Recfast H and He rates, Peebles C factors, triple-He and Doppler corrections, and the 1705.03925 rescalings match RECFAST 1.5. HyRec unit conversions in the wrapper are right (m⁻³ → cm⁻³, J → s⁻¹ per H). The PEEBLES fallback for T_R < 0.004 eV or T_m/T_R < 0.1 is fine.
- **HyRec vs Recfast baseline.** x_e differs by ≤ 0.6% at z = 20–200, 0.26% at 200–800, 0.1% at 800–1300 and 0.3% in He I recombination. C_ℓ differ by 1.1e-3 (TT) and 1.3e-3 (EE), P(k) by 8e-5. These are the expected code-to-code differences.
- **Other physics checks.**
  - dκ/dτ = n_e σ_T a.
  - Early c_b² = (4/3)·w_b, and c_b² from dT_b.
  - Compton heating rate; early steady-state T_mat.
  - Saha regimes; reionisation functions and helium reionisation.
  - z_table construction.
  - idm temperature equation (sign convention: derivative with respect to −z).
  - Injection channels sum to 1 (CK, PF).
  - Annihilation parametrisation is continuous at z_min and z_max.
- **A loud failure, not a bug.** Annihilation 1e17× above the Planck bound makes ndf15 fail during He II recombination with a clear error.

## accDM

Production runs use HyRec, no injection, no varying constants and τ_reio as input; derived parameters are z_reio, A_s, YHe, Ω_Λ and σ8. z_reio comes from the bisection and is correct. None of TH-1 to TH-8 reaches accDM chains. TH-1 would matter only if θ_* or r_s(z_*) were later quoted or compared with Planck; use `100*theta_s` or compute θ_* without reionisation.
