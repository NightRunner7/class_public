# CLASS review: summary of all findings

Public CLASS master v3.4.1 (814ce59), mapped to the accDM fork (v3.3.0 base). Phases 0–8 (tools, perturbations ×4, thermodynamics, transfer/harmonic/lensing, fourier, input, classy, primordial/distortions/output, background follow-up) plus five cross-cutting passes: ASan/UBSan/Valgrind, ThreadSanitizer, unchecked returns, precision convergence, dead code. Details and evidence are in `00`–`17`. Nothing has been fixed in public CLASS. In the fork, B9 and TR-2 were fixed separately, and the p_tot_prime birth term stays unfixed by choice.

Severity scale: 1 = harmless nit … 10 = completely wrong results. "Who" names the users who can hit it.

## Severity 7

| ID | Finding | Who | Fix | accDM |
|---|---|---|---|---|
| TR-1 | Galaxy-lensing C_ℓ (`sCl`, and the lensing part of `nCl`) are truncated in k at default precision. The LSS k_max is set from the first bin's z̄, but the lensing kernel reaches z → 0. Result: −41% (linear) / −61% (Halofit) at ℓ = ℓ_lss_max, scaling with ℓ/ℓ_lss_max; the reference precision is not converged there either. | anyone using CLASS for cosmic shear / magnification | give galaxy lensing a full-Limber k grid like CMB lensing (v3.2.2), or set `k_max_tau0_over_l_max ≳ 12` | no (WL via pyfowl on P(k)) |
| P2-1 | The ur fluid approximation ignores `cvis2_ur`, and radiation streaming ignores `ceff2_ur`/`cvis2_ur`. With `cvis2_ur = 0`: TT 1.6%, EE 2%, P(k) 3.2% vs exact. There's no input guard. | interacting-neutrino / dark-radiation studies | turn UFA/RSA off automatically (or refuse) when ceff²/cvis² ≠ 1/3 | no |

## Severity 6

| ID | Finding | Who | Fix | accDM |
|---|---|---|---|---|
| T3 / IN-3 | The parser reads integers with `%d` after checking only the first character: `l_max_g = 5e1` → 5, `N_ncdm = 1.5` → 1, silently. Long lines are truncated at 1024 characters. | .ini users (classy passes numbers as strings too) | parse as double, then require an integer value | **yes** (fork parser), .ini files only |
| P3-1 | Scalar field in Newtonian gauge: the Klein–Gordon equation is missing `+φ̄′ψ′ − 2a²V′ψ`, and the IC sets α′ = 0. C_ℓ are off by factors of 10–600 vs synchronous. There's no guard. | quintessence in Newtonian gauge | add the terms (or refuse scf + Newtonian) | no |
| P3-2 | Isocurvature modes aren't converged in start time at default precision: CDI/BI TT 1.3%, EE 5.4% at ℓ ≤ 30, P(k) 2.9%; NIV 10–20%. | isocurvature constraints | start isocurvature modes earlier (their own trigger) | no |
| TH-1 | z_* and θ_*, r_s*, … include the reionisation optical depth: 100θ_* = 1.044146 vs 1.041088 without reionisation (Planck quotes 1.04110). | anyone comparing derived θ_*/z_* to Planck | define z_* from κ_recombination only (or document it) | no (θ_* not used) |
| IN-1 | The default ω_b, ω_cdm are stored as Ω at h = 0.6781, so setting only h (or θ_s) silently changes the physical densities (h = 0.75 → ω_cdm +22%). | runs that vary h without ω's | store the default ω's and convert after h is known | no (chains pass ω's); notebooks that set only h |
| CL-1 | classy leaks memory on failed computes: ~17 MB per background failure, ~11 MB per perturbation failure. Failed modules are never freed. | long MCMC/training runs with frequent failures | free partial allocations on error (or track them) | **yes** (same cleanup); CONNECT training-set generation, direct MP runs |
| CL-2 | classy parameter values over 1023 characters are silently corrupted (heap overflow in `_fillparfile`): 90 `z_pk` values arrived as 69, the last one spliced. | long lists (`z_pk`, `selection_mean`, …) | bounded copy + error | yes (same code); accDM values are short |

## Severity 5

| ID | Finding | accDM |
|---|---|---|
| P2-2 | Newtonian gauge + ncdm: high-k CDM growth depends on the momentum grid (±0.4% at k = 10/Mpc); the Poisson constraint is violated by up to 0.6%. | no (synchronous) |
| P4-1 | Vector modes in Newtonian gauge: the velocities are shifted twice (2V); the spectra are off by ~80% to 10⁶. One-line fix (verified by patch). | no |
| TR-2 | ℓ-sampling flips with roundoff (`angular_rescaling` = 1 − 1e-15 in flat space): Δχ² ≈ 0.04 jumps in chains/emulators. | **fixed in fork** (cbeb3e86) |
| FO-1 (+PC-1) | P_NL silently falls back to linear where k_NL can't be found: Halofit above z ≈ 3.45 (−28% at k = 1 h/Mpc, z = 4). **HMcode 2020 (the default) already from z ≈ 2.8** (−35% at k = 1, z = 3), unless P_k_max ≳ 50 h/Mpc, and its warning reports z = 3.10. The warning only shows with `fourier_verbose > 0`. | no (linear) |
| IN-2 | The C binary silently ignores unread or misspelled parameters unless `write_warnings = yes` (this also hits CLASS's own `pk_ref.pre`, PC-4). classy does raise. | no (classy) |
| CL-3 | `get_pk_and_k_and_z(h_units=True)` rescales k but not P (off by h³). | check that pyfowl doesn't use `h_units=True` |
| B9 | The background growth D, f ignores dcdm (f −71% for long-lived dcdm); in the fork it also ignored the accDM parent + daughter. | **fixed in fork** (209be92a); retraining/reruns tracked in memory |

## Severity 4

- **Tools:**
  - T1: `get_qsampling` keeps the last-tried, possibly failing, Laguerre rule.
  - Spline end conditions converge as h³ (100–2000× worse than the interior).
- **Perturbations:**
  - P1-1: first-order TCA biases EE by up to 1.9% at ℓ 20–50, and is forced on for idm_b.
  - P2-3: Newtonian + heavy ncdm needs a tighter ODE tolerance.
  - P2-4: the Newtonian UFA uses −6φ′ for −3(φ′+ψ′).
  - **P2-5: the synchronous ncdm momentum sampling is coarse** (`tol_ncdm_synchronous = 1e-3`; P(k) −0.08…−0.12% for 0.06 eV, −0.25…−0.42% for 3×0.1 eV).
  - P4-2: residual vector TT gauge mismatch.
  - P4-4: tensor hierarchies disagree in curved space (2.5%).
  - P4-5: the default tensor hierarchy is short (`l_max_g_ten = 5`).
- **Closed universes:** P4-3 = TR-3 = PC-2. They crash when q_max < `hyper_flat_approximation_nu`·√K. Tensor runs fail at Ω_k = −0.01, and **the reference precision files can't run any closed model**. The fix is to cap the spline start index.
- **Thermodynamics:** TH-2: He-ionisation injection differs between Recfast and HyRec.
- **Transfer:** TR-4: the number-count Limber switch is 1.2–1.5% off for narrow bins.
- **Fourier:**
  - FO-2: σ8 is truncated at P_k_max (0.767 at 0.3 h/Mpc vs 0.825).
  - FO-3: HMcode ignores curvature (±1–4%).
- **classy:**
  - CL-4: `sigma_cb(h_units=True)` ignores h_units.
  - CL-5: `effective_f_sigma8_spline` segfaults without `z_max_pk`.
  - **X-9: `get_transfer(z > z_max_pk)` kills Python (SIGBUS) through a `class_test` with swapped arguments** (in the fork too).
- **Background:**
  - B1/B2: p_tot_prime misses terms for idr and dcdm→dr (no effect on C_ℓ/P(k)).
  - B3: the EDE fluid can never run.
  - **accDM:** the p_tot_prime birth term (left unfixed by choice; only PPF/N-body gauge read it).

## Severity 3

| Module | Findings |
|---|---|
| Tools | T2: ndf15 hangs integrating backwards (latent). `Difmax` sign in sparse numjac. gk_adapt has no depth limit. ndf15 stale `yinterp` entries. |
| Perturbations | P2-6: NCDMFA for 1 keV WDM. **P2-7: FA off with `l_max_ncdm = 17` (accDM production: P(k) −0.17% to −0.36% at k = 1–10 h/Mpc).** P3-3: Newtonian fragility for very early starts. P3-4: idm gauge mismatch (4.7e-4). |
| Thermodynamics | TH-3: `conf_time_reio` is wrong unless z_reio is the input. TH-4: `tau_reio` is silently ignored with bins/many_tanh/inter. |
| Transfer, lensing | TR-5: the full-Limber path reads past the q arrays (ASan/Valgrind confirmed; ℓ_max ~100 only). TR-6: Ω_k → 0 discontinuity (~1e-3 at low ℓ). TR-7: `lensing_dm1m2` reads `dlm1` uninitialised (gcc confirms; masked by fac3 = 0). |
| Fourier | FO-4: Halofit pk_eq discards Ω_m,eff (≤ 5e-3). |
| Input | IN-4: annihilation check in obsolete units. IN-5: σ8 shooting uses its own k_max. IN-6: `output = Sd` alone fails. IN-7: long .ini path overflows the stack, short argv is read out of bounds. |
| classy | CL-6: `get_pk_array` returns silent zeros. CL-7: the `H0` property is in 1/Mpc. |
| Primordial | PR-1: `external_Pk` header lines are read as data (Valgrind: uninitialised values reach the C_ℓ; observed effect 8e-8). |
| Background | B7: `short_info` ignored. B8: equality search can read uninitialised memory. |
| Injection | X-3: PBH evaporation fails on macOS for any cosmology (`exp` rounding gives z = −1e-16; Linux fine). X-4: `f_eff_file`/`chi_file` get `base_path` prepended without a slash (v3.4), so the documented example path fails. |
| Precision | PC-3: `cl_ref.pre` with tensors aborts (rk step underflow). |

## Severity 1–2 (nits, latent code, cosmetic)

- **Perturbations:** P1-2 to P1-8, P2-8, P2-9, P4-6, P4-7. P1-4 is another swapped `class_test`, in `perturbations_rsa_delta_and_theta`.
- **Thermodynamics:** TH-5 to TH-8.
- **Transfer, lensing:** TR-8 is the default precision budget, informational. TR-9 to TR-11.
- **Fourier:** FO-5 to FO-7.
- **Input:** IN-8 (`soft_soft_cons` unreachable, the `(null)` gauge message, …) and IN-9.
- **classy:** CL-8, CL-9.
- **Primordial, distortions:** PR-2, PR-3, SD-1.
- **Background:** B4 to B6, B10 to B14.
- **Tools:** T4 is the misalignment that UBSan confirmed as X-1. T5, T6 (= X-2).
- **Cross-cutting passes:**
  - X-5: the documented scf example fails, but that's physics.
  - X-6.
  - X-7: the threads' error-message race on failure.
  - X-8.
  - X-10: long string paths abort under fortify.
  - X-11: format-string bugs in error messages.
  - X-12: HyRec `exit(1)`.
  - X-13.
  - PC-4: obsolete names in the reference files.
  - DC-1 to DC-4: dead parameters, unchecked enum ints, unusable options, 68 unused functions.

**Clean results worth knowing:**
- No memory errors outside TR-5 in 424 Valgrind runs or 420 ASan runs (the full `test_class.py` grid plus 42 targeted models).
- No data races in successful runs.
- The default precision floor: TT ~1e-3, EE ~2e-3, TE ~1.5e-3. That's a cosmic-variance Δχ² of 0.5–1.6 per spectrum: fine for Planck, marginal for CMB-S4. Linear P(k) is at 1.2–1.7e-3.

## What reaches accDM production

Production setup: synchronous gauge, flat, adiabatic, Λ + DE sink, NCDMFA = 3, 0.06 eV ν, linear P(k) to 1/Mpc, lensed C_ℓ to 2508, CONNECT/MontePython, WL through pyfowl.

| ID | Status | Effect |
|---|---|---|
| B9 | fixed in fork 209be92a | growth D/f for pyfowl (Δχ² up to ~25 at m = 1e17.3); retraining/reruns in progress |
| TR-2 | fixed in fork cbeb3e86 | ℓ-sampling jumps |
| P2-5, P2-7 | open, configuration | 0.06 eV ν P(k): −0.1% (sync tolerance) and −0.17…−0.36% (FA off with `l_max_ncdm = 17`) at k = 1–10 |
| TR-8 / precision floor | inherent | C_ℓ 1–2e-3 (CV Δχ² ≈ 1/spectrum), P(k) ~1.3e-3 |
| p_tot_prime birth term | open by choice | no effect on C_ℓ/P(k) |
| CL-1 | open | memory growth in long classy loops with failures (CONNECT data generation) |
| T3 | open | integer parameters in .ini files truncated silently |
| CL-3 | to check | only if pyfowl calls `get_pk_and_k_and_z(h_units=True)` |
| X-1, X-7, X-9, X-10, X-12, CL-2 | open, shared code | not on the production path |

Everything else is in code paths the fork doesn't use: Newtonian gauge, curvature, non-linear spectra, isocurvature, tensors/vectors, exotic species, injection, distortions.

## Recommendation: what to fix

**1. In the fork (cheap, direct benefit).** Ranked by value for effort:
1. **P2-5 / P2-7:** set `tol_ncdm_synchronous = 1e-5` and raise `l_max_ncdm` to ~30 for the ordinary 0.06 eV ν. That removes a 0.1–0.4% P(k) bias. It costs runtime and needs emulator retraining, so bundle it with the B9 retraining that's already running if you do it at all.
2. **CL-1:** free partial allocations on failure in the fork's classy, if CONNECT training-data generation shows memory growth.
3. **T3:** make integer parsing strict (an error on `5e1`/`1.5`), which protects .ini-driven scans.
4. **X-9:** swap the `class_test` arguments in `perturbations_output_data_at_z`. That's one line, and the same fix applies to P1-4.

**2. Upstream (report as issues; most have a small, clear fix).**
- **Clear bugs with one-line or small fixes:**
  - P4-1 (vector double shift);
  - X-9 and P1-4 (swapped `class_test`);
  - TR-3/PC-2 (cap the spline start index);
  - CL-3 and CL-4 (`h_units`);
  - CL-5 (guard);
  - X-3 (clamp the last PBH z);
  - X-4 (path join);
  - TR-5 (index bounds);
  - TR-7 (`dlm1 = 0.`);
  - B9 (add dcdm to ρ_M);
  - IN-1 (store the default ω's);
  - CL-2 (bounded copy);
  - X-11 (format strings).
- **Physics/accuracy issues needing a design decision:**
  - TR-1 (galaxy-lensing k grid);
  - P2-1 (UFA/RSA with non-standard ceff/cvis);
  - P3-1 (scf in Newtonian gauge);
  - P3-2 (isocurvature start time);
  - TH-1 (z_* definition);
  - FO-1/PC-1 (silent linear fallback: raise the default k_max for HMcode 2020, or error/warn loudly);
  - P2-2/P2-3 (Newtonian + ncdm);
  - FO-3 (HMcode curvature).
- **Infrastructure:**
  - CL-1 (cleanup on failure);
  - IN-2 (warn on unread parameters by default);
  - PC-2/PC-3/PC-4 (reference precision files that run every model);
  - T3 (strict integer parsing).

**3. Documentation only:** TH-1 (if the definition is intentional), IN-4, X-5, FO-2 (σ8 needs P_k_max ≳ 1 h/Mpc), TR-8 (precision budget), and the DC items.

The plan's deliverables, a regression test for each confirmed numerical bug and draft upstream issues, come after you choose what to pursue. Nothing gets filed without your approval.

## Fix status in public master (2026-10-16)

The fixes were applied to the local public CLASS clone, in the worktree `/Users/adam/Workplace/_Projects/class_public_fixes`, branch `review-fixes` (from 814ce59, not pushed). The plan is in `19_fix_plan.md`. Each commit has a regression test in `test/review/test_review_fixes.py` (41 tests). Golden outputs of six models (in `../class_public_fixes_golden`) stay bit-identical, except for the intended C_ℓ shift of 8d6119a8.

| Commit | Findings fixed |
|---|---|
| 0b7c5047 | X-9, P1-4 (swapped `class_test`; classy `get_transfer` crash) |
| 81520f3c | TR-5, X-1 (= T4), X-2 (= T6), X-6, TR-7, B8 |
| 124e4047 | X-3, X-11, IN-8 (`soft_soft_cons`, gauge message, `external_Pk` command, ridder `class_stop`), PR-1, PR-3, B4, B5 |
| 304e222d | X-10, CL-2, T3 (long lines), IN-7 |
| 7f1980dd | TR-3 = P4-3 = PC-2 |
| 884d45e0 | P4-1 |
| 5c09d315 | P3-1 (refused in Newtonian gauge; the physics fix is still open), P2-1 |
| 21b118d9 | B1, B2, B9 (dcdm in ρ_M), B6 |
| fe0f732a | FO-3, FO-4, FO-1/PC-1 (warning always printed, correct z; the default k_max is unchanged) |
| a07e10c3 | CL-3, CL-4, CL-5, CL-6, CL-7 |
| 921f2414 | IN-1, T3 (integer parsing), TH-3, TH-4, X-4 |
| f557931c | PC-4, DC-1 |
| 8d6119a8 | TR-2, TR-10 (every flat C_ℓ moves once: lensed EE 1.2e-3, CV Δχ² 0.16) |

**Verification:**
- ASan/UBSan on the four reference .ini files plus 15 targeted models gives 0 errors and 0 UBSan reports (previously 44–46 per run).
- The four reference .ini files run.
- The full `test_class.py` grid (382 .ini files, both gauges) has the same exit status as the original binary. The one exception is the scf model in Newtonian gauge, which is now refused by design (P3-1).

**Still open** (need a design decision; see the follow-up list in `19_fix_plan.md`):
- CL-1, X-7, X-12, TR-1, P3-1 (equations), P3-2, TH-1, IN-2;
- P2-2…P2-5, P2-7, P4-2, P4-4, P4-5, TR-4, TR-6, FO-2, FO-5, FO-6;
- the remaining sev 1–2 nits and DC-2/DC-4.
