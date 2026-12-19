# Cross-cutting pass 5: dead code and unusable options (master v3.4.1, 814ce59)

Methods:
- grep for disabled blocks (`if (_FALSE_)`, `0==1`, `#if 0`, `if (_TRUE_)`) and for "not implemented / not finished" stops;
- a source scan for functions never referenced by C code, header macros or classy (`.pyx`/`.pxd`);
- a scan of the 221 precision parameters for ones never read;
- tests of out-of-range integer switches.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| DC-1 | 1 | **Four recfast precision parameters are declared and accepted but never read:** `recfast_x_He0_trigger`, `recfast_x_He0_trigger_delta`, `recfast_x_H0_trigger`, `recfast_x_H0_trigger_delta` (`precisions.h:209–214`). Only the `*_trigger2` variants are used (`wrap_recfast.c:51–52`). The `_delta` "smoothing factors" documented in `precisions.h` don't exist in the code. `cl_ref.pre` and `pk_ref.pre` set both `_delta`s to 0.01, with no effect and no warning (they're valid names), adding to PC-4. | grep | — |
| DC-2 | 1 | **Integer-coded options without range checks.** <br>• `extrapolation_method` is read as a raw int (`input.c:3813`). `fourier_get_source` has no `default:` case, so for an unknown value `*source` is never assigned beyond the computed k range. Value 5 (`user_defined`) stops cleanly ("not yet defined"). Value 9 ran silently, with P_NL identical to the default in a Halofit test, because the perturbation k grid already covers `nonlinear_min_k_max`; the hole is latent. <br>• `evolver`: any non-zero value silently means ndf15. <br>By contrast the tight-coupling, radiation-streaming, ur-fluid and ncdm-fluid switches are range-checked (clean errors). | tested | same in the fork |
| DC-3 | 1 | **Options that are parsed but can't work** (mostly reported already): <br>• the EDE fluid (B3: always stops; plus "EDE not compatible with dcdm"); <br>• `sd_branching_approx = soft_soft_cons` (IN-8: unreachable); <br>• `extrapolation_method = user_defined` (stop); <br>• the Chluba-2012 SZ relativistic corrections above T_e = 10 keV (`distortions.c:1389`), which silently set M, D, Q = 0. That's unreachable for reionisation (T_e ~ 1e-3 keV). <br>• `noninjection.c:343`: the "full" acoustic-dissipation heating function is not implemented; only the WKB approximation under `if (_TRUE_)` runs. | read / tested | — |
| DC-4 | 1 | **Unused code.** 68 functions are never referenced by C, header macros or classy: <br>• 24 `arrays.c` helpers; <br>• 13 `hyperspherical.c` variants (Hermite3/4/6 `d2Phi`/`dPhid2Phi` vectors, the forward recurrence, `HypersphericalExplicit`, `get_xmin`, …); <br>• all 6 `growTable.c` functions (the whole file is compiled into libclass and unused); <br>• HMcode's `sigma8/sigmadisp/sigmadisp100/sigmaprime_at_z`; <br>• `transfer_limber2`, `transfer_functions_at_q`; <br>• `interp_from_difold`; <br>• the obsolete `harmonic_tk_at_z`/`harmonic_tk_at_k_and_z` and `harmonic_sigma`/`harmonic_sigma_cb` stubs (they only `class_stop` with a pointer to the replacement); <br>• `output_total_cl_at_l`, `perturbations_sources_at_k_and_z`, `class_version` (C API, plausibly kept for external callers); <br>• HyRec's CAMB interface and four `hyrectools` helpers. <br>Disabled blocks: `background.c:1288` (`if (_FALSE_)`, the mixing-matrix example) and `output.c:1753/1860` (`if (0==1)`). HMcode's `growtable` (D sampled at `ng` points) is filled but read only by commented-out code (B14). | scan | the fork carries the same; fork-specific dead code was not reviewed |

## accDM

Nothing here touches production. DC-1 and DC-2 only matter to someone tuning recfast or extrapolation settings, and the fork runs HyRec with default extrapolation.
