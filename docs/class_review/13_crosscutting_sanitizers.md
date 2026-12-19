# Cross-cutting pass 1: ASan/UBSan (master v3.4.1, 814ce59) — done

Build: scratchpad `asan/` (`-O1 -fsanitize=address,undefined`, no OpenMP), with sources checked identical to master. Runs are in `p20`.

## Part 1a: the four reference inis (done)

`default.ini`, `explanatory.ini`, `base_2015_plikHM_TT_lowTEB_lensing.ini` and `base_2018_plikHM_TTTEEE_lowl_lowE_lensing.ini` all exit 0 with **no ASan errors**. UBSan reports two distinct issues, the same in all four runs.

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| X-1 | 2 | **The ndf15 workspace is misaligned.** `evolver_ndf15.c:120–150` packs 15·neqp doubles, then neqp **ints**, then the `double*` row pointers and the `dif` doubles into one buffer. When neqp is odd, everything after the int block is 4-byte aligned. UBSan flags the misaligned loads and stores at l.149–155, 292, 346, 358, 508, 543–548, 596, 614 and 901–943. x86-64 and arm64 tolerate this in hardware, but it is UB: an aligned-vector instruction from auto-vectorisation could fault. The fix is to place the int block last, or round its size up to 8 bytes. ndf15 is used by background, thermodynamics and perturbations. | UBSan, all 4 inis | yes (shared tool); accDM perturbations use rk, but thermodynamics/background may still use ndf15 |
| X-2 | 1 | **The parser does pointer arithmetic on NULL.** `parser.c:447/480`: `string = substring+1` runs after `strchr` returns NULL on the last list element. The value is never used, because the loop exits. | UBSan | yes (same parser) |

## Part 1b: 38 targeted models (done)

Runs are in `p21`: 35 generated inis plus 3 phase-7 inflation inis, each with `write_warnings = yes`.

Models covered:
- full Limber at ℓ_max = 100;
- the TR-3 closed cases, Ω_k = ±0.05 with tensors, Ω_k = −0.2;
- HMcode 2020 with a 0.3 eV ν to z = 10, HMcode 2015 with feedback, Halofit to z = 8 with ν, Pk_equal;
- number counts (gaussian and tophat, all four contributions, `non_diagonal`, Limber switch);
- Newtonian gauge with all five ICs and a correlation, plus s/v/t modes;
- dcdm, idm–dr, idm–b, scf, fluid with and without PPF;
- varconst;
- injection (annihilation, decay, PBH evaporation with HyRec; annihilation, PBH accretion and an `f_eff` file with Recfast);
- the three alternative reionisation models;
- `inflation_V` and `inflation_V_end`, external P(k);
- Sd with `sharp_sharp` and exact + PCA;
- every write_* output;
- two ncdm species with FA = 2 and `compute_damping_scale`;
- θ_s, σ8 and N_eff shooting together;
- `want_lcmb_full_limber = no`.

**Sanitizer results:** the only ASan error is **TR-5**, re-confirmed as a heap-buffer-overflow READ at `transfer.c:2265` (`transfer_radial_coordinates` ← `transfer_compute_for_each_q`). UBSan reports only X-1 and X-2. TR-3 still ends with its clean error ("index_start_spline outside of range"), with no memory error.

The runs also exposed three functional problems:

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| X-3 | 3 | **PBH evaporation fails on macOS for any cosmology.** `injection_rate_PBH_evaporation_mass_evolution` steps z down to `exp(lnz_ini − dlnz·(Nz−1)) − 1`. With the defaults (z_initial = 5e6, Nz = 75000), Apple libm returns **z = −1.1e-16**, so log a = +1.1e-16 and `background_at_z` fails its range check ("a/a_0 = 1.000000e+00 > a_max/a_0 = 1.000000e+00"). It failed for all seven h values tried and in the fork binary. **Confirmed macOS-only:** on kruk (glibc 2.35, gcc 11.4, -O0 and -O2) the same arithmetic gives exactly z = 0. Severity lowered 4 → 3, since Linux clusters are unaffected but laptop users are. Fix: clamp the last step to z = 0, or compare with a tolerance. PBH accretion is unaffected. | tested (master + fork, macOS) | no (unused) |
| X-4 | 3 | **`f_eff_file` and `chi_file` paths are now prefixed with `base_path`** (new in v3.4.0, `injection.c:1151/1242/1339`). `base_path` has no trailing slash, so: <br>• the example in `explanatory.ini` (`external/heating/example_f_eff_file.dat`) fails ("could not open …/masterexternal/heating/…"); <br>• an absolute or cwd-relative user path fails; <br>• only `/external/heating/…` (a leading slash, relative to the CLASS dir) works. <br>`f_eff_type = from_file` and the `from_x_file`/`from_z_file` chi types are therefore unusable with documented inputs. | tested | no (v3.3.0 opens the path as given) |
| X-5 | 2 | **The documented scf example fails.** `Omega_scf = −1` with the explanatory defaults (`scf_parameters = 10,0,0,0,100,0`, `attractor_ic_scf = yes`, `scf_tuning_index = 0`) tunes λ to 2.09. On the attractor that gives Ω_φ ≈ 4/λ² ≈ 0.9 in the radiation era: N_eff = 31.3, and BBN then stops at ΔN_eff = 85. That's physics from a bad example (a pure exponential with A = B = α = 0 can't be early-subdominant and dominant today), not a code bug. With `attractor_ic_scf = no` it runs (N_eff = 3.044). Tuning φ_ini (index 4) fails to bracket. | tested | no |

Not covered by these tools: uninitialised reads (TR-7, PR-1, B8, FO-5); see the limitation note below.

## Part 2: the `test_class.py` grid, ASan on the laptop and Valgrind on kruk (done)

**Inputs.** `test_class.py` at TEST_LEVEL = 3 has 397 scenarios. Its `test_Valgrind` mode dumps the valid ones as .ini files in both gauges: **382 inis** (191 scenarios × synchronous/Newtonian). That covers the 6 output sets × {linear, Halofit, HMcode} × {lensing on/off} crossed with massive ν, Ω_k = ±0.01, `hierarchy = tam`, t/v/s+v+t modes, plus the "full" runs: tensor and vector methods, isocurvature, scf, inflation_V/H, and 11 shooting combinations.

**ASan + UBSan on the laptop** (`p23`): all 382 run to completion with **no ASan errors**. UBSan reports only X-1 (16,808 reports, all in `evolver_ndf15.c`) and X-2 (224, `parser.c`).

**Valgrind memcheck on kruk** (424 inis: the grid plus the 42 targeted models, `--track-origins=yes`, one node, ~30 min wall):

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| X-6 | 1 | **`primordial.c:787` compares against an uninitialised `ppt->index_ic_oct_v`.** `class_define_index` leaves the index unset when `has_oct_v` is false (the default for vector modes). Unlike `perturbations.c:695`, `primordial_analytic_spectrum_init` doesn't check `has_oct_v` first. Harmless, because the iso and oct branches assign identical values. Same family as PR-2. | Valgrind, all 43 vector-mode grid runs (origin: the structs on `main`'s stack) | no (scalars only) |
| PR-1 | 3 (unchanged) | **Confirmed.** With a header line in the external P(k) output, `this_k` is uninitialised (origin `primordial.c:3241`). The value goes through the spectrum spline into `primordial_spectrum_at_k`, the C_ℓ integrand, and the C_ℓ written to file (`output.c:1864/1870`): 1.9 M Valgrind errors in 133 contexts. The observed effect is small (TT changes ≤ 8e-8 on both Linux and macOS, since the stale value is benign), but it's undefined behaviour. | Valgrind (`extpk_hdr`) | no |
| TR-5 | 3 (unchanged) | **Confirmed on Linux,** with a second invalid read at `transfer.c:2105` (`transfer_compute_for_each_q`) next to the known one at `transfer.c:2265`. | Valgrind (`tr5`), ASan | no |

Every other run, including all 4 reference inis, all exotic species, injection, reionisation, distortions and output files, has **0 Valgrind errors**.

- **Closed universes:** `closed` (Ω_k = −0.05, tensors) and `closed2` (Ω_k = −0.2) have 0 Valgrind errors (20 and 37 min).
- **PBH evaporation on Linux:** `pbh` runs cleanly, consistent with X-3 being macOS-only.
- **TR-7 (`lensing_dm1m2` reads `dlm1` uninitialised):** still unconfirmed. Valgrind is silent in every lensed run, although `dlm1` really is uninitialised (the parallel-region macro expands to a plain declaration). The likely reason is that the compiler keeps `dlm1` in a register holding a stale *defined* value, which memcheck can't distinguish from an initialisation. The status stays "read + compiler warning"; results are protected by fac3[lmin] = 0 unless the stale value is NaN/Inf.
- **Not exercised:** B8 (needs a table bracket narrower than `tol_tau_eq`) and FO-5 (classy-only path).

**Infrastructure notes for kruk** (for any future sanitizer work):
- **ASan can't run under Torque.** pbs_mom sets the data-segment hard limit (`ulimit -d`) to the job's memory request (800 MB by default). Since Linux 4.7 that limit counts ASan's 15 TB reserved shadow mapping, and a job can't raise its hard limit.
- **Valgrind on the compute nodes** (glibc 2.35-0ubuntu3.1, which has no `libc6-dbg`) needs the matching debug file. This setup took `libc6-dbg_2.35-0ubuntu3.1` from Launchpad and placed the file next to a copy of the nodes' `ld.so` under its debuglink name. The CLASS binary was linked with `-Wl,--dynamic-linker=<that copy>`. `--extra-debuginfo-path` did not work.

