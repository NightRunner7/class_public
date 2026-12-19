# CLASS review fixes: implementation plan (public master)

> **For agentic workers:** executed inline (superpowers:executing-plans) in this session, with no subagents (the user's standing preference for this review). Steps use checkbox (`- [ ]`) syntax.

**Goal:** fix the clear-cut bugs found in the CLASS review (`00`–`18`) in public CLASS master v3.4.1 (814ce59), with a regression test per fix. Results of standard runs must stay unchanged except where a fix is meant to change them.

**Architecture:** one git worktree of the local `class_public` clone, on branch `review-fixes`, with one commit per task. A pytest file drives the C binary and an in-place classy build. A golden baseline from the untouched master build (6 models) checks that safety fixes are bit-identical; behaviour fixes check their intended change against that baseline.

**Tech stack:** C/C++ (Apple clang, `make`), Cython classy, Python 3.12 (`basic_class` conda env: numpy, pytest, Cython).

## Global constraints

- Never modify the working tree of `/Users/adam/Workplace/_Projects/class_public` itself. All edits, builds and tests happen in the worktree `/Users/adam/Workplace/_Projects/class_public_fixes` (branch `review-fixes` from `814ce59`).
- After any C edit, rebuild with `make clean && make -j8 class` (copied builds can report "up to date"; see the patched-build memory).
- Python: `/opt/homebrew/Caskroom/miniforge/base/envs/basic_class/bin/python` (written `$PY` below).
- `.gitignore` ignores `*.ini`, so tests write their .ini files into temporary directories at run time.
- Commit after each task. Messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`. Nothing is pushed.
- Out of scope (they need a design decision; listed at the end): CL-1, X-7, X-12, TR-1, P3-1 (full physics fix), P3-2, TH-1, P2-2…P2-5, P4-2, P4-4, P4-5, TR-4, FO-2, IN-2, DC-4, and default-precision changes.

## Files

- Modify: `source/{perturbations,transfer,harmonic,lensing,background,thermodynamics,primordial,input,fourier}.c`, `tools/{evolver_ndf15,parser}.c`, `include/input.h`, `external/{heating/injection.c,Halofit/halofit.c,HMcode/hmcode.c}`, `python/classy.pyx`, `cl_ref.pre`, `pk_ref.pre`.
- Create: `test/review/conftest.py` (helpers), `test/review/test_review_fixes.py` (one test per fix), `test/review/make_golden.py` (baseline writer).

---

### Task 0: Worktree, builds, golden baseline, test harness

**Files:** create `test/review/conftest.py`, `test/review/make_golden.py`, `test/review/test_review_fixes.py`

- [ ] `git -C /Users/adam/Workplace/_Projects/class_public worktree add -b review-fixes ../class_public_fixes 814ce59`
- [ ] In the worktree: `make clean && make -j8 class`, then build in-place classy: `cd python && $PY setup.py build_ext --inplace`.
- [ ] Copy the untouched binary to `test/review/class_master` (ignored by git through `class*`? no, so add `test/review/class_master` and `test/review/golden/` to `.git/info/exclude`) and write golden outputs with `make_golden.py` for 6 models: `lcdm` (tCl,pCl,lCl,mPk, lensing), `nu006` (+ 0.06 eV ν), `halofit`, `hmcode`, `newt` (Newtonian gauge), `okp` (Ω_k = +0.05).
- [ ] `conftest.py` provides:
  - `run_class(params: dict, root_name: str, binary=CLASS) -> (returncode, stdout+stderr, outdir)`, which writes `params` into an .ini in a tmp dir and runs the binary;
  - `load(outdir, root, suffix) -> np.ndarray`;
  - `golden(model, suffix)`;
  - `GOLDEN_MODELS` (the 6 parameter dicts).
- [ ] First test `test_golden_bit_identical[model]`: rerun each golden model with the worktree binary and require `max |Δ| == 0` for `cl.dat`, `cl_lensed.dat` and `z1_pk.dat`. This test is the guard for every Phase 1 task. Phase 2 tasks list which golden models they are allowed to change.
- [ ] Commit: "Add review regression harness and golden baseline writer".

## Phase 1: crashes, undefined behaviour, error messages (golden must stay bit-identical)

### Task 1: Swapped `class_test` arguments (X-9, P1-4)

- `perturbations.c:304`: `class_test(log(tau) < ppt->ln_tau[0], ppt->error_message, "Asking sources at a z bigger than z_max_pk, something probably went wrong");`
- `perturbations.c:12136`: `class_test(ppw->approx[ppw->index_ap_rsa] == (int)rsa_off, ppt->error_message, "this function should not have been called now, bug was introduced");`
- Test: in a subprocess, `Class(output='mTk', z_max_pk=1).get_transfer(5.)` must raise `CosmoSevereError` (before the fix it dies with SIGBUS).

### Task 2: Memory errors and undefined behaviour (TR-5, X-1, X-2, X-6, TR-7, B8)

- **TR-5** (`transfer.c`):
  - `transfer_radial_coordinates(ptr, ptw, index_md, index_q)` becomes `(ptr, ptw, k)` and uses `k` in place of `ptr->k[index_md][index_q]`;
  - the call at l.2086 passes the local `k`;
  - `transfer_can_be_neglected(…, ptr->q[index_q], …)` at l.2113 passes the local `q`.
  - Both locals equal the old values on the normal path.
- **X-1** (`evolver_ndf15.c:120–150`): put the `int` block last. Order the buffer as doubles, then `double*` row pointers, then `dif` rows, then `interpidx`; size unchanged.
- **X-2** (`parser.c`, every `string = substring+1;`): `if (substring != NULL) string = substring+1;`
- **X-6** (`primordial.c:781/787`): add `(ppt->has_iso_v == _TRUE_) &&` / `(ppt->has_oct_v == _TRUE_) &&` to the two vector conditions.
- **TR-7** (`lensing.c:1514`): `m1=0.;` becomes `dlm1=0.;`.
- **B8** (`background.c` `background_find_equality`): evaluate `pvecback` once at the bracket midpoint before the `while`, so the function never reads it uninitialised.
- Test: the golden models stay bit-identical. An ASan build of the worktree must run `output=tCl,lCl, lensing=yes, l_max_scalars=100` (TR-5) with no ASan error. That check is a manual step: `make clean && make OPTFLAG="-O1 -g -fsanitize=address,undefined" LDFLAG="-g -fsanitize=address,undefined" class`, run, then rebuild normally.

### Task 3: Error paths and messages (X-11, IN-8, PR-1, PR-3, B4, B5, X-3)

- `injection.c:321`: add `z` as the first argument of the message.
- `halofit.c:309`: change `"%"` to `"%e"`.
- `input.c:2175`: add `string1`.
- `input.c:5343`: remove the 2 extra arguments.
- `input.c:5379`: add a sixth `'%s'` to the message.
- `thermodynamics.c:4341`: message `"Interpolation gives negative ionization fraction (argument=%e, xe_i=%e, xe_i+1=%e)"`.
- `input.c:957`: `class_stop(errmsg,errmsg)` becomes `return _FAILURE_;` (errmsg already holds the message).
- **IN-8** (`input.c:5264/5268`): test `soft_soft_cons` before `soft_soft`.
- **IN-8** (`input.c:4739`): `class_test((flag1 == _FALSE_) || (strlen(string1) == 0), …)`.
- **PR-1** (`primordial.c:3286–3290`):
  - keep the `sscanf` return in `n_read`;
  - skip lines with `n_read <= 0`;
  - `class_test(n_read != (has_tensors ? 3 : 2), …)`;
  - after the loop, `class_test(n_data < 4, …)`.
- **PR-3** (`primordial.c:825`): the reversed ad/bi pair uses `index_ic2 == ppt->index_ic_ad`.
- **B4** (`background.c:2288`): the second `isfinite` tests `phi_prime_scf`; the message prints phi and phi′.
- **B5** (`background.c:1697–1722`): track `converged`; test `converged == _FALSE_` instead of `iter >= maxiter`.
- **X-3** (`injection.c:872`): `loop_z = MAX(exp(lnz_ini-dlnz*(i_step+1))-1., 0.);`
- Tests:
  - PBH evaporation (`PBH_evaporation_fraction=1e-10`, mass 1e16) runs on macOS;
  - `soft_soft_cons` output differs from `soft_soft`;
  - an external P(k) command with a header line gives C_ℓ identical to one without the header;
  - an unknown gauge's error names the value;
  - `Pk_ini_type=external_Pk` without `command` gives a clean error.

### Task 4: Buffer overflows (X-10, IN-7, CL-2, T3 long lines)

- **X-10** (`include/input.h` `class_read_string`): before `strcpy`, `class_test(strlen(string_temp) >= sizeof(destination), errmsg, "value of '%s' has %zu characters; at most %zu are allowed", name, strlen(string_temp), sizeof(destination)-1);`. Every use has an array destination.
- **IN-7** (`input.c` `input_find_file`): `class_test(strlen(argv[i]) >= _ARGUMENT_LENGTH_MAX_, …)`, and only take the 4-character extension when `strlen(argv[i]) >= 4`.
- **T3, long lines** (`parser.c` `parser_init_from_file`): a line that fills the buffer without a newline (and not at EOF) gives an error instead of silent truncation.
- **CL-2** (`classy.pyx` `_fillparfile`): before the `malloc`s, raise `CosmoSevereError` if any encoded name or value is ≥ 1024 bytes.
- Tests:
  - a 300-character `sBBN file` gives a clean error (not an abort);
  - classy with 90 `z_pk` values (1349 characters) raises `CosmoSevereError`;
  - a 1100-character .ini line gives a clean error.

### Task 5: Closed-universe spline index (TR-3 = P4-3 = PC-2)

- `harmonic.c:932`: `index_q_spline = MIN(ptr->index_q_flat_approximation, ptr->q_size-1);` (q_size−1 means trapezoid everywhere, as the code comment says).
- Tests:
  - `modes=t, output=tCl, r=0.1, Omega_k=-0.01` now runs (it used to fail);
  - `okm` with `hyper_flat_approximation_nu = 1e6` runs;
  - golden stays bit-identical.

## Phase 2: behaviour fixes (only the listed configurations may change)

### Task 6: Vector modes in Newtonian gauge (P4-1)

- `perturbations.c:6416–6422`: delete the generic Newtonian shift. The iso/oct blocks already add V.
- Test: `modes=v`, `ic` iso (default), Newtonian vs synchronous EE and BB agree to < 1e-3 at ℓ ≥ 10 (they were ~80% off). Golden untouched.

### Task 7: Refuse or repair unsupported combinations (P3-1 guard, P2-1)

- **P3-1** (`input.c`, after the gauge is read): `class_test((ppt->gauge == newtonian) && (pba->Omega0_scf != 0.), errmsg, "the scalar field is not implemented correctly in Newtonian gauge (missing ψ terms in the Klein-Gordon equation); use gauge = synchronous");`
- **P2-1** (`input.c`, after the ur parameters are read): if `ceff2_ur ≠ 1/3` or `cvis2_ur ≠ 1/3` while UFA or RSA is on, set `ppr->ur_fluid_approximation = ufa_none` and `ppr->radiation_streaming_approximation = rsa_none`, and print a notice if `input_verbose > 0`.
- Tests:
  - scf + Newtonian errors;
  - `cvis2_ur=0` matches the same run with `ur_fluid_approximation=3, radiation_streaming_approximation=3` set explicitly (bit-identical);
  - golden untouched.

### Task 8: Background (B1, B2, B9, B6)

- **B1:** in the idr block, `dp_dloga += -(4./3.) * pvecback[pba->index_bg_rho_idr];`
- **B2:** after `p_tot_prime` is set, `if ((pba->has_dcdm == _TRUE_) && (pba->has_dr == _TRUE_)) pvecback[pba->index_bg_p_tot_prime] += a*pba->Gamma_dcdm*pvecback[pba->index_bg_rho_dcdm]/3.;`
- **B9:** in `background_derivs`, `if (pba->has_dcdm == _TRUE_) rho_M += pvecback[pba->index_bg_rho_dcdm];`
- **B6:** the printout says "relativistic".
- Tests:
  - stored vs numerical `p_tot_prime` within 1e-4 for `N_idr=1` and for `Omega_dcdmdr=0.25, Gamma_dcdm=2000`;
  - f(z=0) for a long-lived dcdm (Γ = 1e-8) within 1e-3 of the equivalent cdm run;
  - golden untouched.

### Task 9: Non-linear spectra (FO-3, FO-4, FO-1/PC-1)

- **FO-3** (`hmcode.c:2368`): `phg->Omega_m = 1.-phg->Omega_v-phg->Omega_w-pba->Omega0_k;`
- **FO-4** (`halofit.c:208–209`): wrap in `if (pfo->has_pk_eq == _FALSE_) { … }`.
- **FO-1/PC-1** (`fourier.c:1719–1728`):
  - print the warning regardless of `fourier_verbose`;
  - report z at `pfo->tau[pfo->index_tau_min_nl]`, the highest redshift with a non-linear correction;
  - word it as "P_NL is linear above z = …".
  - Print it once per run: add an `int warned_nl = _FALSE_;` local in the τ loop's function.
- Tests:
  - flat `hmcode` and `halofit` golden stay bit-identical;
  - HMcode with Ω_k = 0.05 changes P_NL;
  - with `z_pk = 0, 2.7, 3` and default precision, the warning appears with `fourier_verbose = 0`, and its z is below 3 and at least the highest z whose P_NL/P_L ≠ 1.

### Task 10: classy API (CL-3, CL-4, CL-5, CL-6, CL-7)

- **CL-3:** `get_pk_and_k_and_z(h_units=True)` multiplies P by h³.
- **CL-4:** `sigma_cb(self, R, z, h_units=False)` (untyped), using `pair[1], pair[0]`.
- **CL-5:** `if self.fo.ln_tau_size>1:`
- **CL-6:** check the status of `fourier_pks_at_kvec_and_zvec` (4 calls) and raise `CosmoSevereError(self.fo.error_message)`.
- **CL-7:** the `H0` property returns `self.ba.h*100.`
- Tests:
  - h_units P = P·h³ against `h_units=False`;
  - `sigma_cb(8, 0, h_units=True)` equals `sigma8_cb()`, and array input works;
  - `effective_f_sigma8_spline` without `z_max_pk` raises instead of segfaulting (in a subprocess);
  - `get_pk_array(nonlinear=True)` without non-linear raises;
  - `H0` equals `get_current_derived_parameters(['H0'])`.

### Task 11: Input semantics (IN-1, T3, TH-3, TH-4, X-4)

- **IN-1:** when neither `Omega_b` nor `omega_b` is given, set `pba->Omega0_b = 0.02238280/pba->h/pba->h` after h is known; the same for cdm with `0.1201075` (keep `has_cdm_userdefined = _FALSE_`).
- **T3:** `parser_read_int` (and the list-of-integers reader) parse with `strtod` and require an integral value with no trailing characters: `5e1` → 50, `1.0` → 1, `1.5` → error.
- **TH-3:** after `thermodynamics_solve`, recompute `conf_time_reio` from the final `z_reio` (`reio_camb`/`reio_half_tanh` only).
- **TH-4:** `tau_reio` given with `reio_bins_tanh`/`reio_many_tanh`/`reio_inter` is an error.
- **X-4** (`injection.c:1151/1242/1339`): use the path as given when `file_exists()`; otherwise `"%s/%s"` with `base_path`.
- Tests:
  - h = 0.75 alone keeps ω_b = 0.0223828 and ω_cdm = 0.1201075 (derived);
  - `l_max_g = 5e1` → 50 (same as `50`), `1.5` → error;
  - `tau_reio = 0.08` gives the same `conf_time_reio` as the matching z_reio input;
  - `tau_reio` with `reio_many_tanh` errors;
  - `f_eff_file = external/heating/example_f_eff_file.dat` (documented form) and an absolute path both run.
  - Golden untouched (all golden runs pass ω's? no, they use defaults with default h, which is unchanged), so bit-identical.

### Task 12: Reference precision files (PC-4, DC-1)

- `pk_ref.pre`: `tol_perturb_integration` becomes `tol_perturbations_integration`, and `perturb_sampling_stepsize` becomes `perturbations_sampling_stepsize`.
- Both files: remove `recfast_Nz0`, and the dead `recfast_x_He0_trigger_delta` / `recfast_x_H0_trigger_delta` lines.
- Test: running `default.ini`-like inputs with each .pre and `write_warnings = yes` prints no "input line not used".

### Task 13: C_ℓ sampling and Bessel truncation (TR-2, TR-10). These change every flat C_ℓ.

- **TR-2** (`thermodynamics.c` `thermodynamics_calculate_recombination_quantities`): `pth->angular_rescaling = 1.` when `pba->sgnK == 0` (the fork's cbeb3e86).
- **TR-10** (`transfer.c:3722`): `*trsf -= 0.5*(tau0_minus_tau_min_bessel-tau0_minus_tau[index_tau_max+1])*radial_function[index_tau_max]*sources[index_tau_max];`
- Tests:
  - h → h(1 + 2e-10) changes EE by < 1e-6 (it was 1.2e-3);
  - the golden C_ℓ change by ≤ 3e-3 (sampling) and P(k) stays bit-identical.
  - Then regenerate the golden C_ℓ.

### Task 14: Final verification

- [ ] The full pytest file passes.
- [ ] ASan/UBSan build: the 4 reference .ini files plus the TR-5 case give no ASan error. The UBSan misalignment (X-1) and parser (X-2) reports are gone.
- [ ] `default.ini`, `explanatory.ini`, and both Planck .ini files run.
- [ ] Update `18_summary.md`: mark fixed items with their commit hashes.

## Follow-up (separate plans, need a decision)

- CL-1: free on failure.
- X-7: per-task error buffers.
- X-12: HyRec `exit`.
- TR-1: galaxy-lensing k grid.
- P3-1: the full Newtonian scf equations.
- P3-2: isocurvature start time.
- TH-1: z_* definition.
- FO-1: a default `nonlinear_min_k_max` for HMcode 2020.
- IN-2: unread-parameter warnings by default.
- P2-5 / P2-7: ncdm precision defaults.
- TR-4: Limber switch.
- FO-2: σ8 k_max check.
- P2-2 / P2-3 / P2-4, P4-2 / P4-4 / P4-5.
- DC-4: unused code.
