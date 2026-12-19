# Cross-cutting pass 3: unchecked returns, error paths, error messages (master v3.4.1, 814ce59)

Methods:
- **A.** A gcc 11.4 warnings build on kruk (`-O2 -Wall -Wextra -Wformat=2`). It runs with a temporary `__attribute__((format(printf,2,3)))` on `class_protect_sprintf`/`class_protect_fprintf`, so every `class_test`/`class_stop`/`class_call` message is format-checked.
- **B.** A scan of the sources (`scratchpad/unchecked.py`) for calls to status-returning CLASS functions whose result is ignored.
- **C.** A grep for raw libc I/O and allocation calls.
- **D.** Checks of buffer sizes against the string copies.

Leak checks (LeakSanitizer on successful runs) were **skipped by decision**. Error-path leaks are already quantified in CL-1.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| X-9 | **4** | **`class_test` with swapped arguments: classy's `get_transfer(z > z_max_pk)` kills the Python process.** In `perturbations_output_data_at_z` (`perturbations.c:303–306`), the message string literal is passed as the *error buffer* and `ppt->error_message` as the format. When the condition fires, CLASS writes into a read-only literal. `Class(output='mTk', z_max_pk=1).get_transfer(5.)` dies with **SIGBUS (exit 138)** instead of raising `CosmoSevereError`. This is also reachable from the C binary via `output_tk`. | tested (classy) + gcc `-Wformat` | **yes, same code in the fork**; only scripts that call `get_transfer` (`scripts/one_time.py`, `many_times.py`, the RealSpaceInterface) |
| X-10 | 2 | **String precision parameters overflow on long paths.** `sBBN file`, `hyrec_path`, `Galli_file` and `sd_external_path` are `char[256]` (`macros_precision.h:25`), `base_path` is `char[1000]`, but `class_read_string` `strcpy`s up to 1023 characters. A valid 296-character `sBBN file` path aborts with **"buffer overflow detected"** (glibc fortify, exit 134) on Linux and SIGTRAP (exit 133) on macOS. Without `_FORTIFY_SOURCE` (e.g. `-O0` builds), it would silently overwrite the following fields of `struct precision`, which ASan can't see because the overflow stays inside one object. Related: `class_sprintf` sizes its `snprintf` from the *formatted* length, not the destination, so it is an unbounded `sprintf`. | tested (Linux + macOS) | yes (same parser and macros) |
| X-11 | 2 | **Format-string bugs in error messages** (gcc `-Wformat` with the attribute): <br>• `injection.c:321`: three `%e`, two arguments (UB when the "z not in table" error fires); <br>• `halofit.c:309`: `"% > 1"` (an invalid conversion; σ isn't printed); <br>• `input.c:2175`: `%s` without an argument, the `'(null)'` gauge message (IN-8, now confirmed by the compiler); <br>• extra, unused arguments at `input.c:5343/5379` and `thermodynamics.c:4341` (the messages omit the values); <br>• a non-literal format: `input.c:957` `class_stop(errmsg,errmsg)` and the X-9 site. | gcc | partly (fork = v3.3.0 for the same sites) |
| X-12 | 2 | **HyRec calls `exit(1)`** in `interp_Dfnu` (`hydrogen.c:844`, "time-step used is probably too large") instead of returning an error. Inside classy this would kill MontePython/Cobaya. Reachable only with modified HyRec step settings. (The `exit`s in `history.c:107/154` are in HyRec's CAMB interface, which CLASS doesn't use.) | read | yes (same HyRec) |
| X-13 | 1 | **Ignored status returns that can fail** (87 ignored call sites in total; 84 are frees, tree helpers, sparse/ndf15 internals, or `output_print_data`, none of which can return failure): <br>• `hyperspherical.c:1152`: `fzero_ridder` failure is ignored and `xmin` is used as is (the bracket is established first, so it can only fail by exhausting iterations). That `fzero_ridder` also returns x1/x2 doubles as the status, as in IN-8. <br>• `quadrature.c:520–532`: `gk_adapt` (alloc/recursion failures) is ignored. <br>• `parser_copy` in `input.c:743/839`. <br>The `background_ncdm_momenta` calls (B5) have no failure path. | scan + read | yes |

**gcc `-Wmaybe-uninitialized` (23 warnings):** `lensing.c:1524 dlm1` is **TR-7, now also flagged by gcc**. The ones sampled (HMcode `delta_c`/`Abary`/`DEcorr`/`fdamp`/…, which are switch-on-version locals; lensing `x`, which is higher order only; perturbations vector `P`/`theta_g`/`theta_ur`; `output.c tkfile`; the `class_store_double` columns) are flow-analysis false positives: the variable is always set on the paths that use it.

**Libc I/O:** file reads in background (psd files), transfer (dN/dz files) and HyRec check `fopen` and loop on the `fscanf` status. The exception is `primordial.c:3286/3289` (`sscanf`, PR-1). The remaining raw `malloc`s (38) are unchecked, so a NULL dereference on OOM. That's negligible.

## accDM

X-9, X-10, X-12 and X-13 are in shared code and are present in the fork. None is on the production path (classy via CONNECT, P(k) and C_ℓ only, default paths). X-9 would bite only a script that asks `get_transfer` for z above `z_max_pk`.
