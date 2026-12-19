# Phase 6: classy (master v3.4.1, 814ce59)

Read in full: `python/classy.pyx` (4312 lines): object lifecycle (`set`, `empty`, `_fillparfile`, `compute`, `struct_cleanup`), all getters (C_ℓ, P(k), σ, growth, distances, thermodynamics, transfers, sources, derived parameters).

Built an in-place classy (`basic_class` env used only as a compiler; nothing installed). Tests (`p16`):
- getter units and consistency;
- unread-parameter errors;
- error propagation and recovery on the same object;
- object reuse after parameter changes;
- long parameter values;
- the macOS `leaks` tool over repeated computes: successful, input error, background/thermodynamics/perturbations failures.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| CL-1 | **6** | **Failed computes leak memory.** `struct_cleanup` frees only modules whose `is_allocated` flag is set. A module whose `_init` fails leaves its partial allocations behind (the C modules don't free on error). MontePython/Cobaya reuse the Class object and catch `CosmoComputationError`, so memory grows with every failed point. Measured with `leaks`, 12 iterations: **background failure ≈ 17 MB per failure** (206 MB), **perturbations failure ≈ 11 MB** (136 MB), thermodynamics failure ≈ 0.2 MB. Successful computes and input errors leak only ~300 B each. An MCMC with frequent failures eventually runs out of memory. | tested | yes (same cleanup in fork); matters for CONNECT training-set generation, MCMC without emulator |
| CL-2 | **6** | **Parameter values longer than 1023 characters are silently corrupted** (and overflow the heap). `_fillparfile` uses unbounded `sprintf` into `FileArg[1024]` buffers. The overflow lands in the next parameter's slot, which is then overwritten, so CLASS reads a truncated and spliced value. 90 `z_pk` values (1349 chars) reached CLASS as **69 values, the last being '2.283.0'** (2.28 + z_max_pk's "3.0"), with no error. If the long value is the last parameter, the write runs past the allocation. Same class as T3 (C parser truncation), but with memory corruption. | tested | yes (same code); accDM values are short |
| CL-3 | 5 | **`get_pk_and_k_and_z(h_units=True)` converts k but not P.** The docstring promises P in (Mpc/h)³ and k in h/Mpc; the code rescales k only. P stays in Mpc³, off by h³ ≈ 0.31. `get_Weyl_pk_and_k_and_z` inherits it. | tested | same code; check pyfowl on kruk if it uses `h_units=True` |
| CL-4 | 4 | **`sigma_cb(R, z, h_units=True)` ignores `h_units`.** The loop passes the original `R, z` to `fourier_sigmas_at_z` instead of `R_in_Mpc`/`pair`. `sigma_cb(8, 0, h_units=True)` = **1.043 vs σ8_cb = 0.8095**. The signature is typed `double R, double z`, so the documented array input raises TypeError. (`sigma()` for total matter is correct.) | tested | same code; unused in fork |
| CL-5 | 4 | **`effective_f_sigma8_spline` segfaults the Python process** (exit 139) when z_max_pk is not set. The guard `ln_tau_size > 0` is always true, and `fo.ln_tau` is only allocated when ln_tau_size > 1. (`effective_f_sigma8` raises a proper error instead.) | tested | same code; unused |
| CL-6 | 3 | **`get_pk_array` / `get_pk_cb_array` ignore the C return status.** `nonlinear=True` without a non-linear method returns **all zeros**, silently. | tested | same code; unused |
| CL-7 | 3 | **The `H0` property returns `ba.H0` in 1/Mpc** (2.26e-4), while its docstring and `get_current_derived_parameters(['H0'])` give km/s/Mpc (67.81). | tested | no (property not in v3.3.0 classy) |
| CL-8 | 2 | `density_cl(lmax > l_max_lss, nofail=True)` never works: an earlier per-spectrum check raises before the nofail branch. That branch would also replace the whole `output` string by 'nCl' (dropping sCl/tCl), because `_pars_check` is called without `contains=True`. | tested | — |
| CL-9 | 2 | Nits: <br>• `get_sources` tests `index_tp_k2gamma_Nb` instead of its `has_source` flag (stale index across recomputes). <br>• `pk_numerical_nw` says P_m but returns the cluster (P_cb) no-wiggle with ncdm. <br>• `get_transfer` leaks `titles`/`data` when `perturbations_output_data_at_z` fails. <br>• `m_ncdm_tot` = ω_ncdm·93.14 (wrong for non-standard T_ncdm/deg, e.g. accDM's daughter); `m_ncdm_in_eV` returns species 0 only. <br>• `fc.read` for the injected `base_path` entry is not initialised (harmless: always read). <br>• An in-place build points `base_path` at `python/` (only the installed layout works). | read / tested | — |

## Verified correct

- **Error handling.**
  - Unread parameters raise `CosmoSevereError`, including the context-dependent ones (`w0_fld` without fluid, `tau_reio` with many-tanh), so IN-2 doesn't affect pipelines.
  - Failures propagate as `CosmoComputationError`, and the same object recomputes correctly afterwards.
  - Changing ℓ_max on a reused object gives results identical to a fresh object.
- **Getters.**
  - `sigma(R, z, h_units=True)` = σ8.
  - Scale-dependent f at k = 0.01/Mpc matches the scale-independent f to 5e-6.
  - fσ8 from the three methods agrees to 4e-4.
  - Distances, H(z), x_e and T_b are passed straight through from C.

## accDM

The fork's classy (v3.3.0) has CL-1 to CL-6, CL-8 and CL-9; CL-7 is v3.4-only. Production chains use CONNECT emulators, so classy is not called per MCMC point, but CL-1 applies wherever many classy computes run on one object with failures (training-set generation, direct MontePython runs). None of the affected getters are used in this repository. pyfowl lives on kruk and was not checked for CL-3.
