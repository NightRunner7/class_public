# Phase 0: `tools/` (master v3.4.1, 814ce59)

Read in full: arrays.c (3.6k), evolver_ndf15.c, evolver_rkck.c + dei_rkck.c, quadrature.c, sparse.c, hyperspherical.c (Hermite variants skimmed; they are preprocessor copies), parser.c, common.c, growTable.c, trigonometric_integrals.c. Between v3.3.0 and master only parser.c (number-validity checks) and a cosmetic change in hyperspherical.c differ. The accDM fork changes only quadrature.c (log-Simpson rules).

Tests: C programs in the scratchpad (`tooltests/`) that call each routine directly and compare against analytic or independent results, plus ASan+UBSan builds of the same tests. No AddressSanitizer errors were found.

Severity: **bug** (wrong result, tested), **latent** (wrong code no current caller reaches), **numerics** (accuracy/design limitation), **nit**.

## Bugs, tested

| # | Where | Finding | Evidence | accDM |
|---|---|---|---|---|
| T1 | `quadrature.c` `get_qsampling` (l.258–278) | After bisecting the Laguerre order, x/w hold the rule of the **last midpoint evaluated**, which may be the failing one; N is set to that NLag rather than NR. The returned rule then misses `rtol`. | FD p.s.d. + CLASS test function: rtol 1e-6 → N=11, error 3.9e-6; 1e-10 → 1.27e-10; 1e-12 → 4.2e-12. Default tolerances (tol_ncdm_synchronous 1e-3, tol_ncdm_bg/newtonian 1e-5) happen to pass. | yes for ordinary ν with `qm_auto`; only at tightened tolerances |
| T2 | `evolver_ndf15.c` l.235 | `hmax = (tfinal-t0)/10` keeps the sign; integrating backwards (x_final < x_ini) **hangs**. MATLAB uses `abs`. | y'=… from 10 → 0: killed after 15 s | latent: all callers integrate forward |
| T3 | `parser.c` | Integers read with `%d` after a first-character check only: `parser_read_int("3e3")` → **3**, `N_ncdm = 1.5` → 1 (at input level this hits integer parameters such as `l_max_g`, `l_max_ncdm`, `N_ncdm`; `l_max_scalars` is read as a double and is fine — corrected in phase 5, see `09_input.md` IN-3). Trailing text accepted (`T_cmb = 2.7255 K`). `-nan` accepted on master; any `nan` on v3.3.0 (fork). A tab before `=` becomes part of the name (parameter silently unread). Lines longer than 1023 chars are cut by `fgets` and the remainder ignored: a 300-value `z_pk` list came back with 170 values. | all reproduced | yes (fork parser is v3.3.0) for .ini files; classy path to be checked in phase 6 |
| T4 | `evolver_ndf15.c` l.146–150 | `dif` (double**) placed after an int array in one buffer: misaligned by 4 bytes whenever `neq` is even (UB; tolerated by x86/ARM64). | UBSan "store to misaligned address" | yes, harmless in practice; fix by ordering int array last |
| T5 | `arrays.c` `array_interpolate_equal` | `x_minus = index*x_step` omits `x_min`: y=x on [10,20] at 15.5 gives 25.5. Also reads index n_lines when x = x_max. | tested | latent (no caller) |
| T6 | `parser.c` l.447/480 (and int/string variants) | `string = substring+1` evaluated when `substring == NULL` | UBSan | nit |

**Severity (1–10):** T1 4, T2 3, T3 6 (integer truncation and long-line truncation 6; tab in name 4; `nan` accepted 3), T4 2, T5 2, T6 1.

## Bugs, from reading (latent or unmeasured)

Severity: sparse `Difmax` sign 3; everything else in this list 1–3 (latent, dead code, or error-path only).

- **numjac, sparse mode** (`evolver_ndf15.c` l.1330): `Difmax` stored signed (dense branch uses `fabs`). The later test `Difmax <= br*Fscale` is then true for any negative difference, so flagged columns are always recomputed with a larger increment. Only affects columns already flagged as "tiny"; sparse mode is what perturbations use (neq > 15). Not measured.
- **numjac zero-increment loop** (l.1238–1252): the `if (del==0) break` is inverted relative to MATLAB, so a zero step stays zero. Unreachable in practice (fac ≥ 3e-13).
- `array_interpolate_spline_growing_closeby` accepts `last_index = n_lines-1` and then reads `x_array[n_lines]`; `array_spline_hunt` with NaN x and last_index 0 uses index −1. No current caller hits either.
- `evolver_ndf15`: `while (t_vec[next] < t0) next++` has no bound.
- `hyperspherical.c`: `get_CF1` failure ignored for K ≠ 1 (phipr1 uninitialised; practically unreachable). `fzero_ridder` returns x1/x2 *as the status code* when an endpoint is an exact root, leaving `*xzero` unset.
- `common.c` `class_protect_sprintf` always passes 2048 to `vsnprintf` whatever the destination size (e.g. `char tmp[40]` in background output): the "protect" does not protect.
- `parallel.h` `class_finish_parallel` returns on the first failed task without joining the rest: leaks, and tasks may write into memory the caller then frees (error path only).
- `sparse.c` `sp_refactor` reuses the old pivot order without checking pivots; `ludcmp` silently replaces a zero pivot by 1e-50.
- Dead code with bugs: `array_derive_two` (writes ddy into the dy column at the last line), `array_logspline_table_one_column` (tests x_size instead of x_stop), `array_hunt_descending` (always returns failure), `array_smooth_trg` (misaligned coefficients for i < radius), `array_interpolate_extrapolate_spline_one_column` (extrapolates below x[0] with the top-end line), `growTable` (grows once only; entire file unused).
- Memory leaks on error paths throughout (alloc, then early `return _FAILURE_`).

## Numerics and design

Severity: spline end condition 4, Hermite4 in flat space 3 pending the phase-3 C_ℓ check, gk_adapt depth 3, ndf15 stale `yinterp` entries 3 pending phase 1, the rest 1–2.

- **Spline end conditions** (`_SPLINE_EST_DERIV_`): the end slope comes from a 3-point parabola (O(h²)), so the first and last intervals converge as **h³** instead of h⁴ and are 100–2000× less accurate than the interior (tested: n=800, end 1.1e-7 vs middle 5e-11). Matters for tables evaluated near their ends with coarse sampling (e.g. P(k) near k_max); negligible for the 40k-row background table. Fix: 4-point end slope or not-a-knot.
- **ndf15**: absolute tolerance hard-coded (`abstol = 1e-15`); the `minimum_variation` argument is unused. Output derivative `f0` comes from the last Newton iterate, not the accepted solution. On interpolated output only `used_in_output` entries of `yinterp` are filled; the rest are stale/uninitialised but still passed to `output` (check in phase 1 that perturbations never reads them). Global error measured at 4–6× rtol in dense and sparse modes (healthy).
- **evolver_rk**: `hmin = x1*minimum_variation` compared with the relative step `|hnext/x1|` (dimension mismatch; negative when x1 < 0); every sub-interval restarts with a full-interval trial step.
- **gk_adapt**: per-node *relative* tolerance with no depth limit; a sub-interval with I = 0 recurses until tol ≥ 1 (~80 levels, 2^80 nodes worst case). Not triggered in tests; risk for user p.s.d. files with exact zeros.
- **Combined quadrature**: tail slope from (y1/y2 − 1)/Δq instead of ln(y1/y2)/Δq (exact for an exponential tail); comment says 6-point Laguerre, code uses 16.
- **Hyperspherical Bessel functions**: flat case vs an independent long-double j_ℓ: Hermite6 1e-6, **Hermite4 1e-4** (relative to peak, default `hyper_sampling_flat = 8`). Transfer uses **Hermite4 for flat space**. Phase 3 will check whether 1e-4 matters for C_ℓ. Curved (K = ±1) vs closed-form ℓ ≤ 9: 3e-6. Airy approximation: 1e-11.
- Duplication: ~15 copies of the same bisection, 8 spline variants, Hermite variants generated by the preprocessor. Many "Called by background_at_eta()" comments refer to functions that no longer exist. RKCK macros are unparenthesised (`3.0/40.0`).
- Compiler: 504 `-Wwritable-strings` warnings (string literals passed as `char*`); otherwise clean.

## Verified correct

Spline coefficients, spline derivative and integral formulas (sign fixed since v3.2), clamped-end formulas; RKCK tableau; NDF κ and G constants; sparse LU and AMD ordering faithful to CSparse; Laguerre weights (sum − 1 ≤ 2e-13 up to N = 80); Gauss–Kronrod nodes/weights; cubature weights; Si/Ci (1e-10 to 1e-16); parabola interpolation.

## accDM fork

- `qm_simpson_log` (the in-code comment asks whether it is correct): **it is correct** (Simpson weights 1,4,2,…,4,1 × h/3 × q ln10). It converges (7e-11 at N = 301) but with fixed q_min = 1e-20 q_max it wastes most points: N = 101 gives a 1.5% error on FD moments. Production uses strategy 5 (`qm_acc_birth`, q_min from the caller), which is unaffected.
- Fork parser is v3.3.0: `nan` and `inf` are accepted as values.
- All other findings apply unchanged.

## Suggested upstream issues

T1 (one-line fix: recompute the rule at NR), T2 (`fabs`), T3 (strict number parsing with `strtod`/`strtol` and an end-pointer check; error on long lines), and the spline end condition.
