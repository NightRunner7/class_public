# Review of public CLASS: plan

**Target:** upstream `lesgourg/class_public` master (v3.4.1, commit 814ce59). After review, map each finding onto the accDM fork (based on v3.3.0, 0ceb7a9a) and record whether it affects accDM.

**Pace:** one phase per session; stop after each and wait for go-ahead.

## Method (from the background warm-up)

1. Read every line of the module, not excerpts.
2. For each output a module produces, find who reads it; this decides whether a defect matters.
3. Build vanilla and run it (scratchpad, never in the repo).
4. Compare a stored quantity with an independent derivation of it (e.g. `p_tot_prime` against a numerical d p_tot/dτ).

Severity is scored 1–10 by how wrong the result is, weighted by how likely a real run is to hit it:

| Score | Meaning |
|---|---|
| 1–2 | cosmetic: typo, misleading message, dead code |
| 3–4 | latent (no current path reaches it), harmless UB, or a loud failure (error/crash) in a rarely used option |
| 5–6 | wrong only in non-default or niche settings, or a small (≲1e-3) error in default runs |
| 7–8 | silently wrong results in a supported, plausible configuration (percent level), or input silently misread |
| 9–10 | default or common runs give wrong physics |

Every finding records: severity score and type (bug / numerics / design / nit), how it was found (read / tested / measured), the evidence, whether it affects accDM, and whether it is still present on master.

## Setup (once)

- Builds: `-O3` default; `-O0 -g -fsanitize=address,undefined`; `-Wall -Wextra`.
- A Python harness that runs ini files and compares output columns (extends `check_ptot.py`).
- Reference models: ΛCDM, massive ν, w0wa+PPF, Ω_k ±, idr/idm, dcdm→dr, scalar field, varying constants, isocurvature, tensors, number counts.

## Phases

| # | Module | Depth | Key consistency checks | Status |
|---|---|---|---|---|
| W | `background.c` | full | p_tot_prime vs numerical; EDE runnable | done (warm-up, v3.3.0) — see `00_background.md` |
| 0 | `tools/` (arrays, evolver_ndf15, evolver_rkck, quadrature, hyperspherical, parser, sparse, growTable, common) | full | splines/interpolation vs analytic functions incl. edge cases; ndf15 on test ODEs (stiff, with known solutions); hyperspherical Bessel functions vs mpmath (K = 0, ±1); quadrature (get_qsampling) on known integrals | done 2026-10-10 — see `01_tools.md` |
| 1 | `perturbations.c` (4 sessions: γ+b+TCA / ν+ncdm+fluid approx / DE, scf, dark sector, ICs / sources, modes, curvature) | full | synchronous vs Newtonian gauge C_ℓ & transfers; Einstein constraint residuals; continuity at approximation switches; ICs vs series solutions | session 1 (γ, b, TCA) done — `02_perturbations_1.md`; session 2 (ur, ncdm, fluid approx.) done — `03_perturbations_2.md` (open item P2-2); session 3 (DE, scf, dark sector, ICs) done — `04_perturbations_3.md`; session 4 (sources, vectors, tensors) done — `05_perturbations_4.md`. Phase 1 complete; open items P2-2, P4-2, P4-4 |
| 2 | `thermodynamics.c` + HyRec, Recfast, injection | full | HyRec vs Recfast x_e; z_*, r_s, θ_s, z_d vs independent integral; τ_reio shooting round trip; injection energy conservation | done 2026-10-10 — see `06_thermodynamics.md` (TH-4 to revisit in phase 5) |
| 3 | `transfer.c`, `harmonic.c`, `lensing.c` | full | Limber vs exact overlap; number-count terms; lensed C_ℓ vs high precision; Ω_k → 0 continuity; **diagnose closed-universe tensor crash (P4-3)**; does flat-space Hermite4 Bessel accuracy (01_tools) reach C_ℓ? | done 2026-10-10 — see `07_transfer_harmonic_lensing.md` (P4-3 diagnosed as TR-3; Hermite4 answered in TR-8) |
| 4 | `fourier.c` + Halofit, HMcode | full | σ8 vs direct integral; P_cb vs P_m with ν; k-range edges; HMcode 2020 vs reference | done 2026-10-11 — see `08_fourier.md` (no external HMcode reference available offline; checked coefficients against Mead+2021 instead) |
| 5 | `input.c` | full | parameterisation round trips (h↔θ_s, ω↔Ω, A_s↔σ8); conflicting/unread params; shooting failures | done 2026-10-11 — see `09_input.md` |
| 6 | `classy.pyx` | full | repeated compute/cleanup under ASan (leaks); error propagation; units in getters | done 2026-10-11 — see `10_classy.md` (leaks measured with macOS `leaks` instead of ASan) |
| 7 | `primordial.c`, `distortions.c`, `output.c` | quick | inflation solver vs slow roll; μ/y vs literature; output headers/units | done 2026-10-11 — see `11_primordial_distortions_output.md` |
| 8 | `background.c` | follow-up | carry warm-up findings to master | done 2026-10-12 — see `12_background_followup.md` (growth factor without dcdm raised 4→5 as B9) |

## Cross-cutting passes (after phase 7)

- ASan/UBSan over all reference models. Done 2026-10-12 (reference inis, 38 targeted models, 382-ini test_class.py grid; ASan on laptop, Valgrind on kruk), see `13_crosscutting_sanitizers.md`.
- ThreadSanitizer on the parallel regions. Done 2026-10-12, see `14_crosscutting_tsan.md` (no races in successful runs; X-7 error_message race on failure).
- Unchecked return values; `class_stop` paths that leak; misleading error messages. Done 2026-10-13, see `15_crosscutting_unchecked.md` (leak checks skipped by decision).
- Precision convergence: default vs high-precision settings per reference model. Done 2026-10-13, see `16_crosscutting_precision.md`.
- Dead code: parsed options that cannot work (e.g. EDE), `if (_FALSE_)` blocks. Done 2026-10-13, see `17_crosscutting_deadcode.md`.

## Summary

Done 2026-10-13: see `18_summary.md` (all findings ranked, accDM impact, fix recommendation).

## Deliverables

- `NN_<module>.md` findings file per phase, in this directory.
- A regression test for every confirmed numerical bug.
- Draft upstream issues for confirmed bugs (nothing filed without approval).
