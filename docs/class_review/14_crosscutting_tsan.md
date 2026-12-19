# Cross-cutting pass 2: ThreadSanitizer (master v3.4.1, 814ce59)

CLASS 3.x doesn't use OpenMP (`OMPFLAG = -pthread #-fopenmp`). It parallelises with its own C++ thread pool in `include/parallel.h`:
- `class_setup_parallel` creates a `Tools::TaskSystem` with `OMP_NUM_THREADS` threads;
- `class_run_parallel` pushes lambdas;
- `class_finish_parallel` collects the futures.

There are 15 parallel regions:
- perturbations: the k loop, and the late-source spline per (md, ic, tp);
- transfer: per q;
- harmonic: per ℓ;
- lensing: 6 loops over μ;
- hyperspherical: 2;
- primordial: the inflation k loop;
- HMcode: 1;
- `array_spline_table_columns`, called by fourier.

## Runs

- **macOS** (`p24`): Apple clang, `-O1 -g -fsanitize=thread`, clean build identical to master, `OMP_NUM_THREADS = 4`. Inputs: the 4 reference inis and the 38 targeted models from pass 1. Together these exercise every parallel region listed above (closed/open for hyperspherical, inflation_V/V_end for primordial, HMcode 2015/2020, mPk for the fourier splines, `z_pk`/`k_output_values` for the late-source splines, lensed TT/TE/EE/BB for all lensing loops).
- **Linux** (kruk login node, gcc 11.4 TSan, `OMP_NUM_THREADS = 3`): `default`, `base_2018_…`, and `tr3_tens` for the error path. TSan can't run in Torque jobs for the same reason as ASan (see `13`).

A toy program showed that **macOS TSan doesn't see races inside libc string functions** (`snprintf`/`strcpy` into a shared buffer are not reported), while Linux TSan intercepts them. The error-path check was therefore done on Linux.

## Results

**Successful runs: no data races.** All 42 macOS runs and both Linux reference runs report 0 TSan warnings. Output arrays are partitioned correctly between tasks, and the read-only sharing of the background/thermodynamics/perturbation tables is safe.

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| X-7 | 2 | **Tasks that fail at the same time race on the module's shared `error_message`.** Inside `class_run_parallel`, `class_call(…, phr->error_message, phr->error_message)` (and the same pattern with `ppt`/`ptr`/`ple`) writes the shared buffer from every failing task through `class_protect_sprintf`/`snprintf`. With TR-3 (all ℓ-tasks fail), Linux TSan reports 6 races (writes and reads in `vsnprintf` ← `class_protect_sprintf`, `common.c:6`). The writes are bounded by `_ERRORMSGSIZE_`, so there's no overflow and no numerical effect (the run fails anyway). The reported message, including classy's `CosmoComputationError` text, can be garbled or come from a different task. Fix: a per-task error buffer, copied once in `class_finish_parallel`. | TSan (Linux) | yes (same pool in the fork; matters only for failing points) |
| X-8 | 1 | **`class_finish_parallel` returns `_FAILURE_` at the first failed future without waiting for the rest.** The remaining tasks keep running (wasted work, plus more X-7 writes) until `TaskSystem`'s destructor joins the threads at scope exit. That's safe today, because nothing a task uses is freed before the join (the error paths leak instead: CL-1). It would become a use-after-free if someone added cleanup before the return. | read | yes |

## accDM

The fork (v3.3.0) uses the same `parallel.h` thread pool. accDM's production path (rk evolver, synchronous gauge, flat) uses the perturbation, transfer, harmonic and lensing regions, which are race-free here. X-7 only matters for failing points, e.g. the reported reason in CONNECT's `live_<MASS>_<jobid>.log` CLASS-failure logs could be garbled.
