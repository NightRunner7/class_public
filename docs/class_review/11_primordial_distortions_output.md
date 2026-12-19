# Phase 7: primordial, distortions, output (quick check; master v3.4.1, 814ce59)

Quick check, as planned for rarely used modules.
- `primordial.c`: read `primordial_spectrum_at_k`, `primordial_init`, the analytic spectrum, the inflation drivers (skimmed) and `primordial_external_spectrum_init`.
- `distortions.c`: read the branching ratios and the heating → μ/y integrals.
- `output.c`: read the C_ℓ, P(k) and transfer headers and the unit conversions.

Tests (`p17`):
- The inflation solver against slow roll.
- `external_Pk` through a Python script against the analytic spectrum.
- μ and y against the literature for all branching options.
- The output files in class and CAMB formats against each other and against classy.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| PR-1 | 3 | **`external_Pk` doesn't check `sscanf`.** Any line the command prints that is not numeric is still taken as a data point: a header, a comment, or a warning on stdout. That point gets an uninitialised (or the previous) k and P. In a test with a header line it happened to work, by luck. Also, with fewer than 2 lines it reads `k[1]` and `k[n_data−2]` out of range. | tested / read | no (analytic spectrum) |
| PR-2 | 2 | **`one_correlation`, `one_tilt` and `one_running` are not reset between pairs or modes** (`primordial.c:708–860`). A pair that no branch matches inherits the last scalar cross-correlation. This is reachable only for vector modes with several ICs, e.g. iso × octupole. It needs correlated isocurvature and vectors together. | read | no |
| PR-3 | 1 | Nits: <br>• `primordial.c:825`: the ad/bi test repeats `index_ic1` (`index_ic1 == index_ic_ad && index_ic1 == index_ic_bi`), so the reversed pair never matches. It's harmless because ad always comes before bi. <br>• On the `external_Pk` error paths, the arrays leak and the pipe is never `pclose`d. | read | — |
| SD-1 | 1 | With `sharp_sharp` branching, f_g, f_μ and f_y are not set at z exactly equal to z_th or z_μy (the tests are all strict `<`/`>`). The values carry over from the previous z. This only matters if a grid point lands exactly on the threshold. | read | no |

No findings in `output.c`.

## Verified correct

- **Inflation solver.**
  - With `inflation_V` defaults: A_s = 2.190e-9, n_s = 0.95517, r = 2.44e-3, against first-order slow roll 2.087e-9, 0.95480 and 2.56e-3. The differences are consistent with second-order corrections.
  - With `inflation_V_end`, m²φ², N_* = 55: numerical n_s = 0.963383 and r = 0.1440, against analytic 0.963053 and 0.1469. Both agree with n_s = 1 − 2/N and r = 8/N.
- **`external_Pk`** run through a Python script reproduces the analytic TT to 8e-12.
- **Spectral distortions.**
  - Exact branching gives μ = 1.93e-8 and y = 3.45e-9 (literature ≈ 2e-8 and 3.6e-9). `sharp_sharp` gives μ = 1.65e-8 and `soft_soft` 1.64e-8.
  - The branching formulas and the heating rate dQ/dz = heat·a/(Hρ_γ) are correct.
- **Output units.** The class format writes l(l+1)C_ℓ/2π, dimensionless, as its header says.
  - **CAMB format.** It writes μK² for TT/EE/BB/TE, l(l+1)·[l(l+1)/2π]·C_φφ for dd, and √(l(l+1))·[l(l+1)/2π]·T_cmb·10⁶·C_Tφ for dT/dE. These are the CAMB/LensPix conventions. The columns match the class format to 8e-13, and the column order (TT EE BB TE) matches the header.
  - **Against classy.** The file C_ℓ match classy's `raw_cl`·l(l+1)/2π to 5e-13. `pk.dat` matches `pk_lin`·h³ at k·h to 4e-13, so P(k) really is in (Mpc/h)³ and k in h/Mpc, as labelled.
  - The extra number-count and lensing columns assume tt…ep come first in `index_ct`, which is how `harmonic.c` orders them.

## accDM

The fork uses the analytic primordial spectrum, no distortions, and reads results through classy/CONNECT. Nothing in this phase affects production. PR-1 would matter only if `external_Pk` were used.
