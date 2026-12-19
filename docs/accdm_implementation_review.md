# Review of the Accelerating Dark Matter (`accDM`) Implementation

**Scope:** Diff against upstream CLASS v3.3 base (`ea88b4a2..HEAD` on branch `accDM_refactor`) across `include/`, `source/`, `tools/`, and `external/`, verified with an isolated build and targeted numerical tests.

---

## Summary of What Is Solid

- **Background kinematics and energy budget (`acc_de_sink = yes`):**
  The analytic parent law $\rho_\text{parent} \propto a^{-3}(1-a^\kappa)/(1+(a/a_t)^\kappa)$, daughter momentum kick $P_\text{acc} = m\sqrt{\eta(\eta+2)}$, phase-space distribution $f_0(q) \propto q^{-3} F'(a_q)$, exact logarithmic derivative $d\ln f_0/d\ln q = \kappa(1-y)/(1+y)-3$, and $w=-1$ dark-energy sink $J(a) = \int_a^1 F'(a')a'^{-3}\,d\ln a'$ are mutually consistent and conserve total background energy.
- **Synchronous-gauge Boltzmann birth jump conditions:**
  Integrating the $\delta(\tau-\tau_q)$ birth source and the $\partial_{\ln q}\Theta(\tau-\tau_q)$ boundary term across $\tau = \tau_q$ reproduces the implemented algebraic birth states:
  $$\mathcal{F}_0(\tau_q^+) = f_0\left(\delta_\text{parent} - \frac{h'}{6aH}\right), \qquad \mathcal{F}_1(\tau_q^+) = 0, \qquad \mathcal{F}_2(\tau_q^+) = \frac{2}{15}\,f_0\,\frac{k^2\alpha}{aH}$$
  (in flat space).
- **Quadrature and guardrails:**
  The mixed log / born-fraction grid (`qm_acc_birth` + `accdm_q_log_share`), unborn-bin trimming at the tail of the perturbation vector, and explicit rejection of unsupported combinations (Newtonian gauge, `ndf15`, `ncdm_fluid_approximation != 3`, `Omega_acc_cdm`, `dcdm` coexistence) are cleanly structured.

---

## 1. Critical Physics & Numerical Issues

### 1.1 First-order Bianchi / stress-energy conservation violation (`acc_de_sink`)

- **Locations:**
  - `source/background.c:557-567`
  - `source/perturbations.c:7016-7084`, `7517-7531`, `8295-8368`
- **Issue:**
  Although `acc_de_sink` restores background energy conservation ($\dot\rho_\text{parent}+\dot\rho_d+\dot\rho_\text{de,acc}+3H(\rho_\text{tot}+p_\text{tot})=0$), `rho_de_acc` has **no perturbation variables** anywhere in `source/perturbations.c` ($\delta\rho_\text{de,acc} \equiv 0$). At first order, parent + daughter still produce a net energy-transfer perturbation:
  $$\nabla_\mu \delta T^\mu_{\phantom{\mu}0} = -\eta a \Gamma_\text{acc} \bar\rho_\text{parent}\delta_\text{parent} \neq 0.$$
  In synchronous gauge, CLASS computes $h'$ from the $(00)$ constraint (`delta_rho`), $\eta'$ from the $(0i)$ constraint (`rho_plus_p_theta`), and $h''$, $\alpha'$ from the $(ij)$ Einstein equations (`delta_p`, `rho_plus_p_shear`). Violating $\nabla_\mu \delta T^\mu_{\phantom{\mu}0} = 0$ makes the time derivative of the $(00)$ constraint disagree with the $(ij)$ equations:
  $$\frac{d\phi}{d\tau} - \phi'_\text{CLASS} = -\frac{3 a^2}{2 k^2}\,\eta a \Gamma_\text{acc}\bar\rho_\text{parent}\delta_\text{parent}.$$
  Because $\delta_\text{parent} \propto k^2\tau^2$ on super-horizon scales, this discrepancy is **$O(\eta f_\text{acc})$ even in the $k \to 0$ limit**, directly affecting metric potentials and the ISW source.
- **Numerical verification** ($m_\text{acc}=2\times 10^{11}\text{ GeV}$, $E_\text{acc}=10^{11}\text{ GeV}$ ($\eta=0.5$), $f_\text{acc}=0.2$, $\kappa=6$, $a_t=0.13$, `acc_de_sink = yes`, integrated across $a\in[0.02, 0.50]$):
  - $k = 10^{-4}\ \text{Mpc}^{-1}$: $\Delta\eta_\text{actual} = -9.856\times 10^{-4}$ vs $\int\eta'\,d\tau = -9.851\times 10^{-4}$, whereas $\Delta\phi_\text{actual} = -0.01880$ vs $\int\phi'_\text{CLASS}\,d\tau = -0.06133$ (**mismatch $+0.04253$**, $\sim 7\%$ of $\phi$).
  - $k = 10^{-2}\ \text{Mpc}^{-1}$: $\Delta\phi_\text{actual} = -0.1255$ vs $\int\phi'_\text{CLASS}\,d\tau = -0.1560$ (**mismatch $+0.03051$**).
- **Physical root cause:**
  A pure vacuum component $T^{\mu\nu}_\text{de}=-\rho_\text{de}g^{\mu\nu}$ has $\nabla_\mu T^\mu_{\phantom{\mu}i}=-\partial_i\rho_\text{de}$, so it cannot absorb a spatially inhomogeneous energy transfer $\delta Q_0 \propto \delta_\text{parent}$ with zero momentum transfer $Q_i=0$. Restoring exact first-order conservation $\nabla_\mu \delta T^{\mu\nu}=0$ requires either a dynamical sink (e.g. a field with $w\neq -1$ or compensating momentum exchange) or a spatially homogeneous energy-transfer model. Note also that `acc_de_sink = no` additionally breaks background Friedmann consistency (`H_prime` vs $dH/d\tau$).

### 1.2 Missing daughter birth term in `dp_dloga` (`p_tot_prime`)

- **Location:** `source/background.c:537`
- **Issue:**
  `background_functions()` adds only the collisionless `(pseudo_p_ncdm - 5*p_ncdm)` term to `dp_dloga` for the accDM daughter, omitting the pressure injection from newly born daughters:
  $$\Delta\left(\frac{dp_d}{d\ln a}\right) = +\frac{1}{3}\frac{\eta(\eta+2)}{1+\eta}\,f_\text{acc}\Omega_{0,\text{cdm}} H_0^2\, a^{-3} F'(a).$$
  The DE sink's corresponding `dp_dloga` term is included (`source/background.c:565-566`), and the daughter's birth term already appears in `background_check_ca2_ncdm()`.
- **Numerical verification:**
  In the test run above, $\int_{0.05}^{0.50} (p'_\text{tot}/(aH))\,d\ln a = +1.317\times 10^{-7}$ vs $\Delta p_\text{tot} = +6.240\times 10^{-7}$ (**78.9% mismatch**).
- **Impact:**
  `index_bg_p_tot_prime` feeds directly into N-body gauge transfer functions (`H_T_Nb_prime`, `source/perturbations.c:8324`) and PPF dark-energy fluids (`p_t_prime`, `source/perturbations.c:7860`).

### 1.3 Stage-1 `k1 = 0` derivative kink at every birth breakpoint

- **Locations:**
  - `source/perturbations.c:3319-3371`, `10562-10615`
  - `tools/evolver_rkdp45.c:165-224`, `316-365`
- **Issue:**
  At the start of sub-interval $[\tau_j, \tau_{j+1}]$ (immediately after bin $j$ is born at $\tau_j$), the evolver evaluates stage 1 via `derivs(tau_j, y, k_0)`. Because `perturbations_derivs()` tests `tau <= ppt->tau_birth_hi_acc[index_q]`, it pins `y[idx_j]` to the birth state **and sets `k_0[idx_j..idx_j+l_max] = 0`**, while stages 2–7 evaluate at $\tau_j + c_i h > \tau_j$ and return the nonzero free-streaming derivative $f(\tau_j^+, y)$.
- **Impact:**
  - Breaks 5th-order Runge-Kutta accuracy on the first step of every birth sub-interval, injecting an $O(h)$ error and triggering artificial step rejections/shrinkage in both `rk` and `rkdp45`.
  - Stores the wrong slope `f_prev = 0` at `t_prev = tau_j` for `evolver_rkdp45`'s quintic Hermite output interpolant on step 2.
- **Recommended fix:**
  Initialize newly born bins explicitly in `perturbations_solve()` just before calling `generic_evolver()` on $[\tau_j, \tau_{j+1}]$ (so `perturbations_derivs()` never mutates `y`), and use strict `<` (`tau < ppt->tau_birth_hi_acc[index_q]`) for instant births so `k_0` evaluates the true right-limit derivative $f(\tau_j^+, y)$.

---

## 2. Reproducible Crashes & Undefined Behavior

### 2.1 Crash (`SIGBUS`) for `N_ncdm = 1, f_acc = 0`

- **Locations:**
  - `source/background.c:909-923`, `1099-1112`, `3161-3173`
  - `source/perturbations.c:3335-3343`, `4422-4430`
- **Issue:**
  `source/input.c:2748-2758` explicitly supports `m_acc_in_GeV > 0` with `f_acc = 0` ("leaves the daughter slot empty"). When `N_ncdm = 1` and `f_acc = 0` (or `N_ncdm >= 2` with negative `f_acc` cancelling $\Omega_{0,\text{ncdm,tot}}$), `pba->Omega0_ncdm_tot == 0`, so `pba->has_ncdm` stays `_FALSE_` while `pba->has_acc` is `_TRUE_`:
  - `background_derivs()` and `background_init()` index `pvecback[pba->index_bg_rho_ncdm1 + N_ncdm - 1]` even though `index_bg_rho_ncdm1` was never defined.
  - `perturbations_vector_init()` and `perturbations_solve()` dereference `ppv->q_size_ncdm[N_ncdm - 1]` when `ppv->q_size_ncdm` was never allocated.
- **Reproduced:** Running with `N_ncdm = 1, m_acc_in_GeV = 1e12, f_acc = 0.0` crashed immediately with **exit code 138 (`SIGBUS`)**.
- **Recommended fix:** Guard all accDM daughter accesses on `(pba->has_acc == _TRUE_) && (pba->has_ncdm == _TRUE_)`, or force `has_ncdm = _TRUE_` when `has_acc == _TRUE_` (or cleanly disable `has_acc` when `f_acc == 0`).

### 2.2 Overflow to `NaN` and `SIGSEGV` at large $\kappa \log_{10}(1/a_t)$

- **Locations:**
  - `source/background.c:422-425`, `631-638`, `1325-1332`
  - `source/perturbations.c:11615-11618`
- **Issue:**
  Whenever $(a/a_t)^\kappa > \text{DBL\_MAX} \approx 1.8\times 10^{308}$ (e.g. $a_t = 10^{-3},\ \kappa = 105$, within the $\kappa \lesssim 290,\ a_t \ge 10^{-3}$ parameter range documented in `include/precisions.h:103-117`), `y = pow(a/a_t_acc, kappa_acc)` overflows to `+inf`, yielding `(+inf)/(+inf) = NaN` in:
  - `background_acc_birth_rate()` (corrupting `acc_de_sink_J`, `background_acc_q_nodes`, and `f0`),
  - `Gamma_acc` in `background_functions()`,
  - `(1. - y)/(1. + y)` in `compute_dfdlnq_ncdm()`.
- **Reproduced:** Running with `a_t_acc = 1e-3, kappa_acc = 105.0` crashed with **exit code 139 (`SIGSEGV`)**.
- **Recommended fix:** Use overflow-safe forms for $\kappa\ln(a/a_t) > 0$:
  - $(1-y)/(1+y) = -\tanh\!\left(\frac{\kappa}{2}\ln\frac{a}{a_t}\right)$
  - For $a > a_t$, let $u = (a_t/a)^\kappa \in (0,1]$ so `birth_rate` $= \kappa(x u^2 + u)/(1+u)^2$, `1 - F(a)` $= (1-x)u/(u+1)$, and `Gamma_acc` $= H\kappa(x u + 1)/((1-x)(u+1))$.

### 2.3 Uninitialized read & `0/0` in `background_functions()` on every non-accDM run

- **Locations:**
  - `source/background.c:422-425`
  - `source/input.c:6511-6527`
- **Issue:**
  `pba->kappa_acc` and `pba->a_t_acc` are never initialized in `input_default_params()`, yet `background_functions()` unconditionally evaluates `a_k = pow(a, pba->kappa_acc)`, `at_k = pow(a/pba->a_t_acc, pba->kappa_acc)`, and unused `ratio_k = a_k/at_k` on every call, including standard non-accDM runs.
- **Recommended fix:** Initialize `kappa_acc` and `a_t_acc` in `input_default_params()`, guard the `pow` computations with `if (pba->has_acc == _TRUE_)`, and remove unused `ratio_k`.

### 2.4 `Omega_m` / `omega_m` input silently gives the wrong $\Omega_m$

- **Location:** `source/input.c:3321-3328`
- **Issue:**
  `input_read_parameters_species()` excludes `pba->Omega0_ncdm[N_ncdm-1]` from `Omega0_ncdm_no_acc` before subtracting from `Omega_m_remaining`, citing the now-forbidden `Omega_acc_cdm` input.
  - **Reproduced:** Requesting `Omega_m = 0.31` with `f_acc = 0.2` silently produces `Omega0_m = 0.362353` (off by $+f_\text{acc}\Omega_\text{cdm}$).
  - Line 3326 also overwrote the standard `Omega_ncdm` error message to report `Omega_acc_cdm` even on non-accDM runs.
- **Recommended fix:** Reject `Omega_m`/`omega_m` when `has_acc == _TRUE_` (directing users to `omega_dm_tot`) or account for the daughter in the budget, and restore the original `Omega_ncdm` error message.

---

## 3. Evolver, Nonlinear, & Edge-Case Issues

### 3.1 `tools/evolver_rkdp45.c` numerical edge cases

- **Locations:** `tools/evolver_rkdp45.c:191-204`, `268-280`
- **Issues:**
  1. `hmin = 100.*DBL_MIN*fabs(t)` (line 198) uses `DBL_MIN` ($\sim 2.2\times 10^{-308}$) instead of `DBL_EPSILON` ($\sim 2.2\times 10^{-16}$) and ignores `minimum_variation`. If `h` shrinks below `DBL_EPSILON * fabs(t)`, `t + h == t` and the `while` loop can run indefinitely.
  2. Line 268 evaluates `pow(rtol/errmax, pow_grow)` without guarding `errmax == 0.`, producing `hnew = +inf` on zero-error steps.
  3. Lines 192 and 273: if a sampling time coincides exactly with a birth breakpoint (`x_sampling[idx] == tau_birth_break[j]`), `output()` is called twice for that `idx` (at the end of sub-interval $j-1$ and again at the start of sub-interval $j$, overwriting the stored source with the $k_0 = 0$ state).

### 3.2 HMcode inconsistency with `hmcode_fnu_excludes_acc` and negative `f_acc`

- **Locations:** `external/HMcode/hmcode.c:238-249`, `302-306`, `744`, `2375-2384`
- **Issues:**
  1. Because the daughter is stored as an `ncdm` species (`has_ncdm == _TRUE_`), CLASS's `P_cb` (`index_pk_cb`) excludes the daughter. Even when `hmcode_fnu_excludes_acc = yes`, HMcode still builds its halo model from `lnpk_l[index_pk_cb]` and sets `Omega0_m = Omega0_m - pba->Omega0_ncdm_tot` for `index_pk_cluster`, while scaling `window_nfw *= (1 - fnu)` and `hmcode_cbnu_ratio()` using the daughter-excluded `fnu`. This is internally inconsistent for a clustering daughter at non-negligible $f_\text{acc}$.
  2. With `accdm_allow_negative_f = yes`, `f_acc < 0`, and `hmcode_fnu_excludes_acc = no`, `phg->fnu` can become $\le 0$, causing `pow(fnu, -7./6.)` in `hmcode_cbnu_ratio()` to return `NaN` because the `class_test(phg->fnu <= 0.)` check is only inside `if (pfo->hmcode_fnu_excludes_acc == _TRUE_)`.

### 3.3 Other perturbation & background edge cases

- **`Gamma_acc` cap still active** (`source/background.c:631-638`): Despite commit `cd1ca157` ("drop the Gamma/H cap"), `Gamma_acc` is still capped at `100*H*kappa` for $1-a \lesssim 1/(100\kappa)$, and jumps discontinuously from `100*H*kappa` to `0` if $a > 1$ by roundoff.
- **Tensor modes unguarded and unadapted** (`source/perturbations.c:7985-8013`, `10913-10952`): `evolve_tensor_ncdm` evolves and sums all daughter `q`-bins without `born` weights or pre-production pinning, and `perturbations_init()` does not reject tensor modes when `has_acc == _TRUE_`.
- **`perturbations_print_variables()` (`k_output_values`) bugs** (`source/perturbations.c:9065-9135`, `9241-9268`):
  - Copies `ppw->delta_ncdm` etc. without checking `has_ncdm_sources` (reads uninitialized memory if e.g. `output = tCl` is run with `k_output_values`).
  - `w_p`, `w_theta`, `w_sigma` divide unaccumulated `0.0` numerators by sums missing `born` weights (`0` or `NaN`), and divides by `rho_ncdm_bg = 0` before the first birth.
  - Synchronous→Newtonian gauge transformation of `delta_ncdm` and `p_prime_over_rho_ncdm` (as well as the N-body gauge correction in `perturbations_sources()` at `source/perturbations.c:8540-8546`) omits the daughter's birth source terms.
- **Early-born daughter ICs** (`source/perturbations.c:6176-6193`): Relevant if $a_{\min} < a_\text{ini}$ (very small $\kappa$ or $a_t$): sets $\mathcal{F}_0 = f_0\delta_\text{dcdm}$ (neglecting the $-\frac{1}{3}(d\ln f_0/d\ln q)\delta_\text{dcdm}$ adiabatic evolution after birth) and $\mathcal{F}_1 = \mathcal{F}_0 qk\tau/(3\epsilon)$ (missing a factor $1/3$ from integrating $\mathcal{F}_0 \propto \tau^2$).
- **Curved-space factor $s_2$** (`source/perturbations.c:10581`): Pinned quadrupole `y[idx+2]` omits `s_l[2]` when $K \neq 0$.
- **Unprotected division in `delta_p_over_delta_rho_ncdm`** (`source/perturbations.c:7729`): `delta_p_ncdm / rho_delta_ncdm` divides by zero when `rho_delta_ncdm` crosses zero or when cubic-spline ringing makes `pvecback[rho_ncdm]` slightly nonzero before the first birth.

---

## 4. Cleanup / Dead Code

- **Vestigial fluid-approximation code:** Because `perturbations_init()` rejects `ncdm_fluid_approximation != ncdmfa_none` for accDM, the following parameters and code paths are unreachable for accDM:
  `ncdm_ceff2_mode`, `ncdm_ceff2_fs_amp`, `ncdm_ceff2_fs_A`, `ncdm_ceff2_eta_A`, `kappa_stiff`, `ncdm_ca2_den_tol`, `ncdm_fluid_trigger_rho_accDM_over_rho_dcdm`, `cfs_acc`, `switch_on_eq_delta_p_acc`, `switch_off_shear_acc`, `perturbations_ceff2_ncdm()`, `perturbations_acc_stiff_ratio()`, and `background_check_ca2_ncdm()` (the last still runs and prints `[accDM] ca2_ncdm went non-physical` warnings to `stderr` on valid exact-hierarchy runs).
- **Other leftovers:**
  - `Omega_acc_cdm` / `omega_acc_cdm` shooting targets in `include/input.h:206` and `source/input.c:539-585` (rejected before shooting).
  - `index_tp_delta_p_over_delta_rho_ncdm1` allocates and populates a `(tau_size × k_size × N_ncdm)` source array whenever `has_source_delta_ncdm` is true, but nothing reads it.
  - `background_ncdm_init()` (`source/background.c:1932-1972`) still executes the 32-step finite-difference derivative loop per `q`-bin for the accDM daughter and discards `df0dq` (leaving `dlnf0_dlnq_ncdm` uninitialized until `compute_dfdlnq_ncdm()`).
  - `eps_acc` (`source/input.c:396`) suffers catastrophic cancellation for $\eta \gtrsim 10^4$ (`u/(sqrt(u*u+u)+u)` is stable, and it is only used in dead mode-0/1 fluid code).
  - `background_output_titles()` / `background_output_data()` and `perturbations_print_variables()` append extra debug columns (`pseudo_p_ncdm`, `eta_prime`, `w_p`, `w_trial_1`, etc.) even on standard non-accDM runs.
  - Unconditional `printf("Warning: f_acc = ...")` in `source/input.c:2868-2870` ignores `input_verbose`, and validation failures inside `accdm_q_schedule` (`source/input.c:3185-3214`) leak `schedule_f_edges` / `schedule_q_sizes`.

---

## Suggested Priority Order

1. **Fix crashes and UB:** `has_acc && !has_ncdm`, large-$\kappa$ overflow in `birth_rate`/`Gamma_acc`/`compute_dfdlnq_ncdm`, uninitialized `kappa_acc`/`a_t_acc`, and `Omega_m` budget handling.
2. **Fix numerical accuracy bugs:** stage-1 `k1 = 0` birth-breakpoint kink, `evolver_rkdp45.c` (`hmin`, `errmax == 0`, duplicate breakpoint output), and the missing daughter birth term in `dp_dloga`.
3. **Address `acc_de_sink` perturbation physics:** quantify the $O(\eta f_\text{acc})$ Bianchi violation on CMB/ISW/lensing observables or replace/extend `acc_de_sink` with a perturbation-consistent sink.
4. **Resolve HMcode `fnu` vs `P_cb` consistency** (if using nonlinear spectra) and prune dead fluid-approximation code.
