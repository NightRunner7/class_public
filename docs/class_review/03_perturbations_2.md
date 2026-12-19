# Phase 1, session 2: perturbations — ur, ncdm, fluid approximations (master v3.4.1, 814ce59)

Read in full: ur and ncdm blocks of `perturbations_derivs` (exact hierarchy, UFA, NCDMFA), ur/ncdm parts of `perturbations_total_stress_energy`, ur/ncdm initial conditions (adiabatic and isocurvature, both gauges), the UFA and NCDMFA switch-on blocks in `perturbations_vector_init`, ncdm vector sizing, `perturbations_rsa_delta_and_theta` (ur part).

All tests in the scratchpad (`p2/`), master build. "Converged reference" = no fluid approximations, l_max = 150, tol_ncdm = 1e-5 (synchronous gauge).

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| P2-1 | **7** | **ur fluid approximation ignores `cvis2_ur`** (and radiation streaming ignores `ceff2_ur`/`cvis2_ur`). The UFA shear equation (l.10894–10917) has the standard 2/3(θ+…) source whatever `cvis2_ur` is, so it restores free-streaming anisotropic stress once it switches on; RSA sets δ_ur, θ_ur to free-streaming values. No input guard (`input.c:2552`). With `cvis2_ur = 0`, default approximations vs exact (l_max_ur = 60): **TT 1.6%, EE 2.0%, TE 0.9%, φφ 0.7%, P(k) 3.2%**; of that, UFA gives the C_ℓ bias and RSA adds 7e-4 TT / 0.9% P(k). That's ~5% of the physical cvis2 effect (35% in TT). Fix: multiply the UFA source by `three_cvis2_ur` (or disable UFA/RSA for ur when ceff2/cvis2 ≠ 1/3). | tested | no |
| P2-2 | **5** | **Newtonian gauge + ncdm: high-k CDM growth depends on the momentum discretisation.** δ_cdm(k = 10/Mpc, z = 0) vs synchronous ur: **+0.35%** with automatic sampling, **−0.41%** with a 100-bin trapezoid grid; synchronous gauge gives −3.5e-4 with either grid. Independent of ODE tolerance (1e-6 → 1e-8 no change), of l_max_ncdm (50 → 150 ~no change), and of mass (persists for m = 1e-5 eV, where the same neutrinos treated as ur agree with synchronous to 3e-4). The Newtonian Poisson constraint is violated by up to 0.6% at k = 10/Mpc during radiation domination (kτ ≈ 5–46), vs 1e-5 for ur. Effect on P(k) at k ≈ 10 h/Mpc: +0.4% (Σm = 0.06 eV), +0.6% (3×0.1 eV, fully converged); φφ up to 3e-3. **Root cause not yet identified**: the quadrature identity Σw q⁴f′ = −4Σw q³f holds to 6e-6, and the equations reduce analytically to the ur ones bin by bin. Open item. | tested | no (synchronous) |
| P2-3 | 4 | Newtonian gauge + heavy ncdm (1 keV WDM, 5% of DM): default `tol_perturbations_integration = 1e-5` is insufficient: EE 0.7%, TT 0.24%, P(k) 1.75% at k ≈ 11 h/Mpc vs converged; tolerance 1e-7 brings C_ℓ to 2e-4. Synchronous gauge is converged at the default. | tested | no |
| P2-4 | 4 | Newtonian-gauge UFA approximates −3(φ′+ψ′) by −6φ′ (documented), which ignores φ ≠ ψ from neutrino anisotropic stress. ΛCDM P(k) Newtonian vs synchronous: +0.12% at k = 5, +0.17% at k = 10 h/Mpc; vanishes with UFA off (6e-5). `ncdmfa_CLASS` uses the same `metric_ufa_class`. | tested | no |
| P2-5 | 4 | **Synchronous default momentum sampling is coarse**: `tol_ncdm_synchronous = 1e-3` (100× looser than Newtonian) → 5-point Laguerre rule; momentum identity off by 1.4e-3. P(k) vs converged: **−0.25% to −0.42%** (k = 0.1–10 h/Mpc) for 3×0.1 eV, −0.08% to −0.12% for 0.06 eV; φφ 3.6e-3 / 7e-4. Fixed by `tol_ncdm_synchronous = 1e-5`. | tested | **yes** — your 0.06 eV ν (strategy 0) gets ~−0.1% in P(k) |
| P2-6 | 3 | ncdm fluid approximation for warm DM (1 keV): P(k) +0.13% at k = 5, +0.42% at k = 11 h/Mpc vs exact (synchronous). Not from sampling or l_max. | tested | no (production has FA off) |
| P2-7 | 3 | Switching the ncdm fluid approximation off while keeping `l_max_ncdm = 17` (as accDM production does, globally): hierarchy truncation at late times gives P(k) −0.17% at 1, −0.25% at 2.7, −0.36% at 10 h/Mpc for a 0.06 eV ν; φφ 1.3e-3. `l_max_ncdm = 30` reduces the high-k error to −0.09%. Same for ur: UFA off with l_max_ur = 17 → −0.57% at k = 10. With default approximations on, P(k) is within 7e-4 of converged up to k = 10 h/Mpc. | tested | **yes** (configuration) |
| P2-8 | 2 | Curvature: ncdm closure lacks s_ℓ on Ψ_{ℓ−1} (ur and photon closures have it); NCDMFA Euler term has no s₂ while its shear source has one; UFA has no curvature terms ("TBC" comments). O(K/k²), sub-horizon only. | read | — |
| P2-9 | 1 | `l_max_ncdm`, `q_size_ncdm` (int*) allocated with `sizeof(double)` (l.4135): over-allocation, harmless. | read | same |
| T1 follow-up | — | Phase-0 bug T1 seen in practice: `tol_ncdm_newtonian = 1e-6` returns the same 11-point rule as 1e-5. | tested | — |

## Tests (summary)

- ur with c_vis² = 0 and c_eff² = c_vis² = 0.25, approximations on/off, l_max_ur 17/60.
- High-k P(k) to 20/Mpc for: 0.06 eV, 3×0.1 eV, 1 keV WDM (5% of DM) — synchronous/Newtonian, tol_ncdm 1e-3/1e-5, l_max_ncdm 17/60/150, fluid approximations on/off, ODE tolerance 1e-5/1e-7.
- Massless neutrinos as ur vs as ncdm (m = 1e-5 eV), both gauges, automatic vs 100-bin trapezoid momentum grids, single mode k = 10/Mpc.
- Newtonian Poisson constraint at k = 1, 5, 10/Mpc with and without massive neutrinos.

## Verified correct

Exact ncdm hierarchy vs Ma & Bertschinger (both gauges, with s_ℓ curvature factors); ncdm stress-energy integrals; NCDMFA continuity/Euler/shear vs CLASS IV (1104.2935), c_g² = c_a²; ur hierarchy including the generalised c_eff²/c_vis² terms (Hu 1998); UFA (MB, Hu, CLASS) forms; ncdm initial conditions Ψ_ℓ = −¼δ, −ε/(3qk)θ, −½σ, −¼F₃ × dlnf₀/dlnq — correct adiabatic δ in both relativistic (δ_ur) and non-relativistic (¾δ_ur) limits, and consistent with the linear Newtonian gauge transformation; UFA/NCDMFA switch-on values consistent with the stress-energy integrals. Synchronous gauge with ncdm is self-consistent to ≤ 5e-4 when sampling is converged.
