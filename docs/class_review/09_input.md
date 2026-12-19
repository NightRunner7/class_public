# Phase 5: input (master v3.4.1, 814ce59)

Read in full: `input.c` (6379 lines): file/root handling, shooting (1-D Ridders, multi-D Newton, σ8/S8), all `input_read_parameters_*` readers, `input_write_info`, `input_default_params`.

Tests (`p15`):
- Default densities when only h changes.
- Round trips: θ_s ↔ h (defaults vs explicit ω's), σ8 and S8 ↔ A_s (incl. small P_k_max and massive ν), N_eff ↔ N_ur, Ω_dcdmdr ↔ Ω_ini_dcdm, Ω_m budget with ncdm.
- Unread parameters: a typo, `w0_fld` without Ω_Λ = 0.
- Integer vs double parsing.
- `external_Pk` without a command; an unknown gauge string; `sd_branching_approx` options; `output = Sd` alone; an HMcode feedback typo.
- A θ_s shooting failure.
- ASan on over-long and very short command-line arguments.

## Findings

| # | Sev. | Finding | Evidence | accDM |
|---|---|---|---|---|
| IN-1 | **6** | **The default ω_b and ω_cdm are stored as Ω_b, Ω_cdm at h = 0.6781, so changing h silently changes the physical densities.** `input_default_params` sets `Omega0_b = 0.0223828/h_default²` and `Omega0_cdm = 0.1201075/h_default²`, and nothing converts them when h, H0 or θ_s is given. explanatory.ini documents the defaults as "omega_b set to 0.02238280" and "omega_cdm set to 0.1201075". With only `h = 0.75`, the run has **ω_b = 0.02738 and ω_cdm = 0.1469 (+22%)**. With θ_s and default densities, shooting finds h = 0.678070 vs 0.678048 with the documented ω's. In a failed θ_s shooting the error blames "omega_b = 15.8", which the user never set. Fix: store default ω's and convert after h is known. | tested | no (chains pass ω_b and `omega_dm_tot`); check notebooks that set h alone |
| IN-2 | 5 | **Unread parameters are silently ignored by the C binary.** `input_write_info` lists them only if `write_warnings = yes`. A misspelled name (`omega_cmd`), or a valid name in the wrong context, gives bit-identical default output. Examples: `w0_fld = −0.9` without `Omega_Lambda = 0` (fluid parameters are read only if Ω_fld ≠ 0), and `tau_reio` with binned/many-tanh/interpolated reionisation (TH-4). classy errors on unread input (to be confirmed in phase 6), so pipelines are protected; command-line users are not. | tested | no (classy) |
| IN-3 | (T3) | **Phase-0 parser finding confirmed at input level, with a corrected example.** Doubles are read correctly (`l_max_scalars = 3e3` → 3000; the example in `01_tools.md` was wrong). *Integer* parameters (N_ncdm, `l_max_g`, `l_max_ncdm`, `ncdm_N_momentum_bins`, …) are truncated: `l_max_g = 1e2` → 1 (here caught by a later check; `5e1` → 5 would be silent). The severity stays as T3. | tested | yes (fork parser) |
| IN-4 | 3 | **The DM-annihilation sanity check uses obsolete units.** It rejects only efficiencies > 1e-4 and says "typical bounds are in the range of 1e-7 to 1e-6". Those are the old m³/s/kg values; the code works in m³/s/J, where the Planck bound is about 2e-24 (a factor c²). A user following the message passes values ~1e17 too large (phase 2: ndf15 failure at 1e-7). The check for the obsolete `annihilation` parameter (with the c² conversion note) is commented out, so old inis silently drop it (IN-2). | tested (phase 2) + read | no |
| IN-5 | 3 | **σ8/S8 shooting uses its own k_max** (`k_max_for_pk_sigma8_min/max`), so the run's reported σ8 differs from the input: −1.4e-4 at default P_k_max, and **0.744 for an input of 0.8** with P_k_max = 0.3 h/Mpc (FO-2). A_s is right; derived σ8 is inconsistent with the input. S8 with massive ν closes to 1.5e-4. | tested | no |
| IN-6 | 3 | **`output = Sd` alone (offered in explanatory.ini) fails** with "you asked for scalars … at least one non-zero scalar source type". Works as `tCl,Sd`. | tested | no |
| IN-7 | 3 | **Command-line handling.** An .ini path longer than `_ARGUMENT_LENGTH_MAX_` overflows a stack buffer (unchecked `strcpy` in `input_find_file`; ASan: stack-buffer-overflow WRITE of 1105 bytes). An argument shorter than 4 characters makes `strncpy(…, argv[i]+strlen−4, 4)` read before the string (not caught by ASan; UB). | tested (ASan) | yes (same code) |
| IN-8 | 2 | Option-parsing nits: <br>• `sd_branching_approx = soft_soft_cons` is unreachable: `strstr("soft_soft")` matches first, so outputs are identical to `soft_soft` (`sharp_sharp` does differ). <br>• An HMcode `feedback_model` typo silently uses the default (bit-identical). <br>• `Pk_ini_type = external_Pk` without `command` runs "external_Pk" as a shell command: the buffer still holds the previous string, so the intended "you omitted to write a command" test never fires. <br>• An unknown `gauge` prints `'(null)'` (missing printf argument, UB). <br>• `input_fzero_ridder` returns x₁/x₂ (doubles) as the status in the f = 0 branch, and `_FAILURE_` without a message in another. <br>• The `s_bias` message names a nonexistent replacement (`selection_magnitude_bias`). <br>• The curvaton/anticurvaton comments are swapped. <br>• `sd_PCA_size` out of range is silently set to 6. | tested / read | — |
| IN-9 | 1 | The default-model comment says the defaults give 100θ_s = 1.041783; they give 1.041798 (N_eff 3.044 instead of 3.046). The defaults store z_reio = 7.6711 although the comment quotes τ_reio. | tested | — |

## Verified correct

- **θ_s → h** hits the target to the printed precision (1.041783). The coarser thermodynamics table used during shooting costs < 5e-7.
- **Other shootings.** N_eff → N_ur is exact. Ω_dcdmdr → Ω_ini_dcdm runs. The Ω_m budget closes exactly with massive ν (0.31).
- **Input validation.** Duplicate parameters are refused, and so are conflicting pairs (h/H0, Ω/ω for every species, A_s variants, σ8/S8, z_reio/τ_reio, Gamma/tau_dcdm).
- **Logic.** The budget fill order (Λ → fluid → scf) is correct, and the shooting-failure path is deferred to the background module as intended.

## accDM

The fork's `input.c` is v3.3.0 plus accDM additions (`omega_dm_tot`, accDM parameters). Chains run through classy and pass ω_b, `omega_dm_tot` (which sets Ω_cdm explicitly) and H0, so IN-1 and IN-2 don't reach them. IN-3 (integer truncation) and IN-7 apply to the fork's .ini files as well. Worth a glance: notebooks or scripts that set h or H0 without ω_b/ω_cdm would silently run with the IN-1 densities.
