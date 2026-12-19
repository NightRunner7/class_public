# accDM DE sink perturbations (option B) — Design Spec

**Status:** draft (2026-12-03), not approved. The equations below are a first derivation by Claude and
have not been checked; the decisions in "Open decisions" are the user's.

## Context

Option A of `2026-09-25-accdm-de-sink-design.md` (on by default since 2026-10-08) drains the daughters'
kick energy η·M per conversion from a homogeneous w = −1 component `rho_de_acc`. That restores background
energy conservation, but the sink has no perturbations, so the first-order leak

    Σ δQ = η aΓ_acc ρ_p δ_p          (ρ_p = rho_acc_cdm, δ_p = delta_dcdm)

remains. Measured so far:

- nb07 / nb28 (2026-10-09): drift Δ_h(a = 1) ≈ 6.6e-3 of max|h′| at f_acc = 0.1, η = 0.1, 60× the
  pre-injection floor; matches the Σ δQ prediction to 2.5–5% at k = 0.01–1/Mpc.
- Neon's review (`docs/accdm_implementation_review.md`, §1.1; not reproduced here): at m = 2e11 GeV,
  η = 0.5, f_acc = 0.2, κ = 6, a_t = 0.13, integrated over a ∈ [0.02, 0.5], the φ built from the (00)
  constraint and the φ′ from the (ij) equations disagree by 0.043 at k = 1e-4/Mpc (~7% of φ) and
  0.031 at k = 1e-2/Mpc; η′ is consistent.

Neon also points out why option A cannot simply be given a δρ_de: a w = −1 component has ρ + p = 0, so
it carries no momentum, and its momentum equation forces ∂_i δρ_de to equal the momentum it exchanges.
A sink that absorbs an inhomogeneous energy transfer therefore has to push on something.

## Goal

A perturbation-consistent sink: ∇_μ δT^μν_tot = 0 at first order in synchronous gauge, so that the
(00), (0i) and (ij) Einstein equations agree to the ΛCDM floor, behind a flag that leaves current
outputs bit-identical when off.

Out of scope: Newtonian gauge (refused for accDM), tensors, curvature, δΓ from a local trigger (see
"Assumptions"), chain reruns and emulator regeneration, interpreting the effect on C_ℓ / P(k).

## Options

| option | what | for | against |
|---|---|---|---|
| **B: interacting vacuum** | w = −1 sink with δV; its gradient pushes on parent + daughter | background unchanged (option A's J(a) kept); one new variable | needs a rule for who takes the momentum; daughter birth dipole needed |
| C: fluid sink, w_s > −1 | sink as a fluid with δ_s, θ_s, c_s² | carries its own momentum, no force on matter | changes the background (new ODE, new J); coupled-fluid large-scale instability near w = −1 (Valiviita, Majerotto & Maartens 2008, from memory — check) needs PPF-type handling; more parameters |
| D: keep option A | quantify the leak's effect on C_ℓ / P(k) and stop | no code | leaves the Einstein equations inconsistent at O(η f̃) |

The rest of this spec details option B.

## Model (option B)

Covariant statement, per conversion: parent of rest mass M → daughter of energy (1+η)M in the parent
rest frame; the extra ηM comes from the vacuum V.

- Parent: Q_p^μ = −Γ ρ_p u_p^μ + f^μ (decay removes energy and momentum at the same rate, so the parent
  velocity is unchanged by decay alone; f^μ is the extra force, purely spatial in the parent frame).
- Daughter: Q_d^μ = (1+η) Γ ρ_p u_p^μ + g^μ (born comoving with the parent; g^μ is the share of the
  vacuum force it takes, see D1).
- Vacuum: T^μ_ν = −V δ^μ_ν, so ∇_μ T^μ_ν = −∂_ν V ≡ Q_V,ν. Its energy equation fixes V; its momentum
  exchange is then −∂_i δV and is not free.
- Σ Q = 0.

Synchronous gauge, conformal time, CLASS units, Γ = `Gamma_acc` (Mpc⁻¹, physical rate):

**Sink density.** Background unchanged: V̄′ = −η aΓ ρ_p (option A). Perturbation:

    δV′ = −η aΓ ρ_p δ_p                                                    (1)

with δV(τ_ini) = 0 (aΓ ρ_p δ_p is negligible before the transition). Superhorizon δ_p ∝ k²τ², so
δV ∝ k². No (ρ+p)θ or shear contribution. In the Einstein sums: δρ_tot += δV, δp_tot −= δV.

**Momentum balance.** Summing the Euler equations, the vacuum's pressure gradient (δp_V = −δV) is a
force density −k²δV on matter (in the θ = i k·v convention of Ma & Bertschinger; sign to be checked).
Daughters born comoving carry (1+η)aΓρ_p θ_p of momentum per unit time, of which the parent's decay
supplies aΓρ_p θ_p. Conservation then requires the matter that receives the vacuum force to satisfy

    Σ_recipients (ρ+p)_i θ_i′ |_extra = −k² δV − η aΓ ρ_p θ_p               (2)

The second term is a drag: someone pays for the kicked daughters' extra momentum. It vanishes as long
as θ_p = 0, which is why option A never needed it.

**Parent Euler.** Current code: θ_p′ = −aHθ_p (+ metric_euler = 0). With the drag kept on the parent:

    θ_p′ = −aH θ_p − η aΓ θ_p + (parent share of −k²δV)/ρ_p                (3)

**Why the parent alone cannot take the vacuum force.** ρ_p → 0 once the parent has converted, but δV
stays (δV′ → 0, V does not dilute), so −k²δV/ρ_p diverges and θ_p leaves linear theory. The force has to
go (at least late) to the daughter. Default proposal (D1): give parent and daughter the same
acceleration, like an extra potential acting on accDM species only,

    k² ψ_V ≡ −k² δV / (ρ_p + ρ_d + p_d)                                    (4)

so θ_p′ gains +k²ψ_V and each daughter bin's dipole equation gains the same term a Newtonian-gauge ψ
would give (`- epsilon*metric_euler/(3*q*k)*dlnf0_dlnq` with metric_euler → k²ψ_V, sign as the code's
ψ term). The momentum taken by the daughter is then (ρ_d+p_d)k²ψ_V and Σ = −k²δV. ρ_d+p_d ∝ f_acc like
δV, so f_acc < 0 is fine; f_acc = 0 or η = 0 must skip the term (0/0).

## Daughter birth state with θ_p ≠ 0

The pinned state (perturbations.c ~10561) and Neon's jump conditions assume θ_p = 0:
F_0 = f0(δ_p − h′/(6aH)), F_1 = 0, F_2 = (2/15) f0 h-shear/(aH). With θ_p ≠ 0 the newborns move with the
parent.

- **Candidate dipole (bins behind the front).** A boosted isotropic source gives
  f(q, n̂) = f0(q − ε n̂·v_p), i.e. the Ma–Bertschinger adiabatic form

      F_1 = −f0 · ε/(3qk) · (dlnf0/dlnq) · θ_p                               (5)

  with `dlnf0_dlnq_ncdm` (exact, κ(1−y)/(1+y) − 3).
- **Front term.** With births at a moving front q_b(τ), the exact distribution is
  f0(q − ε n̂·v_p) Θ(q_b(τ) + ε n̂·v_p − q): the front itself is boosted. Expanding the Θ gives a shell
  ε n̂·v_p f0(q_b) δ(q − q_b) at the current front. Integrating by parts, the bulk term (5) summed over
  born bins equals (ρ_d + p_d)θ_p minus a boundary term ∝ f0(q_b) q_b³ ε_b θ_p, and the front shell
  cancels it. Relative to the bulk the boundary term is ~ d ln F/d ln a (order κ during the
  transition), so dropping the shell breaks momentum conservation at O(1) of the daughter momentum.
  Choices (D2):
  1. (5) per bin plus an explicit front-shell term in `rho_plus_p_theta` (and in δρ? check: the shell is
     pure dipole), with the born-weight ramp as the discrete front. Closest to the exact f.
  2. "Comoving bin" form F_1 = f0 θ_p (3ε² + q²)/(3kqε): each newborn bin carries its own
     (ρ_q + p_q) v_p, so the total momentum at birth is exact without a front term, but the momentum is
     spread over q differently from (5), which changes later free streaming.
  3. (5) without a front term: fails the momentum test, only as a check.
- **Monopole.** The −h′/(6aH) term is the metric part of the local expansion; check whether θ_p/(3aH)
  joins it (local expansion of the parent fluid is h′/2 + θ_p). Derive with the same δ-source +
  Θ-boundary method Neon used for the current states.
- Pinned (unborn) bins: F_1 tracks θ_p through (5) or the D2 choice; dy stays 0.
- Combine with the stage-1 fix (Neon §1.3): set newborn states in `perturbations_solve` at the
  breakpoint and test `tau < tau_birth_hi_acc` strictly, so derivs never writes into y.

## Assumptions

- δΓ = 0 in synchronous gauge: the transition happens at fixed proper time of comoving observers, as in
  the current code (no Γ term in δ_p′). θ_p ≠ 0 changes the parent's proper time only at second order.
- The vacuum force acts on accDM species only (parent + daughter). Giving it to CDM would break the
  synchronous gauge fixing (θ_cdm = 0); baryons and photons are excluded by choice.
- Option A's background, J(a) table and Ω_Λ closure are unchanged.

## Code changes (CLASS fork, `perturbations.c` unless noted)

| where | change |
|---|---|
| `input.c` | flag `acc_de_sink_perturbations` (default no; needs `acc_de_sink = yes`); write into `ppt` |
| `perturbations_vector_init` (~4204) | index `index_pt_delta_V_acc` (scalars, flag on), before the daughter block (which must end the vector) |
| `perturbations_initial_conditions` | δV = 0 |
| `perturbations_derivs` (~10145) | eq. (1) in a normalised variable (not δV/V̄: V̄ → 0 at a = 1; e.g. X = δV/(η f_acc ρ_cdm,0 a⁻³), X′ = 3aH X − aΓ (ρ_p a³/(f_acc ρ_cdm,0)) δ_p); θ_p from (3)–(4) |
| `perturbations_derivs` daughter dipole (~10590) | + ψ_V term (4) for born bins, synchronous branch |
| pinned state (~10561) / newborn init in `perturbations_solve` (~3335) | birth dipole per D2; monopole per the derivation |
| `perturbations_total_stress_energy` (~7518, ~7685) | δρ += δV, δp −= δV; front-shell momentum if D2 = 1; ρ_d + p_d for (4) |
| `perturbations_sources`, output titles (~3522, ~8473) | `delta_V_acc` column; δV not in δ_m / δ_cb |
| newborn-bin trimming | unchanged; the force term only touches live bins |

## Tests

1. Flag off: golden regression bit-identical.
2. Flag on with η → 0 or f_acc = 0: identical to flag off (δV ≡ 0, θ_p ≡ 0).
3. Conservation: nb07/nb28 drift Δ_h(a = 1) drops to the ΛCDM floor (8e-4 of max|h′| or the 1.1e-4
   pre-injection floor); Neon's φ test (dφ/dτ vs φ′ from (ij)) at k = 1e-4 and 1e-2/Mpc at the review's test point
   agrees to the ΛCDM level.
4. Momentum bookkeeping: d/dτ[a⁴(ρ_p θ_p + (ρ_d+p_d)θ_d)] against a⁴(k²δp_matter-terms − k²δV) from a
   diagnostic output, per D2 choice.
5. Linear-theory sanity over the mass / κ / a_t grid used in chains (incl. κ = 200, a_t = 0.09 and
   κ ≤ 20, a_t ≥ 1e-3): |θ_p|/k, |ψ_V| stay ≪ 1; δV ∝ k² superhorizon.
6. Cost: runtime vs flag off at 71 / 201 / 801 bins (the drag ηaΓ ~ ηκ aH may stiffen the system at
   large κ).

The C_ℓ / P(k) comparison against option A across masses is the user's analysis and decides whether
CONNECT training sets, emulators and chains need regenerating; it is not part of this implementation.

## Open decisions (user)

- **D0:** option B, C or D.
- **D1:** who takes the vacuum force: parent + daughter with a common acceleration (default, eq. 4), or
  another split; and whether the drag −ηaΓθ_p stays on the parent.
- **D2:** daughter birth dipole: (5) + front-shell term (default), comoving-bin form, or other.
- **D3:** keep δΓ = 0, or model a local trigger (separate spec).
- **D4:** fix Neon §1.3 (stage-1 pinning) in the same change (default yes; it touches the same code).
