# Phase 2B — Composition-Seam Problem Specifications (CS1a, CS1b, CS1c, CS2)

**Status:** Normative, frozen for Phase 2B. Authored by Opus 5.5 (lead coordinator).
**Audience:** Neon (implementation) and Astra (independent derivation) work from **this exact text**.
Any ambiguity must be raised with the coordinator, who will resolve it by amending this file in a
new commit so both agents keep reading identical text. Do not resolve ambiguities privately.

This file states **physical problems only**. It deliberately contains no derived equations of
motion, no expected numbers and no well-posedness formulas. Those are to be established
independently and reconciled before any implementation result is compared against them.

---

## 0. Common conventions

- World frame: `x` to the right, `y` up, `z` out of the page. Angles and angular velocities are
  positive counter-clockwise about `+z`.
- Gravity: `g = 9.81 m/s²` along `−y` (PlanarMechanics `World` default).
- All motion is planar. All bodies are rigid. All ropes are massless, inextensible, ideal
  (no friction between rope and pulley, no bending stiffness) and must remain **taut**.
- All pulleys in this file are **fixed** (centre does not move), **massless** and have a
  **frictionless bearing**.
- "Hanging mass" means a point mass constrained by a frictionless **vertical guide** to move only
  vertically, directly below the point where the rope leaves the pulley.
- Coulomb friction between rigid surfaces: stuck if `|f| ≤ μs·N`; while slipping,
  `f = −μk·N·sign(v_rel)` with a velocity-independent `μk`. `N` is the actual normal reaction
  (it may vary in time unless the problem says otherwise).
- Every contact is **unilateral**: physically `N ≥ 0`. Separation/lift-off, rope slack, tipping,
  impacts and bodies leaving their supports are **out of scope** for simulation. The model must
  detect entry into any such regime and **terminate with an explicit refusal message**
  (fail closed); it must never continue silently in an unphysical regime.
- "Block" means a body that translates along its support without rotation; tipping is excluded
  by assumption (normal-load distribution under the block is not modelled; only the resultant
  `N` matters). The block's centre of mass and rope attachment point coincide (point `P`).

### Implementation rules (Neon)
- Compose only existing components: MSL 4.1.0 (`4.1.0+maint.om`), PlanarMechanics 1.7.0
  (`8cfd9191`) and the existing `Sollab` v0.1.0 package (`Sollab.Ropes.PlanarRope`,
  `Sollab.Geometry`, `Sollab.Visualizers`). **No new Sollab components** and **no hand-written
  equations of motion**. Permitted extra equations: diagnostics/observables (energy, heat,
  angles), `assert`/`terminate` guards, and signal glue between existing components (for
  example feeding a measured constraint force into an MSL friction element's normal-force
  input).
- `checkModel` balanced, zero warnings. Visualization via existing `Sollab.Visualizers`
  behind `animate` (`Evaluate = true`), as in Phase 2A.
- Routine development on OpenModelica `1.28.0-dev.2213`; dual-runtime (`1.27.1` + `1.28-dev`)
  qualification only at completion.

### Derivation rules (Astra; also applies to the coordinator's sealed derivation)
- Derive from this text and from first principles. Do not consult earlier Phase 2B proposals,
  discussions or assessment files, and do not read Neon's Phase 2B models or results until the
  derivation report is submitted and reconciled.
- Reading the source of MSL / PlanarMechanics / Sollab library components to understand their
  semantics **is** permitted and expected.

---

## CS1a — Rope-coupled Coulomb oscillator on a rough incline (rope parallel to incline)

**Purpose:** first bridge between 2-D `PlanarMechanics` + `PlanarRope` and 1-D stick/slip
friction, with a normal force that is constant by construction.

**Geometry**
- Fixed incline surface: the line through `O = (0, 0)` at angle `θ = 30°` above `+x`.
  Unit vectors: `e_s = (cos θ, sin θ)` (up the slope), `e_n = (−sin θ, cos θ)` (out of the surface).
- Block reference point `P = s·e_s + h·e_n`, `h = 0.10 m`; `s` is the block coordinate along the slope.
- Spring anchor `A = 0·e_s + h·e_n` (fixed).
- Pulley centre `C = s_C·e_s + (h − r_p)·e_n`, `s_C = 2.5 m`, radius `r_p = 0.05 m`.
  The rope leaves `P` parallel to `e_s`, passes **over** the pulley (clockwise wrap), and leaves
  the pulley vertically downward from its rightmost point `(C_x + r_p, C_y)` to the hanging mass.

**Bodies and elements**
- Block mass `m = 2.0 kg`.
- Hanging mass `M = 2.0 kg`.
- Linear massless spring along `e_s` between `A` and `P`: stiffness `k = 40 N/m`, natural length
  `s_free = 1.0 m` (force on block along `e_s` is `−k(s − s_free)`).
- Block–incline contact: `μs = 0.12`, `μk = 0.10`.

**Initial state (t = 0)**
- `s(0) = 0.85 m`, `ṡ(0) = 0`. Hanging mass at rest, with the vertical rope segment
  `1.00 m` long (hanging mass `1.00 m` below the pulley centre height). Rope length follows from
  this configuration.

**Run:** `0 ≤ t ≤ 6.0 s`.

**Required observables:** `s, ṡ, s̈`, rope tension `T`, normal force `N`, friction force `f`
(signed along `e_s`), friction mode (stuck / forward slip / backward slip), spring force,
hanging-mass height `y_M` and velocity, kinetic energy, gravitational PE, spring PE, cumulative
friction heat, total energy + heat, rope geometric length.

**Guards:** `T > 0` and `N > 0` throughout, otherwise refuse.

---

## CS1b — Oblique rope pull on a rough table: varying rope angle and load-dependent friction

**Purpose:** the rope angle changes with the block position, so the normal force depends on
the rope tension, which depends on the accelerations, which depend on friction, which depends
on the normal force. This is the dynamic-normal-force seam.

**Geometry**
- Fixed horizontal rough table surface `y = 0` (the block stays at `x < 0`).
- Block reference point `P = (x, h)`, `h = 0.05 m`.
- Pulley centre `C = (0, H)`, `H = 0.60 m`, radius `r_p = 0.05 m`. The rope runs from `P`
  straight to its tangent point on the pulley, passes **over** the top (clockwise wrap), and
  leaves vertically downward from the rightmost point `(r_p, H)` to the hanging mass.
- Define the rope-span angle `β` as the angle of the straight span (from `P` towards the pulley)
  above the `+x` axis, and `ℓ` as the straight span length.

**Bodies and elements**
- Block mass `m = 0.8 kg`; hanging mass `M = 1.0 kg`.
- Block–table contact: `μs = 0.5`, `μk = 0.4`, normal-load dependent as in §0.
- Contact is unilateral. If `N` reaches `0` the block would leave the table: **refuse**
  (lift-off flight is out of scope). If `T` reaches `0` the rope would go slack: **refuse**.

**Scenarios** (hanging-mass initial position: `1.00 m` below the pulley centre height; its
initial velocity is whatever the inextensible-rope constraint implies)
- **B1:** `x(0) = −1.2 m`, `ẋ(0) = 0`. Run `0 ≤ t ≤ 2.0 s` or until refusal.
- **B2:** `x(0) = −0.6 m`, `ẋ(0) = −1.5 m/s` (moving away from the pulley). Run `0 ≤ t ≤ 2.0 s`
  or until refusal.

**Required observables:** `x, ẋ, ẍ, β, ℓ`, `T`, `N`, `f`, friction mode, `y_M, ẏ_M, ÿ_M`,
energies, cumulative friction heat, rope geometric length, and (once reconciled, see CS1c) a
well-posedness indicator. Record every mode change, stop, refusal and the time at which it
occurs.

**Questions the independent derivations must answer**
1. The exact kinematic relation between the hanging mass's velocity and acceleration and the
   block's state (`x, ẋ, ẍ`), including any velocity-dependent terms.
2. Equations of motion in each friction mode; expressions for `T` and `N`.
3. Conditions under which the contact problem (unilateral normal contact with Coulomb friction)
   has a **unique** solution, for each sliding direction and for the stuck mode, including at
   mode transitions. Treat the normal contact as unilateral when deriving these conditions,
   even though the implementation will use a bilateral guide plus a refusal guard.
4. For B1 and B2: the sequence and times of events (slip onset/stop/stick/reversal/refusal),
   with states at those events, from an independent numerical integration.

---

## CS1c — Refusal of ill-posed (non-unique or inconsistent) contact states

**Purpose:** a model must not silently pick one branch when the contact problem has no unique
solution.

- Using the CS1b geometry, determine whether a state with `N > 0` and `T > 0` exists in which the
  contact problem of question 3 loses unique solvability, allowing `m`, `M`, `μs`, `μk`
  (up to `2.0`), `x` and `ẋ` to differ from the nominal values.
- If such a state is reachable along a trajectory from a consistent initial state, specify one
  such scenario. The implementation must then evaluate the reconciled well-posedness indicator
  during the simulation and **refuse** when it is violated.
- If no such state is reachable, give the proof. CS1c then reduces to showing that the guard
  logic is correct on its boundary.
- The indicator formula and the CS1c scenario are **fixed only after** the Astra/Opus derivations
  are reconciled; the coordinator will amend this file accordingly. Neon does not implement CS1c
  before that amendment.

---

## CS2 — Rolling cylinder on a moving plank, pulled by a rope over a fixed pulley

**Purpose:** carry the Phase 2A one-dimensional rolling/slip chain into a 2-D `PlanarMechanics`
frame tree that also contains a `PlanarRope`.

**Geometry**
- Floor `y = 0`, **frictionless**.
- Plank: length `L_p = 2.0 m`, thickness `t_p = 0.05 m`, translates horizontally only
  (no rotation, no vertical motion). `x_p` = plank centre `x`.
- Cylinder: uniform solid disc/cylinder, radius `R = 0.10 m`, axle at `(x_c, t_p + R)`;
  rotation angle `φ` and angular velocity `ω` (CCW positive). Relative position
  `s = x_c − x_p`. The contact point is directly below the axle.
- Slip velocity of the cylinder relative to the plank at the contact point:
  `u = (velocity of the cylinder's material contact point) − v_p`
  (derive its expression with the stated sign conventions).
- Rope attached at the axle centre, horizontal, to a pulley with centre
  `(2.0, t_p + R − r_p)`, `r_p = 0.05 m` (top of pulley at axle height), passing over it and
  hanging vertically from its rightmost point to the hanging mass.

**Bodies and elements**
- Plank mass `M_p = 3.0 kg`; cylinder mass `m_c = 2.0 kg`, `J = ½·m_c·R²`; hanging mass
  `m_h = 1.0 kg`.
- Cylinder–plank contact: `μs = 0.30`, `μk = 0.25`.

**Initial state (t = 0):** `x_p = 0`, `v_p = −1.0 m/s`; `s = −0.6 m`, `v_c = 0`, `ω = 0`;
hanging mass at rest, `1.00 m` below the pulley centre height.

**Scenarios**
- **C1:** run `0 ≤ t ≤ 0.8 s`.
- **C2:** run `0 ≤ t ≤ 2.0 s`. The contact point must remain on the plank,
  `|s| ≤ L_p/2`; when it would leave the plank, **refuse** (edge exit is out of scope).

**Required observables:** `x_p, v_p, x_c, v_c, s, ω, u`, friction force, friction mode, `T`,
`N`, `y_h`, energies, cumulative friction heat, total horizontal momentum of plank + cylinder
and the cumulative horizontal impulse delivered by the rope, slip-to-roll time `t_roll`, any
later re-slip time, and the refusal time in C2.

**Guards:** `T > 0`, `N > 0`, contact on plank.

---

## Comparison protocol and tolerances (fixed now, before any results exist)

- Oracles come from the reconciled independent derivations; implementation results are
  compared only after reconciliation.
- Event/refusal times: `|Δt| ≤ 1e-6 s` where the oracle is closed-form; `≤ 1e-5 s` where it
  comes from numerical integration.
- States at pre-registered checkpoints: relative error `≤ 1e-6` (absolute `≤ 1e-7` for values
  near zero).
- Energy accounting (KE + PE + heat): drift `≤ 1e-6 J`. Rope geometric length drift `≤ 1e-8 m`.
- A disagreement is resolved by locating its cause (spec, derivation, composition or solver),
  never by loosening a tolerance after the fact.

---

## Amendment 1 — reconciled CS1c definition and clarifications (coordinator, after Astra/Opus reconciliation)

Source: `assessments/phase2b-2026-12-02/RECONCILIATION-CS1-CS2.md` (outside the repository). Two
independent derivations (Astra; Opus, sealed beforehand) agree. Implementation results were not
used to reach any of the conclusions below.

### A1.1 Well-posedness indicator for CS1b (normative)
While the block slides in direction `j = sign(ẋ)`, with `c = cos β` and `b = sin β` of the
straight rope span:

    D = m + M·c·(c + j·μk·b)        [kg]

The contact problem (unilateral normal contact, Coulomb friction, taut rope) has a unique
positive-load solution only if `D > 0`. If `D ≤ 0`, a bilateral guide with `N > 0` and `T > 0`
can hide a second, equally valid lift-off solution, or the problem has no solution at all.
- Every CS1b model must check `D > 0` for the **active** sliding direction, both at
  initialization and throughout the simulation.
- When sliding with `D ≤ 0`, the model must **refuse**.
- At rest, the stick test and the onset logic apply; an onset can only occur in the pull
  direction, where `D > 0`.
- Proven: for the CS1b geometry with `μk ≤ 2`, a trajectory that starts in a unique, supported,
  taut state never reaches `D ≤ 0` before an `N → 0` or `T → 0` refusal. The guard must therefore
  not fire in B1 or B2. It is a structural safeguard and is not expected to fire on valid
  trajectories.

### A1.2 CS1c scenarios (normative)
- **CS1c-init (required).** CS1b geometry with `m = 0.2 kg`, `M = 1.0 kg`, `μs = μk = 2.0`,
  `x(0) = −0.6091218365521842 m`, `ẋ(0) = −0.1 m/s`. The hanging mass is 1.00 m below the pulley
  centre height, with its velocity given by the rope constraint. Here `D ≈ −0.3098 kg`, yet the
  bilateral solution has `N ≈ 0.15577 N` and `T ≈ 2.52923 N`, both positive. The model must
  **refuse at initialization**, with a message naming the well-posedness violation.
- **CS1c-singular (optional probe).** `m = 0.6 kg`, `M = 1.0 kg`, `μs = μk = 2.0`. Choose `x(0)`
  so that `cos β = 0.6` (ℓ = 0.725 m, x ≈ −0.475 m), with `ẋ(0) = −√(0.2·g·ℓ)/sin β`. At this
  point `D = 0` exactly, so the model must refuse at initialization.

### A1.3 Clarifications
- **Stick preference:** stuck whenever statically feasible, including equality `|f| = μs·N`
  (same as MSL PartialFriction, which unlocks only on strict exceedance).
- **Energies:** compare as changes from `t = 0`. The datum is world `y = 0`; the CS2 plank centre
  of mass is at half thickness.
- **Event-time forces:** compare one-sided limits (the pre- and post-event values), never values
  sampled exactly at the event.
