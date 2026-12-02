# Orbital Mechanics and Open-System Mass Flow — Native Investigations

Native-first OpenModelica investigations for two recurring classical-mechanics families:

1. **Changed and non-circular central-force orbits** (`Orbits.mo`): impulsive tangential velocity changes and completely inelastic orbital capture under inverse-square gravity.
2. **Open-system variable-mass mechanics** (`OpenMass.mo`): finite-duration vertical propulsion under constant gravity and motion-dependent mass accretion from a stationary or moving medium.

All models use pure Modelica (`MSL 4.1.0`, `PlanarMechanics 1.7.0`, and `Sollab.Visualizers.RodView`), with no modifications to `Sollab/`.

---

## 1. Reproducing Verification

From the repository root on the pinned Windows toolchain (OpenModelica `1.28.0-dev-2213`, OMPython `4.1.0`):

```powershell
& ..\assessments\m3-2026-12-02\tool-env\Scripts\python.exe experiments\orbits-massflow\verify.py
```

---

## 2. Family 1 — Changed and Non-Circular Orbits (`Orbits.mo`)

### Native Routes Evaluated

| Route | Components | Assessment |
|---|---|---|
| **Route A (Recommended): MSL 3-D MultiBody in the $xy$-plane** | `MultiBody.World(gravityType = PointGravity)` + `MultiBody.Parts.PointMass(stateSelect = StateSelect.always)` | Pure component composition: zero hand-written equations of motion and zero gravity signal glue; native central-body sphere, exact planar preservation (`max\|z\| = 0.00 m`), clean unit checking. |
| **Route B: `PlanarMechanics` + `WorldForce`** | `PlanarWorld(constantGravity = {0,0})` + `PlanarMechanics.Parts.Body` + `PlanarMechanics.Sources.WorldForce(resolveInFrame = world)` | Component-based EOM (`Parts.Body` integrates Newton's law) with inverse-square central-force signal glue feeding `WorldForce.force[1..2]` (`PlanarWorld` supports constant gravity only, and `PlanarWorldIn3D` samples 3-D gravity only once at the planar-world origin). Requires overriding default `resolveInFrame = frame_b`, triggers OMC unit-checker warnings (`N` vs. `J`) because `WorldForce.force[3]` mixes forces and torque, and exposes no potential $U = -\mu m/r$ for `energy_ledger`. |
| **Impulsive jumps (`when`/`reinit`) vs. two-phase chaining** | Single-run `reinit(v_0[1..2], ...)` vs. `InelasticCapturePhase1` $\to$ `InelasticCapturePhase2` | Single-run `when`/`reinit` is ideal for constant-mass velocity jumps (burns). Because `PointMass.m` is a fixed `parameter`, mass-changing encounters (`m1 + m2`) only work in one run via the weak equivalence principle (with explicit `m_active` / `E_dissipated` observables); two-phase chaining enforces true physical mass in both phases. |

### Verified Results (`dassl`, `Tolerance = 1e-10`)

- **Tangential prograde burn (`Orbits.TangentialBurnMultiBody` vs. `Orbits.TangentialBurnPlanar`):**
  - Parameters: $\mu = 16.0\ \mathrm{m^3/s^2}$, $R_{\text{central}} = 1.0\ \mathrm{m}$, initial circular radius $r_0 = 2.0\ \mathrm{m}$, prograde speed multiplier $\kappa = 1.25$ applied at $t_{\text{burn}} = T_0 / 2$.
  - Analytic post-burn elements: $a_+ = 32/7 \approx 4.571429\ \mathrm{m}$, $r_p = 2.0\ \mathrm{m}$, $r_a = 50/7 \approx 7.142857\ \mathrm{m}$, $e_+ = 0.5625$, $T_+ = 2\pi\sqrt{a_+^3/\mu} \approx 15.353160\ \mathrm{s}$.
  - MultiBody (`Route A`) over 3 full post-burn revolutions: $r_a$ error `1.95e-7 m`, $r_p$ error `2.62e-7 m`, $v_a$ error `1.58e-8 m/s`, Kepler period error `9.73e-7 s`, maximum 3-orbit apsis drift `3.10e-7 m`, specific energy drift `1.17e-7 J/kg`, specific angular momentum drift `4.11e-7 m^2/s`, `max|z| = 0.00 m`.
  - Route A vs. Route B agreement: `max|r_A - r_B| = 2.94e-12 m`.
  - For the Earth-scale SI run ($\mu = 3.986004418\times 10^{14}\ \mathrm{m^3/s^2}$, $r_0 = 7.0\times 10^6\ \mathrm{m}$, $\kappa = 1.25$), the native quarter-period burn occurs at `1457.129159 s` on the positive y-axis. The resulting apogee is `24,999,999.75 m` (relative error `9.90e-9`). The earlier run ignored the `t_burn` override and burned at `2914.258319 s`. Its apogee check verified orbital scale at the default phase because the apogee radius is invariant under rotation of the burn point.
  - Surface-impact guard ($\kappa = 0.55$, $r_p \approx 0.357 < R_{\text{central}} = 1.0$): terminates cleanly at $t = 3.011241\ \mathrm{s}$, $r = 1.000000\ \mathrm{m}$.
- **Inelastic orbital capture (`Orbits.InelasticCaptureMultiBody` and `Phase1`/`Phase2`):**
  - Parameters: $\mu = 25.0\ \mathrm{m^3/s^2}$, $R_{\text{central}} = 0.5\ \mathrm{m}$, $r_0 = 4.0\ \mathrm{m}$, orbiting $m_1 = 2.0\ \mathrm{kg}$ ($v_c = 2.5\ \mathrm{m/s}$), radial infaller $m_2 = 1.0\ \mathrm{kg}$ ($v_{\text{in}} = 3.0\ \mathrm{m/s}$).
  - Analytic post-capture elements: $\varepsilon_+ = -157/36 \approx -4.361111\ \mathrm{J/kg} < 0$, $h_+ = 20/3 \approx 6.666667\ \mathrm{m^2/s} \ne 0$, $a_+ = 450/157 \approx 2.866242\ \mathrm{m}$, $e_+ = \sqrt{769}/45 \approx 0.616241$, $r_p \approx 1.099946\ \mathrm{m}$, $r_a \approx 4.632538\ \mathrm{m}$, $T_+ \approx 6.097884\ \mathrm{s}$, $\Delta E_{\text{loss}} = 61/12 \approx 5.083333\ \mathrm{J}$.
  - Single-run `reinit`: $r_p$ error `9.37e-8 m`, $r_a$ error `7.56e-8 m`, period error `1.39e-7 s`, $\Delta E_{\text{loss}}$ error `2.28e-9 J`.
  - Two-phase chaining (`m2` released radially at $r = 6.0\ \mathrm{m}$): encounter separation `1.45e-9 m`, Phase 2 $r_p$ error `1.23e-7 m`, energy jump `5.08333334 J`.
  - Surface-truncation guard ($R_{\text{central}} = 1.2 > r_p$): terminates cleanly at $t = 1.612478\ \mathrm{s}$ before reaching periapsis (`n_peri = 0`).

### Visualization Findings

- `ModelicaServices.Animation` provides only `Shape`, `Surface`, and `Vector`; neither MSL nor `PlanarMechanics` offers a built-in trajectory trail primitive.
- **Osculating conic chord visualizer (`Orbits.OsculatingOrbitView`):** Computes the instantaneous bound Keplerian ellipse algebraically from `(r, v)` via the Laplace-Runge-Lenz vector and renders 48 `Sollab.Visualizers.RodView` chords (`noEvent`-guarded). Exports 50 native shapes + 1 velocity vector under `-d=visxml`, updates instantaneously across burn/capture events, and achieves **exact `animate = false` invariance (`max|dr| = 0.00 m`, identical 612 sample timestamps)**.
- **Discrete sampled breadcrumb trail (`Orbits.SampledTrailView`):** Recording trajectory history via `when sample(...)` injects time events that reset DASSL step control and **break `animate = false` invariance** (`max|dr| = 9.26e-7 m`, 672 vs. 612 samples). Prefer algebraic conic views for Keplerian orbits or post-processed MAT plotting for arbitrary paths.
- Always set `world.nominalLength = r0` and `world.gravitySphereDiameter = 2 * R_central` explicitly so 3-D camera framing matches the orbital scale.

---

## 3. Family 2 — Open-System Mass Flow (`OpenMass.mo`)

### Native Library Audit & Why Hand-Written Balance Equations Were Required

Every mechanical mass component in MSL `4.1.0` (`Translational.Components.Mass`, `Vehicle`, `MultiBody.Parts.Body`, `PointMass`) and `PlanarMechanics 1.7.0` (`Parts.Body`) declares `parameter SI.Mass m` (constant). **Open-system variable-mass mechanics therefore cannot be expressed by composing existing MSL or `PlanarMechanics` components without hand-written balance equations.**

Accordingly, the hand-written balance laws below are **not** presented as a recommended user authoring pattern; they are isolated inside a minimal prototype component (`OpenMass.OpenMass1D`, extending `Modelica.Mechanics.Translational.Interfaces.PartialRigid`) strictly to validate the exact equations needed to eliminate hand-written EOMs once promoted to a reusable library component.

**Explicit inventory of hand-written balance equations inside `OpenMass.OpenMass1D`:**

- Control-volume mass and momentum balances:
  - `v = der(s);`
  - `der(m) = q;`
  - `p = m * v;`
  - `der(p) = F_flange + m * g_axis + q * v_stream;`
- Open-system momentum/energy ledger integrals:
  - `der(P_stream) = q * v_stream;`, `der(J_grav) = m * g_axis;`, `der(J_flange) = F_flange;`
  - `der(E_conv) = q * (0.5 * v_stream^2 - g_axis * s);`, `der(E_int) = -0.5 * q * (v_stream - v)^2;`, `der(W_flange) = F_flange * v;`

Once encapsulated inside `OpenMass1D`, both `VerticalBurn1D` and `SweptAccretion1D` (as well as `VerticalBurnWithDrag1D` with a native MSL `Damper` on `flange_a`) are authored purely by component composition + signal glue (`q`, `v_stream`) + guards, with zero hand-written equations of motion. One unified sign convention covers **both** ejection ($q < 0$, where $E_{\text{int}} > 0$ is propulsive energy released) and accretion ($q > 0$, where $-E_{\text{int}} > 0$ is kinetic energy dissipated into collected matter), closing:

$$E_{\text{sys}}(t) - E_{\text{sys}}(0) = E_{\text{conv}}(t) + E_{\text{int}}(t) + W_{\text{flange}}(t), \qquad E_{\text{sys}} = \frac{1}{2} m v^2 - m g_{\text{axis}} s$$

### Verified Results (`dassl`, `Tolerance = 1e-10`)

- **Finite vertical burn and coast (`OpenMass.VerticalBurn1D`):**
  - Parameters: $m_0 = 600\ \mathrm{kg}$, $m_{\text{dry}} = 200\ \mathrm{kg}$, $\dot{m}_{\text{burn}} = 8.0\ \mathrm{kg/s}$, $v_{\text{rel}} = 1600\ \mathrm{m/s}$, $g = 9.81\ \mathrm{m/s^2}$.
  - Burnout at $t_b = 50.000000\ \mathrm{s}$, $m_b = 200.000000\ \mathrm{kg}$: $v_b = 1267.279661\ \mathrm{m/s}$ (rocket equation error `8.41e-7 m/s`), $y_b = 23793.0085\ \mathrm{m}$ (error `2.10e-5 m`), coasting apogee $t_{\text{ap}} = 179.182432\ \mathrm{s}$ (error `8.57e-8 s`), $y_{\text{ap}} = 105648.1430\ \mathrm{m}$ (error `8.76e-5 m`).
  - Momentum residual `3.93e-10 kg·m/s`; propulsive release $E_{\text{prop}} = 5.12\times 10^8\ \mathrm{J}$ (rel err `6.75e-15`); open-system energy residual relative to $E_{\text{prop}}$ is `6.72e-10`.
  - Sub-unit thrust-to-weight override ($\dot{m}_{\text{burn}} = 2.0$, $\text{TWR} = 0.54$): refused cleanly at initialization.
- **Native flange composability (`OpenMass.VerticalBurnWithDrag1D`):**
  - Attaching MSL `Translational.Components.Damper(d = 2.5)` to `vehicle.flange_a`: `max|W_flange + Q_drag| = 0.00e+00 J`, open-system energy residual `1.37e-10` relative.
- **Motion-dependent swept accretion (`OpenMass.SweptAccretion1D`, exact same `OpenMass1D`):**
  - Parameters: $m_0 = 2.0\ \mathrm{kg}$, $A = 0.05\ \mathrm{m^2}$, $\rho = 0.4\ \mathrm{kg/m^3}$, $v_0 = 20.0\ \mathrm{m/s}$.
  - Stationary medium ($v_{\text{medium}} = 0$): `max|x - x_exact| = 1.39e-7 m`, `max|m - m_exact| = 2.77e-9 kg`, `max|v - v_exact| = 2.25e-9 m/s`, `max|p - p0| = 0.00 kg·m/s`, `max|Q_diss - Q_exact| = 1.37e-6 J`, energy residual `1.33e-6 J`.
  - Moving medium ($v_{\text{medium}} = 5.0\ \mathrm{m/s}$): `max|x - x_exact| = 5.70e-8 m`, `max|m - m_exact| = 1.14e-9 kg`, energy residual `4.80e-7 J`.

---

## 4. Observed Limitations & Proposed Smallest Reusable Additions

### Current Limitations
1. **`sollab_analysis.energy_ledger` scope:** Refuses `Modelica.Mechanics.MultiBody.World` / `PointMass` (lacks $-GMm/r$ potential), refuses `PlanarMechanics.Sources.WorldForce`, refuses `OpenMass.OpenMass1D` (lacks boundary convected/internal energy flux terms), and refuses any conditional visualizer outside `Sollab.Visualizers.*`. Impulsive `reinit` events also require piecewise or jump-aware ledger accounting.
2. **No native variable-mass body** in MSL or `PlanarMechanics`, and no dynamic mass change inside a single `PointMass`.
3. **No native orbit-trail primitive** in `ModelicaServices.Animation`; discrete `when sample` trails perturb solver step control.

### Proposed Smallest Reusable Additions (Proposals Only)
1. **`Sollab.Visualizers.ConicOrbitView`:** Promote `OsculatingOrbitView` as a zero-event, `animate = false`-invariant Keplerian orbit path visualizer.
2. **`Sollab.Mechanics.OpenMass1D`:** Promote the single ~60-line `PartialRigid`-based control-volume component covering both ejection and accretion with native 1-D translational flanges and built-in momentum/energy flux observables.
3. **`tools/sollab_analysis.py` ledger extensions:**
   - Exempt `Modelica.Mechanics.MultiBody.Visualizers.*` from the conditional-physics gate.
   - Add `MultiBody.World(PointGravity)` + `MultiBody.Parts.PointMass` (`-mu*m/r` potential) and optional jump-split / per-phase checking for impulsive manoeuvres.
   - Add `Sollab.Mechanics.OpenMass1D` open-system accounting (`K + U_grav - E_conv - E_int`, letting connected MSL elements account for flange work/dissipation).
