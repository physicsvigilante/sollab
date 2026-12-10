# Sollab Authoring Cookbook (Modelica + PlanarMechanics + OMEdit)

Concise reference for LLM agents and human authors composing physics models in Sollab with minimal round trips.

Quick-reference index of recurring authoring pitfalls, the one-line rule, and the section or tool to consult:

| Symptom / Pitfall | One-Line Rule | Section / Tool |
|---|---|---|
| Contact, release, bounce, friction, rolling or rough impact | Use the contact library: a geometry port + `UnilateralStop1D` or `CompliantStop1D` (+ MSL `Brake` on 2-D `tangent`, or built-in isotropic `mu` on `SphereSurfacePort`). No hand-written contact equations, latches or restart phases. | §12.1, §12.1b |
| Curved 2-D tracks, 3-D bowls, V-grooves & STL visuals | Use `PlanarCurvePort` (`Line2D`/`Circle2D`/`CubicSpline2D`), `SphereSurfacePort` (`Plane3D`/`Paraboloid3D`/`CircularArcFlank3D`) or `CircularVGroovePort3D` + `ParaboloidView`/`CircularVGrooveView`/`TrackMeshView`/`SphereView` (`tools/track_meshes.py`). On compliant multi-feature joins, size `delta_max < gEntry << R`. | §12.1b |
| Knobs the investigator will vary | Declare `parameter Real x(min=…, max=…, unit="…") = … "description"` at top level; `tools/param_panel.py` turns them into sliders. | §1 |
| See, steer and explore the animation (LLM and investigator) | Launch with `tools/omedit-bridge/launch-omedit-1.28-dev.ps1 -Bridge`; `animation_open`, `animation_frame`, `animation_follow`, `animation_preview`, `animation_resimulate` (sollab-animation MCP, 3031). | §1 |
| Build fails with "No viable alternative near token: <Type>" | A reserved word is used as a name (most often a component called `block`); rename it. `native_run` prints this hint. | §2 |
| Guessed connector or parameter name (`Fixed.frame`, `Body.v`, `Revolute.z`, `constantGravity`, reserved `block`) | Query `getComponents`/`list` before connecting; modify `PlanarWorld.constantGravity`, never `g`, and never name a component `block`. | §2 |
| `-override` silently ignored (dependent parameter or `stopTime`) | Keep swept parameters on literal defaults; pass `-stopTime`/`-stepSize` as CLI flags; enforce `require_overrides_applied` + `require_effective_overrides` via [`native_run.py`](../tools/native_run.py). | §1, §5, §12 |
| `when`-equation conditional `terminate` or `assert` fails/ignored on OMC 1.27.1 | Use an `algorithm` `when` block for conditional `terminate`; latch a `discrete Boolean` inside `when` and place `assert` outside `when`. | §2, §7.1 |
| Solver picks wrong geometric root (`+L`, rail `−2 m`, reflected ladder, reverse tangent) | Seed every shared angle/position alias (including `Body.phi`) and assert the solved signed pose or length in `initial equation`. | §3, §7.2 |
| Brief grazing or shelf crossing missed between steps | Repeat with halved `stepSize` (e.g., `0.52 ms` apex window straddled at `1e-3 s`, caught at `1e-4 s`). | §7.2, §12 |
| `Brake` enters `mode == Free` at `N <= 0` while `Prismatic` holds tension | Use [`Sollab.Mechanics.GuideFriction`](../Sollab/Mechanics/GuideFriction.mo) for planar guides (live normal + fail-closed `N <= 0` refusal by default); if wiring `Brake` manually, guard `N > 0` at init and runtime. Always derive and guard Painlevé `D > 0` when friction feeds back into `N`. | §7.1 |
| `Brake` mode reads `stuck` at zero-speed slipping release | Check signed acceleration and friction on the first resolved post-release samples rather than `mode` at `t = 0`. | §7.1 |
| One-way radial `Prismatic`+`Brake` latch used on a tether (fallback) | Prefer `PointCirclePort`/`PlanarRope` length port + `UnilateralStop1D`. The latch is one-shot support release only; use `not pre(released)` and a fail-closed `r <= L` guard, or use `ElastoGap`/§14 phases for re-tensioning strings. | §12, §14 |
| Rigid capture omits intrinsic attachment inertias | Compute composite $I_{\mathrm{CM}} = \sum[I_i + m_i\|\mathbf{r}_i - \mathbf{r}_{\mathrm{CM}}\|^2]$ with [`composite_body`](../tools/event_balance.py) from the declared `Body` list. | §12, §14 |
| Wrong per-body power despite closed total energy | Dot force with material-point velocity $\mathbf{v}_{\mathrm{CM}} + \boldsymbol{\omega}\times\mathbf{r}$ plus $\tau\omega$ for couples. | §10 |
| `PlanarMechanics.Parts.Spring` gives wrong rotated force | It is world-Cartesian (`c_x`, `c_y`); compose `Revolute`+`Prismatic`+MSL `Spring` for a rotating radial spring. | §2 |
| `der(atan2)` returns `0` when `x` crosses `0` (OMC `#18553`) | Use a continuous lifted angle `der(theta) = ...` with `StateSelect.always`, never raw `atan2` inside a differentiated constraint. | §2 |
| OpenModelica DLL error `0xC0000135` running `.exe` directly on Windows | Run via `native_toolchain.environment()` (used by [`native_run.py`](../tools/native_run.py)) or the generated `.bat` launcher. | §2 |
| `HeatCapacitor.T` drift (`~1.5 µJ`) or `animateKinematicSpin` drift | Use `Tolerance = 1e-10..1e-11` (keep default `nominal`) and keep `animateKinematicSpin = false` by default. | §7.2 |
| Simulator status bar shows requested horizon, not event stop | Always inspect actual `stop_reason`, final `time`, and latched flags (parsed by `extract_stop_reason` / `bracket` in [`native_run.py`](../tools/native_run.py)). | §5 |
| Electrical loop singular, switch dissipates, or `LossPower` vs `lossPower` double-counted | Ground every isolated circuit with `Analog.Basic.Ground`; set `IdealTwoWaySwitch(Ron=0, Goff=0)` for ideal switching; electrical dissipators expose uppercase `LossPower` and `energy_ledger` counts them only when `useHeatPort=false`. | §10, §16 |
| Compliant rigid-stop surrogate rebounds, or `R = 0` fails initialization | Vary dimensionless stiffness, damping, prestress and target contact law (`1000:1` is one tested witness, not a universal rule); sweep `R -> 0+` or give consistent initial states after Pantelides index reduction. | §16 |
| `IdealGasCylinder` energy budget off by `p_amb * dV` | Flanges carry gauge force `A*(p - p_amb)` while internal energy uses `-p*dV`, so include `U + p_amb*V` in the gas store (handled automatically by `energy_ledger`). | §10, §17 |
| `PhaseChangeBody` underdetermined at plateau or spurious `f_liq` bound log | Initialize `H(start = ..., fixed = true)` explicitly (temperature alone cannot select a plateau fraction); `Sollab.Thermo.PhaseChangeBody` saturates `f_liq` event-free in `[0, 1]`. | §17 |
| Submerged prism penetrates tank floor, pops out of water, or omits buoyant potential | Use `Sollab.Fluids.SubmergedBody1D` (prism aligned with effective vertical; `guardFloor`/`guardEmergence` are refusals, not contact laws; no drag/added mass/sloshing/rotation); `energy_ledger` counts its $C^1$ buoyant potential $U_b(z)$. | §10, §17 |
| Component arrays or `for`-loop connects rejected by audit / ledger | Use integer-typed array bounds (`Evaluate = true`), pure `connect(...)` `for`-loops with literal/parameter bounds, and `each` start/fixed modifiers; `energy_ledger` expands listed-class arrays and refuses unresolved or partial ranges. | §10, §17 |
| Unconstrained chain / periodic ring zero mode trips `spectral_point` or `spectrum()` | Declare justified neutral state names via `spectral_point(..., neutral=(...), neutral_count=...)` (undeclared near-zero modes mark the point indeterminate). A 2×2 rigid-body Jordan block at $\lambda=0$ splits by $O(\sqrt{\varepsilon_{\text{mach}}\|A\|})$; set `zero_tol` above $\sqrt{\varepsilon_{\text{mach}}\|A\|}$ ($\ll \omega_1$). `spectrum()` scales its eigenpair residual check by $\|A\|$. | §8, §17 |
| One-sided regime boundary (e.g. diatomic gap $|\omega_1-\omega_2|\to 0$ at $m_2/m_1=1$) fails `bracket`/`locate` | An unsigned nonnegative metric cannot change sign across its touch-point; either locate a one-sided threshold (`gap <= eps`) on $[1, r_{\text{hi}}]$ or lift the cusp with eigenvector mode-character labeling ($\omega_{\text{sub1}}-\omega_{\text{sub2}}$) to cross zero cleanly. | §8, §17 |
| Slider-crank or multi-domain engine leaves open branch or flips bath sign | Seed every passive loop joint (`crankPin`, `wristPin`, `rail`, `slider`) from closed-form open-branch expressions of top-level `(theta0, omega0)`, assert `rail.s > r*cos(phi)`, and verify bath signs (`-hotBath.port.Q_flow` in, `+coldBath.port.Q_flow` out). | §3, §16, §17 |
| Ledger or verification check fails at ~1e-6 of a large throughput (or arbitrary `1e-9` absolute tolerance) | State verification tolerances (`energy_tol`, force/kinematic checks) relative to physical scale (energy throughput, force scale), around `1e-8` to `1e-7` of it, not as absolute `1e-9` values. Give small states an explicit `nominal` (as `IdealGasCylinder.V` and `u` now have) or tighten `Tolerance`. | §5, §10, §17 |
| `System too big. Use compiler flag --maxSizeLinearization` on a long chain | OMC refuses to linearize more than 500 states by default. The flag must be set **before the build**, so `open_model(name, files, workdir, flags=("--maxSizeLinearization=2000",))`. Setting it after the build has no effect. `operating_point` names this fix when it detects the limit. | §8, §17 |
| `PlanarMechanics` gravity override silently ignored (`world` instead of `planarWorld`) | Name the inner world `planarWorld` (`inner PlanarMechanics.PlanarWorld planarWorld;`), not `world`; `build_models` refuses any OMC auto-generated inner declaration. | §2, [`native_run.py`](../tools/native_run.py) |
| Runtime-swept `MultiBody.Parts.FixedRotation` angle stays frozen under `-override` | Replace `FixedRotation` with a locked `MultiBody.Joints.Revolute(useAxisFlange = true)` + `Rotational.Components.Fixed(phi0 = ...)` or rebuild per value, and assert a dependent geometric witness at `t0` via `NativeBuild.run(..., witness = ...)`. | §5, §7.1, [`native_run.py`](../tools/native_run.py) |
| `Sollab.Visualizers.BoxView.phi` over-determines model when set in `equation` | `BoxView.phi` carries a default binding `= 0.0` (unlike unbound `x`, `y`); bind `phi` via component modifier `BoxView v(x=..., y=..., phi=...)`, never in an `equation` section. | §4, [`BoxView.mo`](../Sollab/Visualizers/BoxView.mo) |

---

## 1. Default Authoring & Animation Loop (Active Desktop: OMEdit 1.28-dev)

1. **Author directly as plain `.mo` source (2 MCP calls on `http://127.0.0.1:3001/mcp`):**
   - `createClass(className="<Model>")` → `setSourceCode(className="<Model>", code=...)`.
   - Save the `.mo` file to disk for reproducibility. Omit `Placement`/`Line` diagram annotations unless a 2D schematic is specifically requested.
   - Use `getModelInstance` / `getClassNames` / `listComponentParameters` for unfamiliar library classes instead of guessing parameter names.
2. **Validate & check:** Call `checkModel` and `simulate`; inspect `_res.mat` (via `getSimulationResultPath`) for energy, momentum, constraint, and admissibility checks.
3. **Start OMEdit with the animation bridge (once per session):**

   ```powershell
   tools\omedit-bridge\launch-omedit-1.28-dev.ps1 -Bridge [-Smooth]
   ```

   This is the same OMEdit, with the bridge plugin loaded (nothing is installed). It also starts the `sollab-animation` MCP server on `http://127.0.0.1:3031/mcp`, next to OMEdit's own on 3001. Build the plugin once with `python tools/omedit-bridge/build.py`. Details: `tools/omedit-bridge/README.md`.
4. **Animate:** the model needs `annotation(__OpenModelica_commandLineOptions = "-d=visxml")` so that its 3D scene is exported. Then use `animation_open(className)` on the simulated result, or OMEdit's **Simulate with Animation**. The LLM and the investigator then share one native view:
   - `animation_frame`: the rendered picture, optionally at a given time;
   - `animation_control`: time, play, speed;
   - `animation_camera`: views, orbit, zoom, exact pose;
   - `animation_follow`: the camera's reference frame: stationary, translating with a body or a point (e.g. the centre of mass), or co-rotating with a body (`angle = "ring.phi"` for a planar body, `rotate = true` for an object's own rotation); the panel offers the same as Frame and Target;
   - `animation_visibility`: hide or show objects by Modelica name.
5. **Change parameters without recompiling.** Expose top-level scalar `parameter`s **without** `Evaluate = true` or structural array dependencies, and bind both physics and visual dimensions to them. Then choose:
   - `animation_resimulate(className, variables)`: OMEdit's exact `resimulate`. The Variable Browser, plots and animation agree, and the view keeps its time, play state, camera, follow and hidden objects.
   - `animation_preview(className, variables)`: a genuine headless run of the compiled model, shown in place in about 0.1–0.2 s on ordinary models. It is labelled **PREVIEW**; the Variable Browser stays at the baseline. Return with `animation_case(case="baseline")`, or apply the value with `animation_resimulate`.
   - `animation_cases` / `animation_case`: precomputed genuine cases (compact storage, one set per model, labelled **CASE**), for heavy models.
   - **Rule:** a PREVIEW or CASE label means the Variable Browser and plots do not describe the picture. Read values from the shown result, or apply them.
   - **Duration:** to change `StopTime` without recompiling, the compiled executable takes `-stopTime=<val>` and `-stepSize=<val>` (`-override=stopTime=...` is ignored). In OMEdit, use Simulation Setup.

---

### Knobs for interactive exploration

Declare each top-level knob the investigator will vary with its range, unit and description, and keep geometry in PlanarMechanics so it stays adjustable without rebuilding:

```modelica
parameter Real thetaDeg(min = 35, max = 80, unit = "deg") = 60 "Ramp angle";
parameter Integer n(min = 1, max = 4) = 2 "Number of balls";   // structural: needs a rebuild
```

With the model simulated once, `python tools/param_panel.py [Model]` opens a panel built from these declarations, with no per-model code:
- **Sliders:** each re-simulatable knob gets a slider (a number field where no range is declared). Calculated (final or derived) parameters are not offered.
- **Modes:**
  - **Live:** exact `resimulate` on release.
  - **Preview:** genuine headless previews while dragging, exact on release.
  - **Cached:** precomputed cases, for heavy models.
- **Structural knobs:** a bounded literal `Integer`/`Real` that OMEdit cannot re-simulate (an array size, say) gets a control and a **Rebuild** button. This edits OMEdit's copy of the model (save it there to keep it), recompiles, and restores time, play state, camera, follow, hidden objects and the applied values. An out-of-range value is refused before anything changes; a failed rebuild restores the model source and the previous animation. Other declared Real knobs that OMEdit cannot re-simulate are listed as needing a rebuild.
- **Camera:** stationary, follow an object, or follow a point variable such as `com`.
- **Without the bridge:** the panel falls back to OMEdit's plain `resimulate`.

## 2. Proven `PlanarMechanics 1.7.0` + MSL 4.1.0 Idioms & Gotchas

**Never name anything `block`** (or `model`, `class`, `type`, `record`, `connector`, `function`, `package`, `end`). OMC reports it as "No viable alternative near token: <the type before it>" and never says "reserved"; this caused most first-build failures in the pilots. Call the body `box` or `payload`.

**Inspect before connecting.** Before you use a library class you have not used in this session, query its interface in omc: `getComponents(PlanarMechanics.Parts.Fixed)` lists the connectors and parameters declared in that class. For `Fixed` these are `r`, `phi` and `frame`. `list(PlanarMechanics.Parts.Fixed)` prints its source, including any `extends` clauses, and inherited components come from those base classes. Connect only connector names that appear there, and modify only parameters that appear there. In the [authoring pilot](AUTHORING-PILOT.md), every first-attempt failure was a guessed connector name or modifier, and no first-attempt failure was a physics error.

**Running a built model directly on Windows.** A generated simulation executable needs the OpenModelica runtime DLLs. Without them it exits before initialization, for example with code `-1073741515` (`0xC0000135`). Either run the `.bat` launcher that OMC generates next to the executable, or prepend `%OPENMODELICAHOME%\bin`, `lib\omc`, `tools\msys\ucrt64\bin` and `tools\msys\mingw64\bin` to `PATH`, which is what `tools/native_toolchain.environment()` does.

| Pattern / Pitfall | Rule to Follow |
|---|---|
| **`PlanarWorld` instance name & gravity** | Name the inner world **`planarWorld`** (`inner PlanarMechanics.PlanarWorld planarWorld;`), never `world` (otherwise OMC auto-generates a default `planarWorld` that silently ignores gravity overrides; `native_run.build_models` refuses auto-generated inner declarations). `PlanarWorld.g` is a variable bound to `constantGravity`: modify **`constantGravity = {0, -9.81}`**, never `g = ...`. |
| **Open rigid frames (`PartialTwoFrames`)** | `PlanarMechanics.Interfaces.PartialTwoFrames` asserts `cardinality(frame_b) > 0`. To draw rigid triangles/wedges/spokes without closing an overconstrained kinematic loop, build an open tree of `FixedTranslation` rods and terminate free `frame_b` ends with `PlanarMechanics.Parts.Body(m = 0, I = 0)`. |
| **Cartesian vs. radial springs** | `PlanarMechanics.Parts.Spring` applies world-aligned forces with `c_x` and `c_y`. Set `s_relx0` for the x-axis rest displacement. The pinned 1.7.0 class declares `c_phi` and sets both frame torques to zero. Use an MSL rotational spring when the connection needs torsional stiffness. Use this Cartesian law for horizontal springs and fixed-angle guides. For a rotating radial spring, compose a `Revolute`, a `Prismatic(useFlange = true)` and an MSL `Translational.Components.Spring`. Add a second `Revolute` at the far end if both bodies rotate independently. |
| **Rolling without slipping on a moving surface** | **Preferred:** `CircleLinePort` (flat) or `CircleCirclePort` (curved, inside or outside) + `UnilateralStop1D` + `Brake` (stick = rolling; slip and lift-off included; textbook ideal rolling = `cgeo = 1e4`; §12.1). Fallback for a bilateral roller: `PlanarMechanics.Joints.IdealRolling` and `DryFrictionBasedRolling` roll only on the fixed world x-axis (`y = R`). For rolling on a moving plank, compose `Prismatic(useFlange = true)` + `Revolute(useFlange = true)` + `Modelica.Mechanics.Rotational.Components.IdealGearR2T(ratio = -1 / R)` (leave the dependent revolute's `phi.fixed`/`w.fixed` unset). Always add **finite-surface exit** (`when {s <= 0, s >= L_plank} then terminate(...); end when;`) and **contact admissibility** checks (`N > 0`, `mu_s * N - |f| >= 0`). |
| **Closed planar loops (4-bar, crank-slider)** | Set `stateSelect = StateSelect.always` on the driven crank `Revolute` and supply consistent `phi.start` guesses on passive joints. |
| **MSL 4.1.0 electrical drive** | Use `Modelica.Electrical.Analog.Basic.RotationalEMF` (not `Basic.EMF`) connected to a `Revolute(useFlange = true)` flange. |
| **Auto-solving initial invariants (`L0`)** | Declare `parameter SI.Length L0(fixed = false);` and impose `L_total = L0;` in `equation` — **never** duplicate `L0 = L_total` in `initial equation` (causes a singular 2×2 init matrix), and never duplicate the geometry in a separate `computeLength(...)` function. Leave one dependent velocity `fixed = false` (and one position `fixed = false` when `L0` is prescribed explicitly). |
| **OpenModelica `der(atan2)` compiler bug** | In OMC `1.28.0-dev` Old Backend (`Differentiate.mo:2111-2121`, upstream [OpenModelica#18553](https://github.com/OpenModelica/OpenModelica/issues/18553)), `der(atan2(y, x))` silently evaluates to `0` whenever `x(t)` crosses `0` with `dx/dt != 0` and `y != 0`. Never put raw `atan2` inside a differentiated constraint; use a continuous angle lift (`der(theta) = (x*der(y) - y*der(x))/(x^2 + y^2)`) or explicit `annotation(derivative = ...)`. |
| **Structural branches & `Evaluate = true`** | Any `Boolean`/`Integer` parameter that changes which equations are active (or array sizes / route signs) must carry `annotation(Evaluate = true)` so Pantelides does not create a dynamic structural singularity. |
| **Fail-closed `when` assertions on OMC 1.27.1** | On OpenModelica `1.27.1`, `assert(false, ...)` placed *only* inside a `when` clause can be ignored during event-search retries (`Found event, previous asserts are ignored.`). Always latch a `discrete Boolean exited(start=false, fixed=true)` inside `when` and place `assert(not exited, ...)` outside `when`. |
| **`PlanarRope` state selection on moving carriers** | Keep `stateSelect = StateSelect.always` on continuous angle lifts (`wrap[k]`), and avoid setting `StateSelect.always` on all bodies coupled by a rope constraint (leave one dependent joint/body at `StateSelect.default` or `avoid` so Pantelides can eliminate it cleanly). |
| **`PlanarRope` same-plane admissibility & exemptions** | By default all pulleys share `pulleyPlane = fill(1, nPulleys)` and `PlanarRope` enforces same-plane pulley disk separation and nonincident span-to-pulley clearance. For intentional 2D projections of axially offset/coaxial sheaves, assign distinct `pulleyPlane` IDs (e.g., `pulleyPlane = {1, 2}`). When `frame_start` or `frame_end` attaches directly to a nonincident pulley's hub (e.g., `ThreeMovablePulley`), set `startMountPulley = k` or `endMountPulley = k` to exempt only that endpoint span against pulley `k`. |
| **Auto-`L0` vs. fixed-length (`L_fixed`) sweeps** | Under default `useInitialLength = true`, warm `-override` / `resimulate` changes to `R[k]` or initial positions keep the `t = 0` pose fixed and recompute `L0`. To keep material rope length constant across sweeps, set `useInitialLength = false`, specify `L_fixed`, and leave one coupled position coordinate `fixed = false` with a close `start` guess. |
| **`Advanced.Shape` origin convention (`box`, `sphere`, `cylinder`, ...)** | Every non-CAD `Advanced.Shape` primitive (`box`, `sphere`, `cylinder`, `cone`, `pipe`, `pipecylinder`, `spring`) extends along `+lengthDirection` from **`0` to `length`** and is centered along `widthDirection` and `heightDirection` (MSL `Shape.png`, `Parts.Body.mo`, OpenModelica `Quick3DScene.cpp`). Thus its rendered center is **`r + T'*r_shape + (length/2)*e_l`**. To center a `"sphere"` of diameter `2*R` at `p`, set **`r = p - R*e_l`** (or `r_shape = {-R, 0, 0}` in frame `R`); for an unrotated `"box"` (`lengthDirection = {1,0,0}`, `widthDirection = {0,1,0}`), `r` is the center of the left face and the top face is `r[2] + width/2` (so hang from `yTop` with `r = {x - length/2, yTop - width/2, 0}`). External CAD/STL shapes (`modelica://...`) are NOT shifted by `length/2`. |
| **`PlanarMechanics` connector & signal names (`Fixed.frame`, `Body.v/a`, `Revolute.z`)** | `PlanarMechanics.Parts.Fixed` names its single connector **`frame`** (unlike `MultiBody.World.frame_b`) and has no `animate` modifier;  `Parts.Body` exposes COM velocity/acceleration as **`v[2]`/`a[2]`** (not `frame_a.vx`); `Joints.Revolute` names angular acceleration **`z`** (not `a`, unlike `Prismatic.a` and MSL `Inertia.a`). Cut forces and flange torques follow Modelica's positive-flow-into-connector convention: in `base -> joint(frame_a -> frame_b) -> body(frame_a)`, the world-frame reaction force exerted *on* the body is `+body.frame_a.{fx, fy}` = `+joint.frame_a.{fx, fy}` = `-joint.frame_b.{fx, fy}`; the drive torque acting *on* `frame_b` via `Revolute(useFlange = true)` is `+joint.flange_a.tau`. |

---

## 3. Parameter-Coupled Geometric Authoring (Zero Hand Trig)

Avoid calculating world coordinates and wrap-offset signs by hand. Combine native `PlanarMechanics` relative frames with `Sollab.Geometry.placeTangentNode` (reference example: `Sollab.Examples.InclineFourPulleySpring`):

1. **Co-moving inclines, wedges, and mounts → Native `PlanarMechanics` frame tree:**
   - Establish the incline basis once with `Parts.Fixed(r = origin, phi = theta)` (world-fixed incline) or `Parts.FixedRotation(alpha = theta)` (moving/rotating wedge). Compose rotation **before** translation.
   - Slide the block on a local unit rail `Joints.Prismatic(r = {1, 0}, useFlange = true)`, mount the rope eye at `FixedTranslation(r = {eyeOffsetAlong, h_attach}, animate = false)`, and mount the co-moving incline pulley at `FixedTranslation(r = {station, h_attach + s1 * R1}, animate = false)`.
   - **Forward-station guard (`G1`):** Always assert `station - (s0 + eyeOffsetAlong) > rope.minLegLength` (and keep `s` ahead of `station` during motion) so a runtime parameter override cannot place the eye behind the pulley and silently jump onto the opposite valid tangent branch.
   - **Hidden mounts:** Set `animate = false` on geometric offset `FixedTranslation` nodes so coincident frames (`|r| = 0`) never divide by zero in native cylinder visuals.
   - **Ownership & rotation distinction:** Keep mounts on their true physical owner's frame tree — never connect a world-grounded rail to a moving wedge via `FixedTranslation`. On a *rotating* owner (`phiOwner(t)`), `FixedRotation(alpha = -theta)` returns to `phiOwner(t)`, **not** world vertical `0`. For separately owned bodies, parameter placement enforces alignment at the initial pose; persistent alignment during motion requires shared ownership or compatible guides.
2. **Chained supports & prescribed span directions → `Sollab.Geometry.placeTangentNode`:**
   - Chain world-fixed supports, movable-pulley rail bases, and anchors with `Sollab.Geometry.placeTangentNode(pFrom, RFrom, sFrom, RNext, sNext, dir, length)` using the exact same `(R, s)` values passed to `PlanarRope` (`R = 0, s = 0` for point attachments).
   - Never pass public sweep parameters (`theta`, `R1..Rn`, offsets) into `Evaluate = true` structural branches or array dimensions; verify **both** `_init.xml` `isValueChangeable = "true"` and post-override oriented span tangents (`rope.u`).
   - Route-wide admissibility (disk separation, nonincident clearance, wrap domain, positive tension) remains enforced by `PlanarRope`.
3. **Rare two-line corner placement → Declarative `initial equation` (no extra helper):**
   - When a pulley center `C[2]` must be simultaneously tangent to two nonparallel directed lines (e.g., an incline at `theta` and a fixed vertical line `x = x_drop`), declare `parameter SI.Position C[2](each fixed = false);` and write the two signed-offset linear equations in `initial equation`. Guard the nonparallel domain (`abs(cos(theta)) > 1e-6`) and positive projected span lengths on both sides.

---

## 4. Native Visualization & Contact-Datum Conventions

Build reusable geometry primitives once instead of re-deriving rotated coordinates and `Advanced.Shape` axis mappings in every model:

1. **Declare four facts once per body/support:** *Owner* (which physical frame owns the geometry), *Reference datum* (COM vs. contact surface vs. pivot), *Dimensions* (physical vs. schematic display size), and *Ports* (local coordinates of actual loaded attachments).
2. **Zero manual trig in visualizers & mounts (`Sollab.Geometry.framePoint`):**
   - Prefer mounting inclined rails on a rotated parent frame (`Fixed(phi = theta)` + `Prismatic(r = {1, 0})`) so every child frame carries the true orientation `frame_a.phi = theta`.
   - Use `Sollab.Geometry.framePoint(x, y, phi, {u, v, z})` for all tilted `SpringView` / `RodView` endpoints and bracket anchors instead of hand-writing `cos(theta)` / `sin(theta)` sign combinations.
   - Default collinear axial attachments through the block COM (`h_attach = 0`, front-face `eyeOffsetAlong = blockLength/2 + eyeFrontOffset`) unless a problem explicitly specifies an offset lug, and set `animateGravity = false` on `PlanarWorld` when the default origin gravity arrow would visually collide with an origin-mounted ramp or spring.
3. **`Sollab.Visualizers.BoxView(x, y, phi, length, height, depth, centerLocal, color)`:**
   - Zero-load planar box driven directly by `(x, y, phi)` (no `outer PlanarWorld`, works directly with `if animate;` without conditional `connect(...)`).
   - `phi` carries a default binding `phi = 0.0` (so horizontal boxes may omit it), whereas `x` and `y` are unbound; always bind non-zero orientation via component modifier (`BoxView v(x = ..., y = ..., phi = ...)`), never via `v.phi = ...` in an `equation` section (which over-determines the model).
   - Bind `phi = body.frame_a.phi` on frame-aligned inclines/bodies, or `phi = atan2(rail.e0[2], rail.e0[1])` on unrotated rails (`WedgeMultiPulleySprings`).
   - **Contact-datum seating:** Keep the block and support aligned to one declared plane — either COM-centered block (`centerLocal = {0, 0, 0}`) with support plate top face at `-blockHeight/2`, or surface-seated block (`centerLocal = {0, height/2, 0}`) with support plate top face at `0` (`centerLocal = {L/2, -thickness/2, z}`). Never center a ramp rod on the block's contact line.
   - **Automatic support vs. pulley clearance (`V5`):** Derive `final parameter supportLength = inclineLength - R1 - pulley1Clearance` (with runtime-editable `pulley1Clearance`) and draw an overhanging mount bracket via `framePoint` so sweeping `R1` never re-introduces ramp–sheave overlap.
4. **`Sollab.Visualizers.SpringView(A[3], B[3], coilRadius, wireRadius, windings, color)`:**
   - Zero-load helical coil matching `RodView`'s endpoint API; sets `widthDirection = {0, 0, 1}` (well-conditioned for horizontal, inclined, and vertical 2D spans) and maps `coilRadius -> width`, `wireRadius -> height` for OpenModelica's OSG (`1.27.1`) and Qt Quick 3D (`1.28-dev`) spring mesh generators.
   - Drive endpoints from the spring's own coordinate/mount stations via `framePoint` (never from an unrelated eccentric rope eye), with positive signed installed span.
5. **`Sollab.Visualizers.DiskView(x, y, phi, radius, thickness, color, spokeColor, showSpoke)`, `ArcWrapView`, & `PlanarRope` visual switches:**
   - `DiskView` is a zero-load planar cylinder rendered at its **exact physical outer radius** (`y_center = y_surface + radius`) with an optional contrasting radial spoke visible on both front and back faces (`showSpoke = true` by default; set `showSpoke = false` for tiny beads or point particles, since Qt Quick 3D ignores cylinder `extra` spin stripes). Keep `SheaveView` strictly for routed rope sheaves that require chord-sagitta clearance.
   - To draw open curved tracks, bowls, domes and partial hoops, use `Sollab.Visualizers.ArcSurfaceView(R, inside, span, thickness, depth, color, center, startAngle)`: a smooth band from shipped meshes (two native shapes, exact radius `R` on the contact side, no extra equations, trajectories bit-identical to no drawing). `span` and `thickness` select the mesh, so changing them needs a rebuild. A full circle is one native `pipecylinder` (as the circle ports draw it). Keep `ArcWrapView(R, s, nArc, ropeRadius, center, thetaIn, wrap)` for arcs whose span changes in time, such as rope wraps: its chords cost a shape and result columns each. Both are passive zero-load visualizers in `sollab_analysis`. Contact ports draw their surfaces themselves.
   - `PlanarRope` exposes compile-time `Evaluate = true` per-element visibility switches `animateSpan[nPulleys + 1]` and `animateSheave[nPulleys]` (all `true` by default) so authors can suppress non-physical virtual-tail spans or static rope sheaves overlaid by spinning inertial `DiskView` wheels without affecting physics (`RodView` and `SheaveView` expose the underlying `visible` parameter directly).
6. **Native arrow recipe (no custom `ArrowView` needed):**
   - **PlanarMechanics models:** Use `PlanarMechanics.Visualizers.Advanced.Arrow(r = {x, y, zOffset}, r_head = forceScale * {Fx, Fy, 0}, diameter = 0.03, color = {220, 40, 40}) if animate;`. It is strictly zero-load, uses explicit deterministic scaling in meters (no renderer-dependent auto-scale), expands to standard `cylinder` + `cone` `<shape>` primitives in OMEdit desktop and WASM, preserves exact `0.0` `animate = false` invariance (even across zero vectors), and is already whitelisted in `energy_ledger` with zero audit noise.
   - **MultiBody models (with `MB.World`):** Use `MB.Visualizers.Advanced.Arrow` or `MB.Visualizers.Advanced.Vector`. Avoid `MB.Visualizers.SignalArrow` on `MB.Parts.PointMass` (MSL `PointMass` triggers a translation assertion against any connected component that reads `frame_a.R`).
   - **Pure 1-D Translational models (no `World` / `PlanarWorld`):** Use `MB.Visualizers.Advanced.Vector` (needs no `outer World`; rendered by OMEdit 1.28-dev `VectorObject`), or stick to whitelisted `Sollab.Visualizers.*` shapes when running `energy_ledger`.
7. **`Sollab.Visualizers.ConicOrbitView(mu, center[2], r_xy[2], v_xy[2], nSeg, maxRadius, radiusWindowFactor)`:**
   - Zero-load, zero-event (`noEvent`, compile-time `nSeg`) 3D visualizer of the **instantaneous osculating two-body Keplerian conic** about the explicitly supplied attracting centre `center[2]` (never an implicit origin).
   - **Scope warning:** Under perturbations, drag, continuous thrust, third bodies, or any non-central force, the displayed conic is the instantaneous tangent two-body conic — **not** the actual trajectory.
   - Classifies exact un-clamped regimes (`REGIME_INVALID=0`, `REGIME_ELLIPSE=1`, `REGIME_PARABOLA=2`, `REGIME_HYPERBOLA=3`, `REGIME_RADIAL=4`) and exposes `regime`, `supported`, `eccentricity`, `semiLatusRectum`, `periapsisRadius`, `specificEnergy`, `specificAngularMomentum`, and `pts`. Draws closed ellipses via eccentric anomaly, bounded open physical branches only for near-parabolic/hyperbolic orbits, and exact radial segments for `|h| ≈ 0`; invalid or out-of-window states set `supported = false` and hide all chords with zero dimensions (never clamping `e` or drawing a substitute curve). Works with both MultiBody and PlanarMechanics orbit models (`Sollab.Examples.KeplerianBurnOrbit`) and is whitelisted in `energy_ledger` on declared inputs `center, r_xy, v_xy`.
8. **Native reuse, rolling/impact recipes & traps to avoid:**
   - **Rolling & slip-to-roll (`CylinderOnMovingPlank`):** Use native MSL `IdealGearR2T(ratio = +1/R, useSupportT = true)` + `SupportFriction(useSupport = true, useHeatPort = true)` in standard right-handed CCW coordinates (`v_slip = v_cyl + R*omega - v_plank`). Note that `x_cyl + R*phi` is the generalized tangential contact coordinate (integrated surface travel), distinct from the geometric contact location `x_cyl - x_plank` used for finite-support edge guards. `IdealGearR2T` transmits tangential force to torque without imposing a no-slip constraint during slipping; pure rolling emerges natively when `SupportFriction` locks (`mode == 0`). Remember `contact.f` is the resisting force *into* the friction element — the signed friction force acting *on* the cylinder is `-contact.f`.
   - **Single isolated separating impact with `reinit` (`ElasticImpactSlipToRoll`):** MSL `PartialFriction` (`SupportFriction`) remains `locked` if `reinit()` instantaneously jumps `v_relfric` out of `Stuck` mode without an external drive exceeding `f0_max`. For an isolated separating line-of-centers impact (`0 < e <= 1`, `impactCount <= 1`) between unforced horizontal disks, centralize the post-impact reset formulas in continuous candidate aliases (Modelica `reinit()` applies reset values at the end of the current event-iteration step per MLS §8.3.6) and drive `IdealGearR2T` with a 3-mode `slipDir in {-1, 0, +1}` updated in `when ... elsewhen`. **Scope boundary:** `slipDir == 0` outputs zero friction, which is exact for unforced independently rolling horizontal disks only — do **not** generalize it as a static-friction model for systems with added drives, springs, or external torques, and always assert persistent outside-`when` guards (`impactCount <= 1`, `not nonSeparatingImpact`, tight `gap`) rather than allowing unsupported sustained contact to penetrate.
   - **Multibody falling rods & unilateral reactions (`FallingRodBaseComparison`):** Compose `PlanarMechanics.Parts.Body` (`I = m*L^2/12`) + `FixedTranslation(r = {L/2, 0})` + `Joints.Revolute` / `Joints.Prismatic` with zero manual equations of motion; read world-frame reactions directly from `body.frame_a.{fx, fy}` and terminate/assert at floor contact (`theta >= pi/2 - margin`). Distinguish ideal slender-rod centrelines / point contacts from schematic visual thickness (`rodWidth`).
   - **Native visual reuse:** Reuse `PlanarMechanics.Visualizers.Advanced.{Arrow, DoubleArrow, CoordinateSystem}` for vectors/frames and `FixedTranslation(animate = true)` for actual loaded offset pins/rods.
   - **Traps:** Never use MSL `FixedShape2` for free springs (it transfers wrench); never choose `PlanarMechanics.Parts.Spring` just for coil graphics (it applies world-Cartesian `c_x, c_y` forces); avoid MSL `Rectangle`/`Surface` in OMEdit (open upstream issue #8076).

---

## 5. Verification Discipline (Right-Sized, Fail-Closed)

- **Runtime testing policy:** Use **OpenModelica `1.28-dev`** as the primary development, debugging, and interactive OMEdit exploration runtime. Reserve **dual-runtime (`1.27.1` + `1.28-dev`)** qualification for new reusable physical components and milestone acceptance (avoid redundant dual-runtime loops during intermediate development).
- **Every new physical component or non-trivial model:** Verify against an independent analytical or numerical oracle (energy conservation, momentum conservation, constraint residual, reaction signs, event-side impulse invariants, and `animate = false` physical invariance over matched distinct time grids).
- **Domain admissibility:** Never trust `LOG_SUCCESS` alone. Assert positive tension (`T > 0`) for taut ropes, positive normal (`N > 0`) and static friction reserve (`mu_s * N >= |f|`) for rolling/resting contacts, and explicit termination/refusal at finite-surface edges, wrap boundaries, or unsupported recontact/sustained-contact regimes.
- Always check the **final native time and termination reason** against the intended endpoint before using a result. For a warm run, reject any override diagnostic with `require_overrides_applied` and confirm the swept observable or the initialized state. Whenever a runtime parameter sweep alters geometry (especially orientation), pass a dependent geometric witness at `t0` via `NativeBuild.run(..., witness={obs: lambda p: (expected, tol)})` so compile-time parameter folding cannot pass silently.
- **Physical-scale tolerances:** State verification tolerances relative to physical scale (energy throughput, force scale, length scale), not as arbitrary absolute `1e-9` values.
- **No unnecessary infrastructure:** Keep verification scripts lightweight and problem-local; do not build JSON schemas, custom solvers, or desktop UI automation.

### Cross-engine checkpoint

For an arrangement supported by the [mech_sb planar snapshot vocabulary](https://github.com/physicsvigilante/mech_sb/blob/8ba3886a3d61bdbc871a3c0f47d12f93dcf325ac/docs/PLANAR_SNAPSHOT_AUTHORING.md), author the SI geometry, loads, signs and state independently from the physical statement. At time zero or a specified event-side row, check the native dependent position and velocity residuals before rationalising the state. Compare signed accelerations, tensions and reactions in the same frames. Record the active constraints and the event side.

The certificate validates the authored snapshot at that instant. Independently specifying the two setups helps expose sign errors and misread statements. A wheel with a spring, applied couple, routed cord and hanging mass matched 20 of 20 comparisons at four instants. Reversing the couple was detected by the cross-check.

---

## 6. Browser-Portability Guidelines (OpenModelica WASM)

The `Sollab` library transfers **unchanged** to official browser OpenModelica (`playground.openmodelica.org/1.28/` `OMEdit-qt` WASM, or a self-hosted copy of `OpenModelicaCompiler-web-1.28.zip`; see [WASM-BROWSER-COMPATIBILITY.md](WASM-BROWSER-COMPATIBILITY.md)). Preserve this zero-edit browser compatibility without introducing custom frontend, solver, renderer, or MCP infrastructure by following five lightweight practices:

1. **Stay 100% pure Modelica (`MSL 4.1.0` + `PlanarMechanics 1.7.0`):** Avoid external C/Fortran libraries, OS-specific file paths, or host filesystem I/O so models compile cleanly via `wasm-jit` with zero warnings and desktop numerical parity.
2. **Keep `Sollab/package.mo` `uses(...)` annotations exact and pinned:** Browser `OMEdit-qt` and `Simulator` rely on `uses(Modelica(version="4.1.0"), PlanarMechanics(version="1.7.0"))` to auto-resolve dependencies when a user opens `Sollab.zip` or a standalone model.
3. **Preserve clean root-level `Sollab/` ZIP packaging:** Keep `Sollab/package.mo` at the top level of `Sollab/` so an unchanged `Sollab.zip` imports directly via `OMEdit-qt` → `File → Open Model/Library File(s)`.
4. **Keep sweepable scalar parameters free of `Evaluate = true`, and keep `animate` switchable (`Evaluate = true`):** Exposing scalar parameters without `Evaluate = true` enables `~240 ms` warm browser `resimulate` and Variables Browser spinboxes; keeping `parameter Boolean animate = true annotation(Evaluate = true);` cuts large multi-assembly browser `SimCode` compilation by up to `6.7×` when `animate = false` and keeps `getSimulationResultVariables` under the built-in Assistant's `60,000`-character tool cap.
5. **Keep standard native visualizers (`shapeType = "spring"` in `SpringView`) and target `1.28` `OMEdit-qt`:** Do not degrade `SpringView` to work around web `Simulator`'s simplified Three.js cylinder fallback (`anim/animation.js`); use `OMEdit-qt` WASM (`playground.openmodelica.org/1.28/` or an archived `OpenModelicaCompiler-web-1.28.zip` served via its bundled `coi_server.py`) for full Qt Quick 3D fidelity, and avoid `/latest/` while the upstream `rt_host_lin_solve` WASM-JIT `LinkError` persists.

---

## 7. Multi-Domain Composition Recipes & Observed Pitfalls (Phase 2B)

Proven pure-component composition patterns (zero hand-written equations of motion) for bridging `PlanarMechanics`, `PlanarRope`, and 1-D MSL friction/rolling chains.

### 7.1 Reusable Composition Recipes

1. **Load-dependent Coulomb friction on a planar guide (`Sollab.Mechanics.GuideFriction`):**
   - Prefer [`Sollab.Mechanics.GuideFriction`](../Sollab/Mechanics/GuideFriction.mo) for any 2-D planar sliding guide (horizontal, inclined, moving wedge, stacked plank, or rotating carrier). It wraps `PlanarMechanics.Joints.Prismatic(useFlange = true)` and MSL `Translational.Components.Brake(useSupport = true)` with zero new friction laws or equations of motion, and is whitelisted in `energy_ledger` as a dissipator.
   - Declare local rail direction `r`, supported normal side `supportSide` (`+1` = left / $+90^\circ$ CCW from live world rail tangent `+e0`, e.g., `+y` on a `+x` floor; `-1` = right / $-90^\circ$ CW, e.g., ceiling/underside or `+y` on a `-x` floor), and scalar coefficients `mu_k` (`> 0`) and `mu_s` (`>= mu_k`, runtime-overridable via `cgeo = mu_k`, `peak = mu_s / mu_k`). Optional switches expose `flange_a`/`support` (`useFlange = true` for external 1-D springs/drives), `heatPort` (`useHeatPort = true` for calorimeters), and `BooleanInput isRough` (`useRoughSwitch = true`; `false` disables friction while keeping `N` guarded).
   - **Exposed observables:** `s`, `v`, `a`, live unit vectors `e0` and `n0`, compressive normal `N`, signed friction acting *on* the `frame_b` body `f_friction = -brake.f`, `mode`, `locked`, `lossPower`, and lift-off indicators (`liftOff`, `refusedLiftOff`, `t_liftOff`).
   - **Fail-closed unilateral contact & Painlevé scope:** `refuseLiftOff = true` (default) refuses `N <= normalTol` at initialization and runtime with an assertion naming `getInstanceName()` (latched outside `when` for OMC `1.27.1` safety; set `stopOnRefusal = true` for clean `terminate()`, or `refuseLiftOff = false` for indicator-only mode). Whenever friction feeds back algebraically into `N` (Painlevé loops), `GuideFriction` does **not** compute the problem-specific complementarity indicator `D`; derive and guard `D > 0` per item 5 below. At release from zero speed, `mode` can still read `0` (stuck) on the initial row while `a` and `f_friction` follow the sliding branch—check signed `a`/`f_friction` and the first resolved post-release samples.
   - **Underlying native wiring (when composing raw `Prismatic` + `Brake` directly, e.g., geared rolling):** Connect `Prismatic(useFlange = true)` (`flange_a`, `support`) to `Translational.Components.Brake(useSupport = true)` (`mu_pos = [0, 1; 1, 1]`, `cgeo = mu_k`, `peak = mu_s / mu_k`, `fn_max = fn_ref`), project world-resolved cut forces onto the live normal `n0 = supportSide * {-joint.e0[2], joint.e0[1]}` via `N = (-joint.frame_b.fx)*n0[1] + (-joint.frame_b.fy)*n0[2]`, drive `brake.f_normalized = N / fn_ref` (or `-1.0` when intentionally smooth so `fn < 0` clears `free = fn <= 0` without grazing `0.0`), read body friction as `-brake.f`, and always guard `N > 0` because `Brake` silently enters `mode == Free` at `N <= 0` while `Prismatic` still holds tension.
   - **3-D `MultiBody` native recipe (scoped out of `GuideFriction`):** `Modelica.Mechanics.MultiBody.Joints.Prismatic` already resolves `frame_b.f[3]` in `frame_a`, so no world-rotation projection is needed, and the 2-D transverse normal plane depends on contact geometry (plus `energy_ledger` does not yet cover general 3-D `MultiBody`). Connect `MultiBody.Joints.Prismatic(useAxisFlange = true)` (`axis`, `support`) to `Translational.Components.Brake(useSupport = true)` (`flange_a`, `support`), and compute either `N = -n_perp * joint.frame_b.f` with an explicit unilateral `N > 0` guard for a one-sided plane (given unit wall normal `n_perp` in `frame_a`), or `N = sqrt(f_perp * f_perp)` with `f_perp = -joint.frame_b.f - ((-joint.frame_b.f)*e)*e` for an omnidirectional cylindrical collar/sleeve. If sweeping a `MultiBody` orientation parameter at runtime, avoid `MultiBody.Parts.FixedRotation` (see item 8).
2. **Nested `Prismatic` for relative motion on a moving body:**
   - Mount a child `Prismatic(useFlange = true)` directly on a moving parent `Prismatic.frame_b` (optionally through a geometric offset `FixedTranslation(animate = false)`).
   - `childRail.s` is then natively the relative coordinate (`x_child - x_parent`), and the prismatic cut-force balance (`frame_a.f + frame_b.f = 0`) automatically delivers equal-and-opposite tangential forces (`+f` on the child, `-f` on the moving parent) without writing reaction equations.
3. **Carrying the 1-D rolling/slip chain into a `PlanarMechanics` frame tree:**
   - Chain `parentRail -> [FixedTranslation] -> childRail(useFlange = true) -> childSpin(useFlange = true) -> childBody`, then bridge the two flanges with `Rotational.Components.IdealGearR2T(ratio = +1/R, useSupportT = true)` (`childSpin.flange_a -> flangeR`, `childRail.flange_a -> supportT`) driving `Translational.Components.SupportFriction(useSupport = false)` (`flangeT -> flange_a`).
   - Because `childRail.s` is already relative to the carrier, `contact.v` equals the exact material contact-point slip velocity `u = v_child + R*omega - v_parent`, `SupportFriction` locks natively into pure rolling (`mode == 0`) with zero manual mode equations, and a `PlanarRope` can connect directly to the axle frame (`childRail.frame_b`).
4. **Refusal-guard pattern (initialization + runtime, `stopOnRefusal` switchable):**
   - Put initialization guards in a single **`initial algorithm`** block so assertions execute in guaranteed sequential order (e.g., geometric and well-posedness checks before `assert(N > 0)`), and avoid `==` on `Real` in non-function contexts (write `not (v0 > 0.0 or v0 < 0.0)` instead of `v0 == 0.0`).
   - For runtime boundary/unilateral guards, latch `discrete Boolean refusedX(start = false, fixed = true)` inside `when <cond> then refusedX = true; if stopOnRefusal then terminate("..."); end if; end when;` (`parameter Boolean stopOnRefusal = true annotation(Evaluate = true);`), place `assert(stopOnRefusal or not refusedX, "...")` **outside** `when` (required for fail-closed behaviour on OMC `1.27.1`), and latch `t_refusal` on first trigger in a single combined `when` equation with an explicit `else` branch: `when {cond1, cond2, ...} then t_refusal = if pre(t_refusal) < 0.0 then time else pre(t_refusal); end when;` (an `if`-equation without `else` inside `when` fails OMC translation with error #350, and separate `when` blocks cannot assign the same `t_refusal`). Put pure `connect(...)` statements in their own `equation` section separate from guard `when`/`assert` equations so `energy_ledger` audit strings stay compact.
5. **Unilateral well-posedness under load-dependent friction (general lesson):**
   - A bilateral guide (`Prismatic`) plus a tangential friction state machine (`Brake`/`PartialFriction`) imposes `a_n = 0` and resolves tangential mode switching, but does **not** solve normal complementarity (`0 <= a_n ⟂ N >= 0`). Whenever friction feeds back into a load-dependent normal force (Painlevé-like algebraic loops), the bilateral solve can produce `N > 0` and `T > 0` while silently hiding a second lift-off solution (non-uniqueness) or sitting on a singular/inconsistent contact.
   - Derive the problem-specific unilateral normal-complementarity indicator `D` (proportional to `∂a_n/∂N` in the active sliding direction), expose it as a diagnostic observable, and refuse `D <= 0` while sliding both in `initial algorithm` (before `assert(N > 0)`) and at runtime.
6. **Pure rolling on a circular curved track (`Revolute` + `FixedTranslation` + `Revolute` + `IdealGear`):**
   - Avoid hand-written rolling equations on a circular track of radius `R` and rolling body radius `r` by chaining `Fixed(trackCenter)` → `Revolute(orbit, useFlange = true)` → `FixedTranslation(r = {0, -(R - r)})` → `Revolute(spinRel, useFlange = true)` → `Body(m, I)` and bridging `spinRel.flange_a` to `orbit.flange_a` with `Modelica.Mechanics.Rotational.Components.IdealGear(ratio = -R / r)` (for rolling **inside** a concave circular track, `r < R`; the contact slip is `R * orbit.w + r * spinRel.w = 0`, while rolling **outside** a convex circular track uses arm length `R + r` and `ratio = +R / r`).
   - Resolve `body.frame_a.{fx, fy}` into the unilateral normal reaction `N` (inward on a concave track, outward on a convex track) and tangential static friction `f` (cross-checked against `spinRel.flange_a.tau / r`). Guard unilateral contact and traction with `N > 0` and `abs(f) <= mu_s * N` (note that releasing from rest on a vertical tangent where `N(0) = 0` and `f(0) != 0` requires infinite `mu_s` at `t = 0`, so expose `requiredMu` and keep finite-`mu_s` enforcement explicit).
   - Worked example: `SphereRollingInHemisphere` (solid sphere rolling inside a fixed vertical hemispherical bowl, verified across finite `r / R` with `energy_ledger` closure and an open `ArcWrapView` bowl visual).
7. **Mid-run cutting of an auxiliary string/restraint without changing DAE topology (`Revolute` + `Prismatic` + `Revolute` + `Brake`):**
   - Modelica's static index reduction forbids deleting a `PlanarRope` or rigid joint mid-simulation, but an auxiliary restraint holding an equilibrium pose can be severed cleanly in a single pure-component model by composing `Revolute` → `Prismatic(useFlange = true)` → `Revolute` across the restraint endpoints and attaching `Translational.Components.Brake(useSupport = true, fn_max > T_pre)` with `f_normalized = if time < t_cut then 1.0 else 0.0`.
   - Before `t_cut`, `Brake` remains in `Stuck` (`mode == 0`, zero velocity, zero loss, exact static tension `T_pre`); at `time >= t_cut`, the constraint force drops instantaneously to `0` (`lossPower == 0`) with zero hand-written equations of motion and full `energy_ledger` closure. Always guard against the polar singularity (`tether.s > 1e-3`) and keep unilateral tautness checks (`T > 0`) on remaining strings.
   - Worked example: `TwinStringCutRodLive` (matches exact two-phase `TwinStringCutRodPost` to `4.7e-10 rad` with `3.3e-7 J` ledger closure).
8. **3D steady rotation (`Modelica.Mechanics.MultiBody`) & `BodyShape` warm-sweep caveat:**
   - Out-of-plane 3D rotation (conical pendulum, rod hinged on a rotating vertical shaft) composes cleanly via `MultiBody.World` → `MultiBody.Joints.Revolute(useAxisFlange = true)` + `Rotational.Sources.ConstantSpeed` → `MultiBody.Joints.Revolute` → `MultiBody.Parts.BodyShape`, and works directly with `sollab_analysis.operating_point` and `spectrum` for pitchfork-bifurcation and nutation-mode sweeps (`ConicalRotatingRodStatic`).
   - Note that binding a length parameter into `BodyShape.r` forces it to be compile-time evaluated (`lengthDirection = to_unit1(r - r_shape)` carries `Evaluate = true`), so sweep `omega`/`theta_guess` warm and rebuild if changing `r`. Similarly, `MultiBody.Parts.FixedRotation` folds its `angle` into the compile-time rotation transform, so `-override` updates the top-level angle parameter while leaving the frame fixed at the build-time angle: for a runtime-swept MultiBody angle, use a locked `Joints.Revolute(useAxisFlange = true)` with `Rotational.Components.Fixed(phi0 = ...)` or rebuild per value, and in every case assert a dependent geometric witness at initialization via `NativeBuild.run(..., witness = ...)`. Keep `energy_ledger` for supported 2D/1D assemblies until `MultiBody` support is added.

### 7.2 Observed Solver & Visualizer Pitfalls

| Pitfall | Mechanism & Mitigation |
|---|---|
| **`PlanarRope.animateKinematicSpin = true` perturbs step control** | Enabling kinematic sheave spin adds continuous ODE states `der(phi_vis[k])` only when `animate = true`, altering the solver's error-norm scaling and breaking exact `animate = false` invariance (up to `~3e-6 N` drift across stick-slip reversals). Keep `animateKinematicSpin = false` by default. |
| **Visual spring clamps and solver tolerance** | Wrap the coil-length clamp and fallback-axis comparison in `noEvent`, as in `SpringView`. On 1.28-dev the CS1a on/off maximum across the six compared channels remained 1.30e-8 at solver tolerance 1e-10 and 1.71e-12 at 1e-11. Keep a matched-grid invariance check across friction reversals. |
| **Two-root initial geometry** | A loop or rail whose initial geometry is satisfied by two roots can initialize on the wrong one. Seen cases: a pendulum's +L root, and a rail between two moving mounts accepted with signed length −2 m. Give the solver a start guess on the intended branch, such as the initial angle or the bearing from A to B. Then assert the signed length or orientation of the solved pose before using any result. |
| **Brief geometric or grazing violations between steps** | Output cadence, solver tolerance and maximum step size are different controls. A briefly negative or grazing margin—for example a 2.8 ms finite-shelf crossing, or a 0.52 ms negative-tension apex window on a pendulum launched at $v_0^2 = (5 - 10^{-6})gL$—can pass between DASSL steps even at tolerance 10⁻¹¹ (the 0.52 ms window was straddled at `stepSize = 1e-3 s` and caught at `stepSize = 1e-4 s`). For such a guard, choose a physically motivated step, then repeat the run at half the step (or smaller). A guard that fires only on the finer run means the coarser run missed the crossing. |
| **`HeatCapacitor.T` `nominal = 300 K` scaling** | `SI.Temperature` has default `nominal = 300 K`, so the integrator scales friction-calorimeter integration error by `300 * Tolerance` (`~1.5e-6 J` drift at `Tolerance = 1e-9`). Overriding `T(nominal = 1.0)` alone triggers an OMC alias-nominal conflict warning against `port.T`; instead keep default `nominal` and use `Tolerance = 1e-10`–`1e-11` for zero warnings and verify energy-budget drift against the scenario tolerance. |


## 8. Equilibrium, normal modes, stability and parameter dependence

### Recipe A — Equilibrium → modes → stability

1. Count independent mechanical motions after applying the joint and rope constraints. In a static variant, release the corresponding position fixes, give consistent pose guesses (including aliases selected by initialization), fix the independent velocities to zero and add one initial equation `der(v)=0` per independent motion. For a known rope use `useInitialLength=false` and specify `L_fixed`. To infer material length from a known pose, use `useInitialLength=true` and supply the missing position datum. A change of inferred length changes the apparatus.
2. Use the [analysis helper](../tools/sollab_analysis.py) with the pinned OMPython 4.1 environment. Put the repository's `tools` directory on the Python import path. List the model file last. Each point retains its native result and runtime log. Supply all varying overrides at every point because OMPython retains previous values.

   ```python
   from sollab_analysis import open_model, operating_point, spectrum, mode_shape

   with open_model(model_name, model_files, scratch) as model:
       op = operating_point(model, overrides, observables, must_be_zero)
       modes = spectrum(op)
   ```

3. Check time zero, the intended branch, every joint velocity and acceleration (including dependent ones), material length, tension and support reactions. Record distances to applicable slack, short-span, wrap, clearance and contact/slip thresholds. Inspect the runtime log for successful initialization and assertions, termination or ignored overrides. If perturbations can change the active contact or friction mode or reach a guard, use nonlinear simulations on either side and record mode histories.
   For an independent derivation by hand or with mech_sb, compare static pose, absolute rope length, tensions and reactions as well as frequencies. In the independent pulley study the frequency agreed even with an incorrect wrap declaration. The absolute length exposed it.
4. Keep the complete A, `x0` and ordered `stateVars`. Match exported labels to measured variables explicitly and verify `x0`. Check `A @ shapes ≈ shapes * values`. For each oscillatory pair report ω = |Im λ| in rad/s and the real part as its growth/decay rate. Project the full right eigenvector onto named joint displacements, divide by a stated nonzero reference component and give relative phase or sign. Recover dependent displacements from the local constraint or a measured output Jacobian.
5. A positive real part implies local instability on the admissible smooth mechanical branch. For zeros, inspect the eigenvectors and constraints. A lifted wrap can store a redundant state, a free coordinate can describe a physical neutral motion, and locked friction can hold a mass stationary. Check drift and the active mode before calling a zero neutral. Purely imaginary modes give linear oscillation frequencies. At a critical point use higher-order force or potential-energy terms for a stability verdict.

Worked examples include the [two-mode lift](../experiments/m3-native-analysis/BistableRopeAbsorber.mo), [operating-point and mode checks](../experiments/m3-native-analysis/bistable_sweep.py) and the [multi-joint wedge analysis](../experiments/m3-native-analysis/wedge_modes.py).

### Recipe B — Parameter and branch sweeps

Compile once. For each table row call `operating_point(model, overrides, observables, must_be_zero)`. Use runtime-changeable parameters for loads and seed modifiers. Rebuild for structural changes. Give each point its own result file. An example table for a model with a signed displacement q is below.

| Intended branch | Pose guess | Acceptance test on the solved pose |
|---|---|---|
| Center | Symmetric pose | Absolute q within the center tolerance |
| Negative | Negative-side pose | q below the negative threshold and continuous with the previous negative root |
| Positive | Positive-side pose | q above the positive threshold and continuous with the previous positive root |

Choose thresholds and residual tolerances for the physical units. Check the balance residual, expected parameter change, branch identifier and Recipe A's invariants at every point. Compare distinct roots, flag duplicates or missing branches, and reduce the step or reseed on unexpected jumps. Near a merger, mark branch identity unresolved when the roots fall within tolerance.

For a branch observable Q at p, independently reinitialize at p+h and p−h on the same identified branch and compute (Q₊−Q₋)/(2h). Repeat at h/2 and compare against the required precision. A failed branch check invalidates the difference. IDA forward sensitivity differentiates a time trajectory with its initialization assumptions. For equilibrium-branch derivatives, re-solve the equilibrium at each perturbation. See the [two-step check](../experiments/m3-native-analysis/bistable_sweep.py) and [IDA trajectory example](../experiments/m3-native-analysis/sensitivity.py).

### Recipe C — Boundary location and formula conformance

Use `native_run.locate(run_point, low, high, expect_low=..., expect_high=..., tol=...)` to bisect any scalar regime boundary until `width <= tol`, reusing `bracket`'s exclusive named-outcome predicates and reporting the final bracket and run count. For stability thresholds with no time simulation, pass `native_run.spectral_point(model, params, neutral=(...), neutral_count=...)` with `is_stable()` / `is_unstable()`. Only **declared** neutral directions (matched by eigenvector dominance, such as a cyclic position `rail.s` or temperature-independent warming calorimeter `cal.T`) are excluded; any undeclared near-zero mode (`|lambda| <= zero_tol`) marks the point **indeterminate** so `is_stable`, `is_unstable`, `bracket`, and `locate` refuse rather than issuing a false verdict. When classifying a **stall** threshold, state which subsystem or direction is meant (for example mechanical velocity `rail.v` reversing sign in the DC-motor hoist while its calorimeter continues warming at stall). When locating a linear oscillatory instability threshold (a **Hopf-type spectral crossing**, e.g. with an idealized active negative resistor $R < 0$ in `CoupledEMOscillator`), note that the linearization witnesses the linear spectral crossing rather than a nonlinear Hopf bifurcation. To verify a closed-form boundary formula $p^*(q)$ without a framework wrapper, run `locate` across 4–5 values of $q$ and assert `loc.low <= expected(q) <= loc.high` and `loc.width <= tol` at every point. See the [three-domain boundary-location suite](../experiments/boundary-locate/verify.py).

**Spectral sweep over a non-mechanical parameter.** Compile once with `open_model(...)` and vary any runtime electrical or thermal parameter (e.g. resistance $R$ or thermal conductance $G$) via `spectral_point(model, {param: val, ...})` at the fixed equilibrium (`must_be_zero` on rates/accelerations) — zero time integration needed; `operating_point` resets prior overrides to the `open_model` baseline on every call. To locate an extremum of a modal scalar such as damping ratio $\zeta(G)$ (e.g., the Rüchardt thermal-relaxation peak in [`experiments/gas-spring/verify.py`](../experiments/gas-spring/verify.py)), pass a central finite difference $(\zeta(G+h)-\zeta(G-h))/(2h)$ directly to `native_run.locate` with `expect_low = lambda s: s > 0` and `expect_high = lambda s: s < 0`. (Across the linear oscillatory instability threshold in $R$, hoist mechanical stall mass in $m_{\text{load}}$, and Rüchardt peak damping in $G$ — 3 uses of sweep + `locate`, 2 spectral — `locate` + `spectral_point` already captures the shared mechanics without another wrapper.)

## 9. Inspecting governing equations natively

Use `instantiateModel` to read flattened component equations and trace connections. Use `dumpXMLDAE` to inspect the DAE at a chosen compiler stage, with MathML when expression structure matters. Inspect compiler diagnostics alongside the export. Build with `-d=infoXmlOperations` and inspect `*_info.json` to identify selected variables, assignments and torn residuals. OMEdit's transformations browser presents those equations with their source and transformation history.

For a small scalar balance, follow the regular assignments into the native residual, identify physical axes and parameters, then simplify and differentiate in plain SymPy. The [torsional pendulum example](../experiments/m3-native-analysis/symbolic.py) demonstrates this on a single torn block. Coupled blocks can still require hand elimination or an energy derivation.

Use mech_sb independently from the same written physics for supported particles, springs, routed strings, pulleys and nonrotating modal problems. Compare the measured quantities in Recipe A. Sollab has no runtime dependency on mech_sb.

### Experimental symbolic state equations

Build the model with `-d=infoXmlOperations` and supply the fresh `*_info.json` and `*_init.xml` from that same successful build. Use OMC's selected states to label the rates. For example, the spring fixture uses the damper's relative displacement and velocity as its native states.

```python
from pathlib import Path
from native_symbolic import extract

system = extract(Path("SpringMass_info.json"), Path("SpringMass_init.xml"),
                 symbolic=("m", "k", "d"))
q, v = system.states
static_balance = system.rates[1].subs(v, 0)
jacobian = system.linearization({q: 0, v: 0})
acceleration = system.relation("body.a")
```

Set the rates to zero for static conditions. For small oscillations, use the imaginary parts of eigenvalues of the Jacobian at an admissible equilibrium. Evaluate `system.nonzero` at parameter points and use native initialization and simulation to check the physical branch and parameter validity. A requested parameter must be an independent changeable Real parameter and survive in the regular model equations.

For physical mass and stiffness, use one MSL `ConstantForce` or `ConstantTorque` with disabled support per native coordinate. Bind each source directly to a separate independent symbolic parameter. Pass the complete native position and velocity pairs and map the parameter names to their source flanges in matching order.

```python
system = extract(Path("CartPendulum_info.json"), Path("CartPendulum_init.xml"),
                 symbolic=("M", "m", "L", "g", "torque", "push"))
phi, w, s, v = system.states
mechanics = system.mechanical_reduction(
    (phi, s), (w, v), efforts={"torque": "drive.flange", "push": "force.flange"},
)
mass = mechanics.mass
unforced = mechanics.forces
stiffness = mechanics.stiffness({phi: 0, w: 0, s: 0, v: 0})
```

The reducer verifies the source binding and flow sign from the export and requires the resolved source flange velocity to equal the paired state velocity exactly in matching SI units. This establishes unit generalized effort by virtual power. It checks a symmetric, invertible acceleration response affine in the probes and returns physical `M(q)` and the unforced generalized forces. Evaluate `mechanics.nonzero` and any outstanding `mechanics.positive_definite` inequalities over the intended domain. Use native initialization to check physical admissibility.

The experimental extractor supports smooth autonomous scalar-real simulation equations, linear torn blocks with up to two tear variables, and the calculated parameter bindings documented in the validation ladder. It refuses events, active friction mode logic, lookup tables, external calls, unsupported runtime guards, unresolved bindings and folded or unused parameter requests. Validation on 1.28-dev and 1.27.1 includes MSL spring–mass and RLC, PlanarMechanics pendulums, the cart–pendulum and a two-mass spring chain. The guarded rope case remains refused. See the [validation ladder and export comparison](../experiments/native-symbolic/README.md).

## 10. Energy, power and heat accounting

Use the mechanical ledger for new supported assemblies. It reads a full native MAT trajectory with event samples enabled. In the **same build session**, export the class tree and the native assembly equation inventory.

```python
from sollab_analysis import export_energy_instance, energy_ledger

instance = export_energy_instance(model, "MyCase", "case.instance.json")
ledger = energy_ledger("MyCase_res.mat", instance, energy_tol=1e-6, rope_power_tol=1e-8)
```

| Supported domain | Contribution |
|---|---|
| PlanarMechanics Body in constant world gravity, MultiBody PointMass in PointGravity (`U = -mu*m/r`) or NoGravity, translational Mass, rotational Inertia | Kinetic energy and gravitational potential |
| `Sollab.Mechanics.OpenMass1D` in constant `g_axis` | Control-volume kinetic + gravitational energy plus independently cross-checked convected (`P_conv = q*(0.5*v_stream^2 - g_axis*s)`) and internal/mixing (`P_int = -0.5*q*(v_stream - v)^2`) open-boundary flux channels; refuses `m < m_min` and flux mismatches |
| Translational and rotational Spring | Linear elastic potential relative to rest displacement |
| MSL translational ElastoGap | With compression `p = max(s_rel0 - s_rel, 0)`, stored energy is `f_ref*p*(p/s_ref)^n/(n+1)`. Integrate native `lossPower` for heat. Choose the output grid to resolve contact and check closure under refinement. |
| Translational SupportFriction, rotational BearingFriction and Clutch, translational and rotational Brake and Damper; electrical Resistor and Ideal{Opening,Closing,TwoWay}Switch | Cumulative ambient heat from `lossPower` (mechanical) or `LossPower` (electrical) **only** when `useHeatPort = false`; when `useHeatPort = true`, requires a connected `heatPort` with matching flux and lets the connected thermal store or source close the balance (no double-counting). |
| Electrical Capacitor (`0.5*C*v^2`), Inductor (`0.5*L*i^2`), thermal HeatCapacitor (`C*(T - T0)`), `Sollab.Thermo.IdealGasCylinder` (`n*C_v*(T - T0) + p_amb*(V - V0)`), `Sollab.Thermo.PhaseChangeBody` (`H - H0`), `Sollab.Fluids.SubmergedBody1D` (`0.5*m*v^2 + m*g_eff*z + U_b(z)`) | Stored electrical (`ledger.electrical`), thermal/thermodynamic (`ledger.thermal`), and buoyant/gravitational (`ledger.kinetic`/`ledger.gravity`) energy with constant valid parameters. |
| Translational Force, rotational Torque; electrical {Constant,Signal}{Voltage,Current} (`-v*i`); thermal {Fixed,Prescribed}{Temperature,HeatFlow} (`-port.Q_flow`) | Supplied work / boundary heat flow into the system (`ledger.work`). |
| PlanarRope; IdealGear, IdealGearR2T, TranslationalEMF, RotationalEMF, IdealTransformer | Lossless transducers (`PlanarRope` additionally checks peak `totalPower <= rope_power_tol`; `rope_power_tol` is optional when no `PlanarRope` is present and required whenever any `PlanarRope` is present). |
| PlanarWorld, MultiBody World (`PointGravity` / `NoGravity`), planar Fixed, FixedTranslation, FixedRotation, Prismatic, Revolute, 1-D Fixed, Ground, BooleanStep, ThermalConductor, ThermalResistor, Convection, BodyRadiation, Power/PowerSensor, HeatFlowSensor, TemperatureSensor, Sollab views, PlanarMechanics Advanced.Arrow | Ideal constraints, environment, passive conduits, sensors and displays. |

The exact class names are in `SUPPORTED_ENERGY_CLASSES` and every result's `supported_classes`. The ledger supports integer-typed component arrays of listed classes (including `each` start/fixed modifiers and `for`-loop `connect(...)` sections) and refuses unlisted classes (scalar or array), nested custom assemblies, unresolved component conditions, unavailable gravity or result channels, and excess rope power or energy residual. Inactive components contribute nothing. The budget covers the pinned library implementations and assemblies within this table.

OMC 1.28-dev omits equation sections from plain `getModelInstance` JSON. The exporter walks each assembly and its bases and collects whole native equation and algorithm sections, including initial sections. Simple connection-only sections and pose/display input modifiers on whitelisted passive zero-load visualizers (`Sollab.Visualizers.*` and `PlanarMechanics.Visualizers.Advanced.Arrow`) need no audit. Other sections, nonparameter declaration bindings and working-variable modifiers on physical components require an explicit review. The default refuses them and lists the required items. Supply the **reviewed exact strings** as `audited_equations=[...]`; the result echoes them as `ledger.audited_equations`. Review again after an equation changes. A bare class tree, a missing item or a stale audit is refused. Approval means every listed equation is an initial condition, diagnostic, guard or signal to a counted component. A model that adds work, storage, prescribed motion or impact outside the table requires its own analysis.

All arrays share `ledger.time`. In joules, `budget = kinetic + gravity + elastic + electrical + thermal + heat - work - convected - internal_flux` and `residual = budget - budget[0]` (for closed mechanical assemblies without electrical, thermal, or `OpenMass1D` components, the unused buckets are identically zero; classes are grouped by role in `sollab_analysis.ENERGY_ROLES`). Heat, supplied work, thermal change, and open-system fluxes start at zero. Inspect the simulation log, final time and contact boundaries. At a terminating refusal the last native sample ends the budget; the ledger rejects a history extending beyond a latched `t_refusal`. Choose `energy_tol` consistent with the solver tolerance as well as the output grid. At OMC's default tolerance (1e-6), a plain 1 kg spring–mass already drifts by about 1.2 µJ. Tighten the simulation tolerance, or justify a larger `energy_tol`, rather than treating that drift as a missing energy term. Refine the output interval until heat and work converge. CS1a met its 1 µJ target at 0.25 ms, and CS1b B1/B2 at 0.125 ms.

**Power delivered to one body.** Compute the power of a force as the force dotted with the velocity of its **material application point**: v_CM + ω × r. Add τω for any couple. Using the CM velocity gives the wrong per-body power whenever the body rotates. In the mech_sb collaboration a point force delivered 1.6 W, while the CM velocity gave 4 W. For a spring between two moving mounts, the endpoint powers were +18 W and −6 W, while the CM velocities gave +6 W and +6 W. The **total** of 12 W still balanced in the spring case, so an assembly-level energy closure cannot detect this error. When you attribute work or power to individual bodies, check each body's work against its own kinetic-energy change.

## 11. Inertial sheaves, winding drums and rolling spools

Choose the simplest native constraint that tracks the material travel at the rim. Model names below refer to the [worked examples in Cases.mo](../experiments/m4-inertial-rope/Cases.mo).

| Configuration | Native pattern | Example |
|---|---|---|
| Fixed massive sheave, constant tangents | Connect both load coordinates through signed `IdealGearR2T` gears to one `Inertia`. With both slides positive downward, the ratios are opposite. | Atwood |
| Bearing drag | Attach a `Damper` between shaft and housing for viscous drag, or use `BearingFriction` for dry friction with breakaway. | Bearing, DryBearing, HeldBearing |
| Migrating contact on a through sheave | Split the route at the wheel and gear one virtual tail per side to the common shaft. A load slide on a fixed tangent can serve directly as a rack. | SplitSheave, Oblique |
| Falling yo-yo | Carry the guide and virtual rack on the falling carriage. Couple payout at the winding radius to the rotor. | Yoyo |
| Fixed drum hoist, straight lift | Gear the load slide directly to the driven drum inertia at the winding radius. | Hoist |
| Rolling spool with a routed line | Couple floor rolling at the outer radius and winding at the inner radius to one shaft. Carry the winding rack with the centre, including when the guide is elevated. | Spool, ElevatedSpool |
| Top-pulled rolling cylinder, horizontal string | Use a ground-referenced rolling gear and a payout gear with `useSupportT=true`. Connect its translational support to the moving centre. The top string travels twice as far as the centre. | PullCylinder |

### Build a virtual tail for a migrating tangent

Continue the physical span around a circular `PlanarRope` guide onto a straight virtual tangent. Mount the guide centre and the offset `Prismatic(useFlange=true)` rack rail on the same translating carrier. For an incoming span, let D be the route length up to the contact, β its continuous incoming tangent angle, t the straight tail length, and s = +1 for counterclockwise traversal or −1 for clockwise. H sums the downstream projections of end-minus-start centre velocities over the preceding spans, including the incoming span.

1. The native rope fixes D + R·wrap + t = L. Its fixed-direction exit gives d(wrap)/dt = −sβ̇.
2. The migrating contact gives dD/dt = H + sRβ̇, so the two migration terms cancel and ṫ = −H.
3. Gear the rack for ṫ = sRω, where ω is absolute wheel spin. This enforces the rim condition H + sRω = 0 even as β varies.

Use ratio magnitude 1/R in rad/m. For the sign, turn the shaft a small positive angle and trace the rim motion along each tangent. Choose the ratio positive if the rack coordinate increases and negative if it decreases. Account for the declared rack axis and which end of the rope is virtual. In `SplitSheave` both slides point down, but one tail takes up while the other pays out. For physical bearing reactions, connect each gear's rotational flange to the shaft flange of the physical wheel's `Revolute`, with the carrier on `frame_a` and wheel body on `frame_b`. This returns the torque through the bearing assembly.

Read each exterior span's own rope tension in the split construction. On a **shared load rack**, include the gear flow projected onto the load axis. In `Oblique` the downward coordinate gives `Tleft = rope.T` and `Tright = rope.T + gear.flangeT.f`. Reading `rope.T` on both sides misses the torque-producing tension jump.

For clean 3D animations of §11 assemblies, suppress non-physical virtual-tail spans with `PlanarRope(..., animateSpan = {..., false})` and hide `PlanarRope`'s static sheave wherever a spinning inertial `DiskView` overlays pulley `k` (`animateSheave = {..., false, ...}`). Both switches carry `Evaluate = true` and default to `true`, leaving physics and existing models unchanged.

### Required checks over the run

- **Rope power.** Sum the physical rope forces dotted with endpoint and wheel-centre velocities, plus each wheel's rope torque times its absolute spin. The total must vanish. With downstream tangents, the through-wheel torque is sR(T_out − T_in) and a terminal winding drum contributes −sRT_in. Export a `ropePower` channel and check its peak absolute value in watts across all samples.
- **Contact admissibility.** Require T > 0 on every physical span. For an unstretched spring whose rope is at full extension, use `PlanarRope(allowZeroTension = true)` with the tension check enabled. The path length stays fixed. The mode accepts zero tension and refuses compression below `-zeroTensionTol` (default 1e-9 N). Keep the ordinary positive-tension guard on spans that require preload. Where sheave traction matters, check |ln(T_out/T_in)| ≤ μθ using the actual contact angle in radians. For the branch in `SplitSheave`, θ is the sum of the two native wraps minus π. For rolling, check N ≥ 0 and |F_ground| ≤ μ_floor N, including the rope's vertical force in N.
- **Assembly energy.** Run §10's `energy_ledger` on supported classes using the native MAT and the instance captured by `export_energy_instance` in the same build session. Pass the exact reviewed assembly items as `audited_equations`, including the diagnostic bindings, contact guards and inputs to counted sources in these examples. It checks assembly closure and each native rope's power. Check the assembled physical rope power separately to catch errors in gear signs or reconstructed tensions. The [M4 verifier](../experiments/m4-inertial-rope/verify.py) shows the peak checks and executable slip and slack refusals.

**Limits.** Use a constant winding radius on a taut, no-slip branch. Initialize the wound inventory from the physical drum and track its change as Δt + R·Δwrap. Stop at inventory exhaustion, capacity, or a virtual-tail travel or geometry guard. Layering requires a changing-radius law. Slip and slack require a subsequent motion model. Friction-only holding on a drum requires the tail or anchor load and usable wrap in addition to the exterior tension.

### Winding gear plus friction on a moving support (stepped spool on a free plank)

Worked example: [`experiments/catalogue-spool/SpoolOnPlank.mo`](../experiments/catalogue-spool/SpoolOnPlank.mo) (verified against a SymPy oracle and mech_sb, see its README).

1. Give the spool centre `Prismatic(useFlange=true)` and the spin a `Revolute(useFlange=true)`, both on the same incline frame (`FixedRotation`). Give the plank its own `Prismatic(useFlange=true)` on that frame.
2. **Winding gear** (line leaves the core parallel to the rail, anchored on the frame): `IdealGearR2T(useSupportT=true)`, `supportT` to the spool-centre flange, `flangeR` to the spin flange, `flangeT` to `Translational.Fixed(s0 = x_c0)`. This gives `x_c = s0 -/+ r*phi`. Tension is the force on the `Fixed` flange.
3. **Contact gear:** a second `IdealGearR2T(useSupportT=true)`, `supportT` to the same centre flange, `flangeR` to the same spin flange, `flangeT` to `SupportFriction.flange_a`; `SupportFriction.support` to the plank `Prismatic.flange_a`, `useHeatPort=true` with a `HeatCapacitor`. The slip coordinate is then `x_c +/- Ro*phi - x_p`.
4. **Signs:** turn the shaft a small positive angle and trace each rim point along the rail. Point at distance `d` below the centre (towards the plank) moves with `v_c + w*d` when rail x is down-slope and phi is counter-clockwise. Winding at the lower tangent point: `v_c + w*r = 0` gives ratio `+1/r` with `x_c = s0 - r*phi`. Contact: slip velocity `v_c + w*Ro - v_p`, ratio `+1/Ro`. Check with a one-line oracle rather than by inspection.
5. **Friction level:** a constant table `f_pos=[0,mu_k*N; 1,mu_k*N]`, `peak=mu_s/mu_k`, is exact only when `N` is constant. Here the line is parallel to the incline, so `N = m g cos(theta)`. If the line has a component normal to the contact, or the support accelerates normal to it, `N` varies and this recipe is not valid. For load-dependent friction on a planar sliding guide use `Sollab.Mechanics.GuideFriction`; this rolling-contact recipe has no load-dependent counterpart.
6. Hide `Prismatic` joint boxes (`animate=false`) and draw the apparatus with `BoxView/DiskView/RodView`; the plank-rail box is zero-length at t = 0 and renders as a large black cube.

**Initialization pitfall.** The winding gear already determines `x_c` from `phi`. Fix `phi`, `w`, `x_p`, `v_p` (all `fixed=true`) and leave the spool `Prismatic` `s` and `v` free (`s(start=x_c0)` only as a guess, `v(fixed=false)`), with `Fixed.s0 = x_c0 + r*phi0`. Also fixing `s` is redundant and over-determines the initial system.

**`SupportFriction.mode`** (Integer): `0` stuck (rolling holds, slip velocity zero), `+1` sliding with positive relative velocity `flange_a - support`, `-1` sliding with negative relative velocity. In the spool example `-1` means the spool surface moves up-slope relative to the plank. `contact.v` is that relative velocity and `contact.f` the force on `flange_a` (negative of the traction on the plank when `flange_a` is the spool side). A static `peak` above the kinetic level is honoured natively: the roll holds until required traction exceeds `mu_s*N`, then slips at `mu_k*N`.

**Do not confuse the two plank-reversal boundaries.** *Pure rolling* (`mu_s >= mu_min`): the plank ascends iff `m r > M (Ro - r)`, independent of theta, `J` and friction. *Slipping* (`mu_s < mu_min`, kinetic traction `mu_k m g cos(theta)` up-slope on the plank): the plank ascends iff `tan(theta) < mu_k m / M`, independent of radii and `J`. Which applies is set by `mu_s` against `mu_min = (M/m) tan(theta)(J + m r Ro)/D`, `D = J + m r^2 + M (Ro-r)^2`.

**Validity assumptions:** taut line (`T > 0`, assert only; the gear holds in compression), contact kept (`N > 0`), spool on the finite plank and clear of the anchor (asserts end the run), constant radii with no layering, rigid bodies, point contact, frictionless plank-incline contact, one slip direction per run (traction stays up-slope on the plank, so no mid-run reversal).

## 12. Contact, impacts and release

### 12.1 Preferred: contact library (geometry port + one contact law + native friction)

Most contact questions need no custom equations. Pick a **geometry port**, connect its `normal` flange to the **contact law**, and, for friction or rolling, its `tangent` flange to an MSL `Brake` driven by the law:

```modelica
Sollab.Mechanics.PointCirclePort port(R = R, inside = false);   // or PointLinePort, CircleLinePort, CircleCirclePort
Sollab.Mechanics.UnilateralStop1D law(e = e, contactStart = true);
Modelica.Mechanics.Translational.Components.Brake brake(
  mu_pos = [0, 1; 1, 1], cgeo = mu_k, peak = mu_s/mu_k, fn_max = 1);   // omit for frictionless contact
equation
  connect(ground.frame, port.circle);  connect(port.point, body.frame_a);
  connect(port.normal, law.flange);
  connect(port.tangent, brake.flange_a);  connect(law.fn, brake.f_normalized);
```

| Port | Geometry |
|---|---|
| `PointLinePort` | point on a line carried by a frame (floor, incline, moving wedge, box corner) |
| `PointCirclePort` | point outside (sphere, peg) or `inside` (loop track, hoop) a circle carried by a frame |
| `CircleLinePort` | disk on a line carried by a frame; brake stick = rolling without slip, also on moving, turning lines |
| `CircleCirclePort` | disk outside (dome, cylinder, another disk) or `inside` (bowl, recess, hoop) a circle or arc carried by a frame; both may move and spin; brake stick = rolling |
| `PlanarRope(useLengthPort = true)` | rope slack/taut through the same law on its length port |

The law gives sustained contact without stiffness (release exactly when the contact force reaches zero), impacts with energetic (Stronge) restitution `e` over a nominal duration `tau` (check `tau`/10 when an impact result matters), plastic capture of slow arrivals, and loud refusals of inconsistent starts. `frictionInImpact = true` (with `peak = 1`) adds friction during impacts. `R`, `inside`, `e`, `mu_s`, `mu_k` and the geometry stay adjustable without rebuilding. Read contact state from `law.mode`, `law.N`, `brake.locked` and `law.work`.

**Scope:** isolated contacts and non-redundant coupled contacts. Not: statically indeterminate supports (use `ElastoGap` compliance), impacts on one body that overlap in time, Painlevé cases (check D > 0 per mechanism). Where static friction exceeds kinetic, the brake's slip-zero choice is a convention, not a uniqueness result. Worked benchmarks: `experiments/contact-stage1..3`. **Finite surfaces** (ramp end, ledge, table edge): give the line port `sMin`/`sMax` and connect `port.onSurface` to the law with `UnilateralStop1D(useAvailable = true)`: `connect(ramp.onSurface, onRamp.available)`. A point in contact that passes an end is released and flies on; an edge pivot is not modelled. **Finite-surface negative-entry policy:** by default (`blockNegativeEntry = false`), a body entering a finite surface's span with `gap < -gEntry` (including at initialization when `contactStart = false`) is **refused fail-closed** rather than silently bypassing the surface due to solver drift or regularized-impact offset. Setting `blockNegativeEntry = true` explicitly selects the **one-sided-sheet policy** (no contact admitted until `gap >= 0` over the span, counting `law.blockedEntries`); this is an author-selected policy for models lacking back/rim faces, not an automatic topological proof of backside motion. An optional immutable `maxPenetration > 0` bounds accepted captures and sustained contact. **Exact ends:** put an arc's end exactly at the real edge (e.g. `halfSpan = pi/2` for a semicircular recess with vertical rims, a start exactly at the rim is on the arc within `spanTol`); never extend the surface past a vertical edge to make a start "fit": the release then leaves at the extension's angle, which changes what happens after. A grazing return to a vertical edge needs a tight solver tolerance (`Tolerance = 1e-10`) and refined `tau` so drift does not exceed the immutable `gEntry` bound. **Drawing:** every port draws its surface (and `CircleLinePort` its disk with a spoke) in OMEdit's 3-D view; set `animate = false` to hide, `drawLength` for an unbounded line. A disk touching several surfaces is drawn once: `CircleLinePort(drawDisk = false)` on all ports but one (`drawSurface = false` where a `Visualizers` view already draws the surface). Add `__OpenModelica_commandLineOptions = "-d=visxml"` to the model's annotation for OMEdit animation. Worked one-model example: the owner's `experiments/pathfinder29/Pathfinder29OneModel.mo` (catapult launch, release at the ramp end, flight, bounces, slide to rest).

**Circle on circle.** Frictionless, a disk of radius `Rb` touching a circle of radius `Ra` is exactly a point on a circle of radius `Ra + Rb` (outside) or `Ra - Rb` (inside), so `PointCirclePort` with that radius (and `animate = false`) is enough, e.g. two smooth balls colliding or a small ball bouncing inside a ring. **With friction or rolling use `CircleCirclePort`**: `PointCirclePort` with an effective radius then gives a plausible but wrong answer (no rolling torque, slip measured at the centre). `CircleCirclePort(Ra, Rb, inside)` has frames `circle` and `disk` and the usual `normal`/`tangent` flanges; a finite arc (bowl, recess, dome) is `thetaMid`/`halfSpan` in the circle frame with `connect(port.onSurface, law.available)`. Two axles at a fixed distance `Ra + Rb` are statically indeterminate: carry one on a `Prismatic` loaded by a force. Benchmarks: `experiments/contact-circle`.

**Ideal rolling versus Coulomb friction.** A textbook "rolls without slipping" ("sufficient friction") is an ideal constraint, not a friction coefficient. Model it with the brake still driven by `law.fn` and a large coefficient, `cgeo = 1e4` (`peak = 1`), and check that the brake's heat (`der(heat) = brake.lossPower`) stays near zero. Never lock the brake with a constant `f_normalized`: it keeps gripping after separation (a body in flight is dragged). Where the normal load starts at zero, any finite μ must slip at first. Example (catalogue fae067d4, a cylinder released at the rim of a semicircular recess in a free block): the contact force at the vertical wall starts at zero, so with μ = 0.5 slip dissipates 18.5 % of the potential-energy drop by the bottom and the speed is 10 % below the ideal-rolling answer, while `cgeo = 1e4` reproduces the ideal answer to 1e-5 with 1e-5 of the energy lost. Both are correct: they answer different questions. State which one a problem means.

**Large contact models.** About 20–40 coupled sustained contacts run at roughly real time (20 nested free rings with friction: 9 s build, 3 s simulated in about 1 s, momentum to 1e-11). Stay on OMC's default backend: in 1.28-dev `--newBackend` mis-selects states on contact chains, so a t = 0 warning "default linear solver fails … fallback" means a **wrong** start, not just a slow one. It also fails on `Brake` component arrays and skips `-d=visxml`; `--daeMode` makes brake starts chatter. A slow build is usually the drawing: check `timeSimCode`, try `animate = false`, and avoid many tessellated `ArcWrapView`s (each chord is a `Shape`). The ports draw full circles as one native ring and finite arcs as two native mesh shapes (`ArcSurfaceView`). Beyond the envelope: extreme size ratios (loads above about 1e6 N) and light bodies re-sticking among 25 or more coupled brakes. Investigation: `assessments/scaling-2026-12-06` (owner area).

**Closed contact loops** (several free bodies that can all touch each other, e.g. balls inside a free ring with ball-ball ports) compile on the default backend since the ports write their coordinate differences out (2026-12-07); an older library reports "structurally singular" (Pantelides) there, worked around by `Body(stateSelect = StateSelect.always)` on the free bodies. MSL `ElastoGap` placed directly between free masses in a loop (without a port) needs `stateSelect = StateSelect.never`. Investigation: `assessments/multiball-contact-2026-12-07` (owner area).

Composition tips: a force acting along a surface (a spring pushing a block up a ramp) can act on the port's `tangent` flange, e.g. MSL `ElastoGap` from a `Fixed` to `port.tangent` as a push-only spring, and its reaction reaches the carrier automatically. A rope slackens and re-tensions in one run with `PlanarRope(useLengthPort = true)`: ground `datum`, connect `slackPort` to `UnilateralStop1D`.

| Need | Route |
|---|---|
| Release, capture, bounce, sliding, rolling, rough impact, rope slack/re-tension | §12.1 contact library |
| Curved $C^2$ planar tracks, 3-D paraboloids, 3-D banked V-grooves, multi-feature compliant networks | §12.1b curved-track & 3-D contact library (`PlanarCurvePort`, `SphereSurfacePort`, `CircularVGroovePort3D`, `CompliantStop1D`) |
| Sustained, initially compatible 3-D pure rolling on stationary, translating, rotating, or precessing planes (zero creep) | §12.1d `Sollab.Mechanics.SpherePlaneRollingPort` (`Sollab.Examples.SphereOnTurntableRolling`) |
| Soft bumper, or several supports on one rigid body (indeterminate split) | `CompliantStop1D` (with finite-face admission) or MSL `ElastoGap` on the port's `normal` flange |
| Exact instantaneous jump to verify a result, simultaneous or overlapping impacts, rank-deficient contact sets | §12.2 exact route (`operating_point` → `plastic_projection` → `phase_transfer`; mech_sb as an independent oracle) |

### 12.1b Curved tracks, grooves & 3-D sphere contact (`Sollab.Mechanics.Geometry` + `CompliantStop1D`)

For general $C^2$ planar curved tracks, multi-feature track networks, and 3-D sphere-to-surface contact (stationary, spinning, or freely 6-DOF tumbling carriers), compose the replaceable-geometry ports with Sollab's standard 1-D normal laws (`UnilateralStop1D` or `CompliantStop1D`):

| Component | Purpose & Geometry Families |
|---|---|
| `Sollab.Mechanics.PlanarCurvePort` | 2-D disk-on-$C^2$-curve port (`redeclare package Geom = G.Line2D \| G.Circle2D \| G.CubicSpline2D`). Standard `normal` + differentiable Frenet-Serret `tangent` (MSL `Brake` stick/slip compatible) + zero-crossing `available`. Certified unloaded singularities use a constant inactive branch (zero-load guarded); `UNRESOLVED` and potentially loaded `AMBIGUOUS`/`DEGENERATE` fail closed. |
| `Sollab.Mechanics.SphereSurfacePort` | 3-D `MultiBody` sphere-on-$C^2$-surface port (`redeclare package Geom = G.Plane3D \| G.Paraboloid3D \| G.CircularArcFlank3D`). Shares the exact same 1-D `normal` flange via Weingarten `der2`, plus built-in isotropic 2-D regularized Coulomb friction (`mu`, `vReg`). Set `useFnInput = true` and wire `connect(stop.fn, port.fn)` in frictional assemblies so friction obeys `UnilateralStop1D.frictionInImpact` and contact-law gating (`actualNormalLoad` vs `frictionLoad`). |
| `Sollab.Mechanics.CircularVGroovePort3D` | Pure-composition two-flank 3-D circular-arc V-groove port pairing outer (`radialSign=+1, side=-1`) and inner (`radialSign=-1, side=+1`) `CircularArcFlank3D` ports; exposes `outerNormal`/`innerNormal`, `outerAvailable`/`innerAvailable`, optional `useFnInput`/`outerFn`/`innerFn`, `zSeat = R/cos(alpha)`, and `heat`. |
| `Sollab.Mechanics.CompliantStop1D` | Drop-in 1-D Kelvin-Voigt compliant sibling of `UnilateralStop1D` with uniform shifted clearance `h = gap + gEntry` (`gEntry = 0` strict default; exact zero-energy acquisition), default fail-closed negative-entry refusal (`blockNegativeEntry = false`) or explicit one-sided-sheet policy (`blockNegativeEntry = true`), exact clipped-damper heat `lossPower = (c*delta - N)*gapRate`, and strictly nonnegative open-lip dissipation `exitEnergyLost >= 0` (`work + (storedEnergy - U0) + heat + exitEnergyLost == 0`). |

**Minimal 3-D spinning paraboloid bowl with live physical–visual lockstep (zero rebuild on slider drag):**

```modelica
parameter Real aCurv(min = 0.25, max = 1.5) = 0.45 "x^2 bowl curvature";
parameter Real bCurv(min = 0.25, max = 1.5) = 0.85 "y^2 bowl curvature";
parameter SI.Length heightScale(min = 0.35, max = 1.0) = 0.55 "Axis-edge height H (corners reach 2*H)";
Sollab.Mechanics.SphereSurfacePort port(
  redeclare package Geom = Sollab.Mechanics.Geometry.Paraboloid3D,
  spec = Sollab.Mechanics.Geometry.Paraboloid3D.Spec(
    a = aCurv, b = bCurv,
    uMin = -sqrt(heightScale/aCurv), uMax = sqrt(heightScale/aCurv),
    vMin = -sqrt(heightScale/bCurv), vMax = sqrt(heightScale/bCurv)),
  R = R, mu = mu, vReg = 1e-3, useFnInput = true);
Sollab.Mechanics.CompliantStop1D stop(c = 6e4, d = 60.0, useAvailable = true);
Sollab.Visualizers.ParaboloidView bowlView(a = aCurv, b = bCurv, heightScale = heightScale) if animate;
Sollab.Visualizers.SphereView sphereView(R = R) if animate;
// equation: connect(port.normal, stop.flange); connect(port.available, stop.available); connect(stop.fn, port.fn);
```

**Authoring rules for curved-track & 3-D groove networks:**
1. **Unique feature ownership & strict passivity (no overlapping same-material joins):** Represent a continuous same-material path by **one** feature (e.g., a single multi-span $C^2$ `CubicSpline2D`) with one port and one contact law. Use separate ports only for genuinely distinct/opposing contacts (e.g., two groove flanks) or flight-separated features with a real open-air gap (e.g., `SplineRollerCoaster2D`'s ski-jump launch into a separate `Circle2D` catch bowl). Keep `gEntry = 0.0` and `blockNegativeEntry = false` (strict fail-closed refusal) unless you deliberately need a nonzero uniform shifted clearance `h = gap + gEntry` or an explicit one-sided-sheet policy (`blockNegativeEntry = true`). Never mask overlapping-feature energy jumps with entry bookkeeping.
2. **Explicit spatial `fn` wiring (`useFnInput = true`):** Always wire `useFnInput = true` + `connect(stop.fn, port.fn)` (or `outerFn`/`innerFn` on `CircularVGroovePort3D`) in frictional 3-D assemblies. This ensures `UnilateralStop1D(frictionInImpact = false)` keeps impacts strictly frictionless (`Ft = 0`, `der(heat) = 0`) and fails closed if an external `fn` exceeds `actualNormalLoad` or acts during flight.
3. **Fail-closed ambiguity, unloaded singularities & two-wall channels:** Split opposing groove walls into separate features (`CircularVGroovePort3D` or two opposite-`side` `PlanarCurvePort`s). Certified unloaded medial-axis/focal singularities (requiring free-side signed clearance `d > R + loadMargin`, `dist > R + loadMargin`, `secondDist > R + loadMargin`, and `pre(gap) > 0` on any transition from an exact branch) are handled cleanly via a port-local constant inactive branch (zero-load guarded); `UNRESOLVED` queries and any potentially loaded or compressed `AMBIGUOUS`/`DEGENERATE` states always fail closed. Note that `blockNegativeEntry = true` requires `useAvailable = true` (explicitly refused otherwise).
4. **Physical–visual consistency & watertight STLs (`tools/track_meshes.py`):**
   - `ParaboloidView` (`unit_paraboloid_rect.stl`, scaled `(sqrt(H/a), sqrt(H/b), H)` with `heightScale = H` at axis-edge midpoints and `2*H` at corners) matches `Paraboloid3D`'s exact rectangular chart `[-sqrt(H/a), sqrt(H/a)] x [-sqrt(H/b), sqrt(H/b)]` with zero ghost corners. `CircularVGrooveView` (`unit_vgroove_ring.stl`, scaled `(Rc, Rc, Rc*tan(alpha))`) matches full-ring `CircularVGroovePort3D`. Vertices are affine-exact under arbitrary positive scaling (triangle interiors retain finite-facet discretization error, audited via `max_surface_facet_deviation`, and displayed shell thickness is visual only). Warm `-override` / `param_panel.py` sliders reshape physics and 3-D meshes together with zero rebuild.
   - For custom `CubicSpline2D` tracks or open 3-D shells, generate deterministic watertight STLs via `tools/track_meshes.py` (`extrude_planar_curve`, `thicken_parametric_surface`, `verify_watertight`) and render with `TrackMeshView` (2-D) or `SurfaceMeshView` (3-D) using portable `modelica://` URIs. `sample_curve_derivative_bounded(..., strict = True)` raises `ValueError` if `max_depth` is exhausted without meeting its sampled chord/angle criteria (empirical sampled criteria, not a rigorous global analytic error proof).
   - Bind top-level tunable scalars into `Geom.Spec(...)` (never override a bound record field directly like `port.spec.a`). Worked showcase models: `experiments/curved-contact-v1c/CurvedContactV1C/{SplineRollerCoaster2D, SpinningParaboloidBowl3D, BankedCircularVGroove3D}.mo`.

### 12.1c Compliant calibration & rigid-limit qualification (`tools/compliant_contact.py`)

Choose the contact formulation from the **observable the problem asks for**:

| Formulation | Use it when | Qualification requirement |
|---|---|---|
| `CompliantStop1D` | Deformation, contact duration, or force history matters, or several contacts carry load concurrently and a compliance model is physically acceptable. | Calibrate $(c, d)$ against $m_{\rm eff} = 1/W_{nn}$; run the 3-gate rigid-limit audit below before claiming any rigid-like outcome. |
| `UnilateralStop1D` | An isolated regular contact must impact, sustain a compressive reaction, and release in one continuous run. | Refine `tau` and check impulse and downstream observables; verify no second impact enters the pulse window. |
| Offline exact impulse solve (§12.2 / §14) | An instantaneous velocity jump, support impulse, or coupled activation decision under a declared impact law is required. | Include all participating rows and persistent constraints; use `bilateral_activation` / `plastic_projection` and cross-check with `mech_sb`. |

**Exact isolated calibration for `CompliantStop1D` (`tools/compliant_contact.py`):**
- Unlike MSL `ElastoGap` (`n = 1`), which clamps damping symmetrically (`|f_d| <= |f_c|`) and has large-damping asymptote $e(\beta) \sim 1/(\sqrt{2}\,\beta)$ ($\beta = d/\sqrt{c\,m_{\rm eff}} = 2\zeta$), `CompliantStop1D` uses one-sided non-adhesive clipping `N = max(0, c*delta - d*gapRate)`. Under zero external load and constant $m_{\rm eff} = 1/W_{nn}$, its exact restitution is $e(\zeta) = \exp(-2\zeta\,\phi(\zeta))$ for all $\zeta \ge 0$ ($\phi = \arccos\zeta/\sqrt{1-\zeta^2}$ for $\zeta<1$, $\phi(1) = 1 \Rightarrow e(1) = e^{-2} \approx 0.1353$, $\phi = \operatorname{arccosh}\zeta/\sqrt{\zeta^2-1}$ for $\zeta>1$, decaying as $\sim 1/\beta^2$).
- Neither law reaches $e = 0$ at finite damping (`damping_for_restitution` refuses $e \le 0$ fail-closed).
- `predict_clipped_kv_impact(c, d, m_eff, v0, external_normal_force=...)` distinguishes **force release** $t_{N=0} = 2\phi/\omega_0$ (with residual compression $\delta_{\rm sep} = 2\zeta e v_0/\omega_0$) from **geometric clearance** $t_{\rm clear} = t_{N=0} + 2\zeta/\omega_0$ (by which the remaining spring energy $\frac12 c\delta_{\rm sep}^2$ converts entirely to clipped-unloading heat), tracks the $\zeta = 1/2$ crossover from interior force peak to onset limit $N(0^+) = d v_0$, and flags gravity/external-load breakdown via $F_{\rm ext} t_{\rm clear}/(m_{\rm eff} e v_0)$.
- Reconstruct active penetration from public channels via `reconstruct_active_delta(stop.h, stop.active)` — never use raw `port.gap` on finite-surface ports where `gap` can be negative while unavailable.

**Three-gate rigid-limit qualification protocol (`tools/compliant_contact.py`):**
Energy and momentum closure can hold on completely wrong compliant trajectories (e.g., `SplineRollerCoaster2D` at default `cNorm = 5e4` flips final disk ordering while closing `E_tot` to `2e-6`). Before calling a compliant observable rigid-like, pass all three gates on a **single consistent causal window and contact set per observable**:
1. **Gate 1 — Independent numerical refinement (`audit_numerical_refinement`):** Tighten DASSL `tolerance` (at fixed `step_size`) and refine output `step_size` (at fixed `tolerance`) independently at fixed stiffness (confounded refinement is refused); check declared observables, retained event signature, matched pulses (`delta_max`, `N_max`, `impulse`, matching `min_pulse_impulse` to the topology threshold), and full-support pulse coverage (`n_scheduled_interior` counting present timestamps, `max_dt_fraction` including any non-zero onset bracket).
2. **Gate 2 — Absolute stiffness & geometric penetration (`audit_stiffness_convergence`):** Sweep $\ge 3$ geometrically spaced stiffness multipliers ($r \ge 2$) at a documented damping policy; require complete contact penetration budgets ($\delta_{\max}/\ell_{\rm geom}$, $\max_t \delta|\kappa|$), stable event topology, log-normalized shrinkage, no sign reversal above noise, and exact empirical power-law remaining bias (no upward order clamping; slow/divergent orders fail closed).
3. **Gate 3 — Relative-stiffness ratio sensitivity (`audit_ratio_sensitivity`):** Independently qualify perturbed stiffness-ratio paths at tolerances $\le$ Gate 3 tolerances and evaluate pairwise separation bounds `diff ± u_pair`. A common stiffness multiplier explores only one finite constitutive path:
   - `CONVERGED_RIGID_LIKE`: topologies match and every pair satisfies `diff + u_pair <= tol` (or an explicitly verified isolated single contact; e.g., `SplineRollerCoaster2D` pre-strike `t_pair12` at `tol = 8 ms`, or the plastic–plastic `ThreeDisksThread` control at $\zeta = 16$).
   - `CONVERGED_PATH_DEPENDENT`: resolved topologies differ or at least one pair satisfies `diff - u_pair > tol` (e.g., Problem 76 `ThreeDisksThread` across finite elastic/damped paths $\kappa \in \{10^{-4}, 1, 10^3\}$ approximating the distinct sequential-elastic and simultaneous-inextensible idealizations, and `SplineRollerCoaster2D`'s overlapping `pair12 + b2Catch` bowl pinch).
   - `INCONCLUSIVE_WITHIN_PATH_UNCERTAINTY` / `RATIO_UNEXPLORED`: fail-closed verdicts when `diff - u_pair <= tol < diff + u_pair` or when a multi-contact single-path audit lacks `declared_ratio_only = True` (`CONVERGED_DECLARED_RATIO`).
   - Worked 4-suite qualification (including adversarial regressions): `experiments/compliant-rigid-limit/README.md`.

### 12.1d Plane-first exact 3-D pure rolling (`Sollab.Mechanics.SpherePlaneRollingPort`)

For **sustained, initially compatible pure rolling** of a spherical outer shell (radius `R`, connector `sphere` at the geometric center; arbitrary body inertia and offset COM allowed) on a stationary, translating, rotating, or 3-D precessing rigid plane without regularized-friction creep pumping, use self-contained **`Sollab.Mechanics.SpherePlaneRollingPort`** (no separate `UnilateralStop1D` required):

- **Kinematics & constraints:** Reuses `Plane3D.Spec` (plus optional `useCircularPatch = true` + `patchRadius` for round turntables and optional conditional `BooleanInput regionValid` via `useRegionInput = true`). Enforces three acceleration-level rows in the carrier frame (`der(normalSpeed) + 2*wNormal*normalSpeed + wNormal^2*gap = 0`, `der(u1) + kTan*u1 = 0`, `der(u2) + kTan*u2 = 0`), capturing full 3-D moving/precessing-plane transport terms automatically with default `Modelica.Mechanics.MultiBody.Parts.Body`. Normal pivot spin is free (zero normal contact torque).
- **Traction feasibility & guards:** Traction checking is enabled by default (`checkTraction = true`, adjustable `mu = 0.35`); set `checkTraction = false` for ideal unlimited-traction investigations. Fails closed at `t = 0` on incompatible gap, normal speed, slip speed, off-patch placement, tensile `N < -NTol`, or excess traction. During runtime, cleanly terminates (or latches `contactLost` / `slipTriggered` / `exitedSurface` and first-crossing times `tContactLost` / `tSlipTriggered` / `tExitedSurface` and continues when `stopOn* = false`) on tensile contact loss, traction exhaustion (`mu*max(0, N) - FtMag < -FtTol` while `N >= -NTol`), or plane-patch exit (`patchTol` is mapped to physical perpendicular edge margins `duTol`, `dvTol`). `requiredMu` is physically meaningful only when `requiredMuValid` (`N > NTol`) is true.
- **Compatible initialization helpers:** Use `SpherePlaneRollingPort.compatibleSpin(vCenter_0, vSurface_0, n_0, R, spinNormal = 0)` or `SpherePlaneRollingPort.compatibleCenterVelocity(wSphere_0, vSurface_0, n_0, R)` (where `vSurface_0` is the carrier material velocity at contact point `P` in world coordinates; both normalize non-zero `n_0`).
- **Scope boundary:** Keep `SphereSurfacePort` for sliding, impacts, or curved `BaseSurface3D` surfaces; general 3-D stick–slip transitions and curved-surface exact rolling remain out of scope. Canonical example: `Sollab.Examples.SphereOnTurntableRolling`; qualification: `experiments/plane-rolling-3d/README.md`.

### 12.2 Fallbacks and exact verification (older formulations)

Use these only where §12.1 does not apply or an independent exact check is wanted. They need more authoring (restarts, impulse algebra, latches).

**Use the constraints active during the strike to compute the impulse.** An ideal rolling constraint can transmit a ground impulse and couple translation to spin throughout a strike. A finite spring force integrates to zero impulse over an instantaneous reset. Keep its extension continuous and let it accelerate the attached masses during the following motion.

| Situation | Route and author effort | Limits and checks |
|---|---|---|
| Free-body strike, with or without spring loads | Detect closure on approach and use `reinit` on the independent component velocities. For two equal masses in an elastic head-on strike, swap their pre-event velocities. | Supply the impact law. Leave positions and velocities of bodies subject only to finite forces continuous. |
| Strike on a constrained mechanism | For an exact jump with unchanged bilateral constraints, use the symbolic port mobility below and restart. For a finite-duration collision, add compliant contact at the mechanical port. | Verify dependent velocities after initialization. Compliance needs stiffness, damping and time resolution. |
| Repeated impacts | For rigid rebounds, rearm on separation and specify a cutoff and a supported rest mode. For finite-duration contact, connect an MSL `ElastoGap` and resolve each contact episode. | Quantify the omitted rigid tail. For vertical flight under constant gravity, if the first suppressed launch speed is u and restitution is constant (0 ≤ e < 1), remaining flight time is 2u/[g(1−e)] and maximum omitted height is u²/(2g). For compliant settling, check the final contact load. |
| Smooth release from a surface | Terminate at loss of compressive reaction and transfer the lab state to a flight model. For a circular support the body **leaves and does not re-enter**, a radial `Prismatic` and one-way `Brake` can hold the radius, then unlatch once at zero reaction (`when not pre(released) and N <= 0`). It is **not** a unilateral tether. | The chain needs two solves and an explicit state map. The latch is one-shot only: verify static capacity, `not pre(released)`, locking before release, and clearance afterward. For a string that can go slack and re-tension, use `ElastoGap` or §14's two-phase slack/re-tension chain, and guard `r <= L` fail-closed on any tether latch (see below). |
| Rigid re-entry or simultaneous unilateral impacts | Refuse at the boundary or analyse and qualify the specific active set and successor motion. | These cases have no qualified general route. Ordering independent pairwise resets can change the result. |

### Fallback: one-way radial latch scope and grazing guards

The radial `Prismatic` + `Brake` latch (`Hybrid.RadialLatch`) is a **one-shot release** for a support the body permanently leaves (such as sliding off a circular dome). It is **not** a unilateral tether:

- **Do not use it for slack-and-re-tension strings.** Once the brake opens, the radial joint has no upper stop at `r = L`. On a vertical pendulum ($m=1\text{ kg}$, $L=1\text{ m}$, $g=9.81\text{ m/s}^2$, $v_0^2 = 3gL$), the latch matches the cubic slack arc (`t_rel = 0.482216 s`, `r_min = 0.638285 m`), then silently flies past re-extension (`1.1774 s`) to `r = 3.0304 m` at `1.5 s`. For a string that goes slack and re-tensions, either use a unilateral `ElastoGap` radial tether (at `k = 10⁶ N/m`, `d = 0`: opens to `r_min = 0.638209 m` for `0.695193 s`, recaptures at `r_max = 1.00406 m` on `3gL`, and stays taut with zero slack samples across apices on `5gL` and `(5 - 10⁻⁶)gL`) or use §14's explicit slack-and-re-tension phases.
- **Fail-closed tether guard after release.** Whenever a one-way radial latch is used on an inward tether, latch and refuse `r > L + tol` outside `when` (`when released and radial.s > L + tol then escaped = true; end when; assert(not escaped, ...)`). Any near-apex trip on a grazing trajectory ($v_0^2 = 5gL$ with `releaseTol = 1e-5 N` or $v_0^2 = (5 - 10^{-6})gL$ at `stepSize = 1e-4 s`) otherwise escapes past `r = L` (`r = 1.176390 m` at `1.0 s`) without error. See the tracked `Hybrid.TetherLatch` negative control in [`Hybrid.mo`](../experiments/hybrid-events/Hybrid.mo).
- **Prevent re-triggering on zero noise.** Trigger the one-shot release with `when not pre(released) and tension <= releaseTol then released = true; tRelease = time; end when;`. Without `not pre(released)`, floating-point zero noise during free flight re-triggers the `when` block and overwrites a logged release time (`1.4713 s` instead of `0.4822 s`).
- **Step-halving check for narrow grazing windows.** Grazing excursions can be narrower than the output step: at $v_0^2 = (5 - 10^{-6})gL$, tension is negative around the apex for only `0.52 ms`. At `stepSize = 1e-3 s`, both `PlanarRope` and `RadialLatch` straddled the first apex (`0.6446 s`) and tripped only at the second (`1.9335 s`), while `stepSize = 1e-4 s` caught the first (`0.644326 s`). Repeat grazing checks after halving `stepSize` (or refining below the expected excursion width) before accepting a non-event.

### Exact route: constrained jump from symbolic port mobility

At zero gap, freeze the pre-impact pose and keep the existing bilateral constraints active. Expose one signed force input `push` at the strike point and one normal-rate output `rate` oriented toward increasing gap. Their product must equal the power delivered by the strike. Use OMC symbolic linearization (`--generateSymbolicLinearization`) at the measured incoming state with zero applied strike force. For rigid, force-affine dynamics with selected velocities linear in physical speed at fixed pose, the input column **W** gives the selected-state jump per unit impulse. The normal mobility **H·W = C_rate·B_push** (1/kg) also equals the strike-force feedthrough of a normal-acceleration output when exposed.

```python
op = operating_point(model, pre_impact_params, ["rate"])
i, r = op.inputs.index("push"), op.outputs.index("rate")
W = op.B[:, i]
mobility = op.C[r] @ W
incoming = op.row["rate"]  # H v⁻
assert incoming < 0 and mobility > 0 and op.D[r, i] == 0
J = -(1 + e) * incoming / mobility
delta_x = W * J
x_after = op.x0 + delta_x
```

Require a compressive impulse (J > 0). Map `x_after` in `op.states` order to the successor's independent start parameters. Positions stay continuous. Check the first native row for the selected states, dependent body velocities, and restitution (outgoing rate = −e × incoming rate). Check positive gap on departure for a rebound, or qualify sustained contact for zero outgoing rate. For a taut rope also check tensile transmission and post-impact tension. The [hinged rod and taut pair](../experiments/constrained-impacts/README.md) exercise these restart checks.

Geometry sets W and H at the strike pose. Geometry-rate and velocity-dependent acceleration biases stay finite and contribute no instantaneous jump. Several simultaneous strike rows can give a rank-deficient mobility matrix and non-unique impulse splits even when the post-impact velocities are unique. Check admissibility of the impulses and constraints. A newly taut rope changes the active set and needs a plastic-capture law at full extension, zero outgoing length rate and tensile impulse. mech_sb covers this activation. The [native free-pair capture](../experiments/transitions-b/verify_b0.py) uses the frozen mobility for the tensile impulse, then restarts with `PlanarRope(allowZeroTension = true)` at the measured full extension. This opt-in preserves the fixed-length constraint. It admits a zero multiplier but refuses a branch that would require compression beyond the configured tolerance. A previously slack segment needs its own free phase and capture event.

### Exact route: restart at a native event

For a diagnostic at a material point, use the body's pose to transform the local offset, or connect a sensor to that point. PlanarMechanics 1.7.0 requires both frames of a `FixedTranslation` to be connected. Reading `frame_b.x` alone leaves its connector open.

1. Require the expected termination message (for example, `release boundary` or `strike boundary`) and check the last native row. For release, verify that the compressive reaction approached zero from the supported side. For impact, verify zero gap and a closing pre-impact normal rate.
2. Record one **(next-phase start parameter, next-phase native observable, value)** triple per independent start. At smooth release the value is the terminal lab-frame state. At a strike copy positions and use the computed post-impact velocities. For example, a free PlanarMechanics body takes `x0,y0` from `bead.r[1:2]`, `vx0,vy0` from `bead.v[1:2]`, and `phi0,w0` from `bead.phi,bead.w`. Carry a moving support's own position and velocity as well.
3. Map lab data to the receiving component's coordinates. For a `Prismatic`, project the displacement and velocity of frame B relative to frame A onto the joint's world unit axis to obtain `s,v`. For a `Revolute`, subtract frame A's angle and spin from frame B's to obtain `phi,w`, preserving the angle branch. Use the physical joint attachment points. In the geared wheel restart, initialize only wheel and projectile positions and speeds, then check that the gear reconstructs the predicted spin.
4. Apply fresh overrides and compare **every triple** with the first native row, including pose and velocity in physical units. Check dependent constraints and the departure mode. For a smooth release verify nonpenetration through the flight. With zero-based phase clocks, global time is the accumulated duration of earlier phases plus the current local time. Apply the same offset to any time-dependent driving signal. Keep independently overridden start parameters on literal defaults. The pinned OMC executable can reject a runtime override of a parameter whose default is bound to another parameter. Check the runtime log for rejected overrides before treating the result as evidence.

### Exact route: independent oracle or direct jump with mech_sb

When the mass matrix and active velocity rows are known, use mech_sb at commit `8ba3886` in the phase driver. Use Python ≥3.10 and SymPy ≥1.12, with the pinned package installed or its source on `PYTHONPATH`. The author chooses independent restart coordinates, orders the generalized velocities consistently with the mass matrix and rows, and supplies the active set and row signs. The wheel example uses velocities ordered as wheel translation, spin, projectile translation, with the rolling constraint explicit.

```python
from physics_sandbox import solve_constraint_activation_impulse

rows = [rolling_row, strike_row]
jump = solve_constraint_activation_impulse(M, rows, v_before, restitution=e)
v_after = jump.post_velocity
impulses = jump.multipliers
```

Use independent rows and orient the strike row H toward increasing gap. At closure require H·v_before < 0. Check a compressive strike multiplier, zero rolling rate on both sides and H·v_after = −e H·v_before. Confirm separation for a rebound or qualify sustained contact for zero outgoing rate. The solver applies one restitution coefficient to the rows. A satisfied bilateral row has zero incoming rate and retains zero outgoing rate.

Verify a runtime jump against an independent balance or a separately derived native reset. Calling the same kernel again supplies no independent oracle. Use a whole mech_sb scene as a driver or reference when its geometry, constraints and contact law already describe the apparatus (for example, `integrate_with_impacts` for a rigid floor). Keep release localization in the native model when the available scene describes a different support.

### Exact route: rough impact and sustained friction

For routine rough impacts use §12.1 (`frictionInImpact = true`, energetic restitution). For an independent instantaneous check of a disk striking a fixed plane, first try the impulse that arrests tangential slip. Test its cone condition |J_t| ≤ μ_J J_n with compressive J_n. Otherwise use the signed sliding impulse opposing slip. **μ_J** bounds the tangential impulse during impact. At sustained-contact entry, even exact tangential arrest requires a fresh static-reserve check, μ_s N − |T_required| ≥ 0, with an admissible normal load. **μ_s** determines whether sticking can be maintained under the new loads. **μ_k** sets the friction force opposing sustained sliding. See mech_sb's `solve_planar_impact_exact` for the impulse branch and `prepare_planar_impact_contact_dynamics` and `planar_impact_contact_entry._check_entry_residuals` for entry checks.

### Exact route: passivity of rough-impact candidates

Newton restitution prescribes a ratio of normal separation speed to approach speed. Use it for a measured speed law on the specified mechanism. Cone membership and outgoing slip qualify a candidate branch. **Before accepting a passive strike with stationary ideal supports, require finite ΔK = K⁺ − K⁻ ≤ ε**, with ε an explicit energy tolerance (here 10⁻¹⁰ J). Compute both energies from physical body velocities at the same pose and independently check ΔK = ½(u⁻ + u⁺)·J. Refuse a candidate that gains energy beyond tolerance.

The [guided-disk control](../experiments/constrained-impacts/verify_review.py) gives an example at e = 0.9, μ = 0.2. The endpoint arrest fits the cone yet gains 41/300 J. Kinematic restitution is inadmissible for this passive strike. When the material assumption concerns recovered compression work, a Stronge-type law specifies the ratio of recovered to absorbed normal work as e_E² and integrates slip and stick during the impulse. The published sliding-to-sticking calculation with e_E = 0.9 gives ΔK = −367/525 J. This represents a different law and calibration. [Matched calculation](https://github.com/physicsvigilante/mech_sb/issues/1#issuecomment-7351426011)

### Exact route: energy and worked examples

For an instantaneous event, pass the incoming and outgoing CM states to [`check_event_balance`](../tools/event_balance.py). Select mass, linear momentum, angular momentum or kinetic energy by supplying tolerances in kg, N·s, N·m·s or J. Declare zero mass transfer, an empty impulse list or an empty energy-transfer map explicitly where the selected balance requires it. Set one angular reference and include the impulse application points and any free couple. Use negative joules for a loss and positive joules for prescribed kinetic-energy input. Check the physical event law and successor admissibility separately.

For compliant contact, §10's ledger counts stored `ElastoGap` energy as `f_ref*p*(p/s_ref)^n/(n+1)`, with `p = max(s_rel0 - s_rel, 0)`, and integrates native `lossPower` for heat. Refine the output grid until both integrated heat and budget closure meet the chosen tolerance. For a rigid reset the ledger assumes continuous conservation and has no impulsive loss term. Check each jump explicitly with pre/post kinetic energies, continuous potential energy and any prescribed impulsive work. For an isolated passive strike, K_before − K_after is the impact loss. Close the continuous budgets on either side separately.

Copy the [component models](../experiments/hybrid-events/Hybrid.mo) and [native restart and checks](../experiments/hybrid-events/verify.py) for authoring. The earlier [impacts](../experiments/impacts/README.md) and [contact-release](../experiments/contact-release/README.md) studies use hand-written equations as investigation scaffolding. They document the rigid cutoff and alternative release formulations. General compliant contact between planar frames still needs a distance-to-force adapter that transmits the contact forces and moments at the application points. The worked radial and geared ports cover specific geometries.

### Compliant option: smooth point contact on a moving straight face

Attach `Sollab.Mechanics.PointLinePort.line` at a point on the face, with local +x tangent and +y outward. Attach `point` directly to a body frame or use a native `FixedTranslation` to reach a material tip. Connect `datum` and `normal` to the a and b flanges of an MSL `ElastoGap(s_rel0=0)`. The gap is positive in free flight. The line extends infinitely in both directions. Each body retains its angular freedom. Two opposing ports on one carrier form the walls of a straight channel. The same compliant law fits `PointCirclePort` and `CircleLinePort` for curved surfaces.

The port projects the frame separation onto the rotating normal. Its derivative therefore includes the line's angular velocity. The line receives the opposite force at the projection of the point onto the line. Translating the application point along the normal leaves its moment unchanged. Total connector power vanishes. Count elastic storage and native `lossPower` in the attached law as in §10.

For a linear spring (`n=1`) with constant projected inverse mass W, set `m_eff=1/W` and hold `d/sqrt(c*m_eff)` fixed when raising stiffness. MSL clips its damper force to the spring-force magnitude. Calibrate restitution with that clipped law or its normalized compression ODE, x″ = −x − clip(βx′,−x,x), x(0)=0, x′(0)=1, β=d/sqrt(c*m_eff). At first return to zero, e=−x′. At β=0.2 the verified e is 0.758629. Contact duration and penetration scale as 1/sqrt(c) for fixed approach speed and constant W. Measure the actual rebound when the effective mass varies during contact. Resolve each contact episode in both solver and output grid. Select Cartesian free-body states and give `ElastoGap.stateSelect` a lower priority when sweeping face orientation through vertical.

[Moving wedge example](../Sollab/Examples/ObliqueWedgeImpact.mo) · [Fixed wall, incline, opposite walls and rotating-face verification](../experiments/planar-impact/verify.py)

### Exact route: rough strike with retained bilateral constraints

1. At contact freeze the pose, retain the hinge, guide or other bilateral constraints, and measure incoming relative material-point speeds u=(vn,vt), with vn<0. Apply equal and opposite normal/tangential efforts at the contact. Power into the mechanism is fn·vn + ft·vt. Expose both rates as outputs.
2. Symbolically linearize with zero applied strike force. Select columns of B by effort names and rows of C by rate names. Require zero rate feedthrough and form W=C·B in that order. Check symmetry and positive mobility. The full-rank arrest trial solves W·J=(−(1+e)vn,−vt). Require compressive Jn and |Jt|≤μ_J·Jn. If rows are dependent (e.g. a hinged rod tip against a fixed floor), check consistency and impulse indeterminacy before choosing a law.
3. For sliding, let s be the direction of slip, h=(1,−μ_J·s), and J=h·[−(1+e)vn/(W_n·h)]. Require a positive denominator and compressive normal impulse. Check that outgoing slip agrees with the assumed direction. At zero incoming slip test feasible directions. Reject inadmissible candidates or ambiguous mode choices. At the cone boundary the two branches should agree. This is a specified instantaneous Newton restitution and impulse-cone model.
4. Apply B·J to the selected state at fixed pose. Restart through the native initial conditions and check both relative speeds against u+W·J, dependent velocities, and the kinetic-energy change J·(u+W·J/2). For stationary ideal supports require finite ΔK ≤ ε before admitting a passive jump. Refuse a kinematic-restitution candidate that exceeds the energy tolerance. Read support impulses from signed force-to-reaction feedthrough times J, or differences of unit-force support reactions at the same state. Remove bias loads. Check the supports using total momentum.
5. If vn⁺>0 the bodies separate. For plastic normal entry with zero slip, evaluate the free relative acceleration at the **post** state and solve W·(N,T)=−a_free. Require N≥0 and reserve μ_s N−|T|≥0 for sustained sticking, then initialize the supported continuation. A negative reserve requires a different continuous mode. For nonzero slip test the sliding contact law and normal feasibility.

The guided disk gives rail impulses −8 N·s (arrest) and −129/26 N·s (slide), meeting at μ_J=12/41. In the [hinged arm and sliding cart](../experiments/planar-impact/RodOnCart.mo), W=[[0.64,0.48],[0.48,0.86]] per kg. For u=(−1.6,−1.6) m/s and e=0 the threshold is 8/19. On arrest, the supported state requires (N,T)=(9.25,1) N with the fixture's gravity and drive. At μ_s=0.15 it has 0.3875 N in reserve. At μ_s=0.08 the deficit is 0.26 N.

### 12.3 Bilateral capture, dynamic locking, and release (`BilateralLock1D`, `RotationalLock1D`, `FrameLock2D`)

For permanent attachment, dynamic joint locking, start-locked detachment, or release in a **single run** (without duplicate bodies, hand-derived composite inertias, or manual momentum `reinit` equations), compose the three acceleration-level bilateral lock components sharing `UnilateralStop1D`'s `Free / Arrest / Hold` architecture:

| Component | Connector | Use for |
|---|---|---|
| `Sollab.Mechanics.BilateralLock1D` | 1-D translational `Flange_a` | Locking/releasing `Prismatic(useFlange = true)`, `PlanarRope(useLengthPort = true)` (`slackPort`), `PointLinePort.normal` (point captured to slide on a line), or 1-D rails. |
| `Sollab.Mechanics.RotationalLock1D` | 1-D rotational `Flange_a` | Locking/releasing `PlanarMechanics.Joints.Revolute(useFlange = true)`, `MultiBody.Joints.Revolute(useAxisFlange = true)`, shafts, or double-pendulum knees. |
| `Sollab.Mechanics.FrameLock2D` | Planar `Frame_a` / `Frame_b` | Geometry-agnostic planar **Pin** (`weld = false`, 2 translational rows) or **Rigid Weld** (`weld = true`, 3 rows) capture, hold, and release between any two moving/loaded bodies. |

- **Trigger vs. anchor contract (`FrameLock2D`):** Wire `engage` to any existing geometry port (`PointLinePort`, `CircleLinePort`, `CircleCirclePort`, `PointCirclePort`, `PlanarCurvePort` with `normal`/`tangent` left unconnected for zero wrench) or to any kinematic/time/angle expression. The trigger specifies **when** to engage; **`frame_b`'s origin specifies where the reaction acts** (pin pivot and `tauWeld`/`maxTorque` reference point, transferred to `frame_a` with exact moment arm `r_b - r_a` and zero spurious world torque). Use `FixedTranslation` on `frame_b` for eccentric rim/tip anchors.
- **Start-locked separation (`lockStart = true`):** Initializes directly in `Hold` mode (asserting consistent zero initial relative velocity, `release(0) = false`, and initial reaction within `maxForce`/`maxTorque`) and detaches cleanly on `release`, `maxForce`, or `maxTorque`. Starting with `lockStart = false` and `engage(0) = true` (while `release(0) = false`) fails closed at initialization.
- **Fail-closed guards & release semantics:** Incoming relative velocities are sampled once at Arrest onset (`a = -v(t0)/tau` for duration `tau`; check `O(tau)` convergence via `tau/10`). Residual velocities are checked against separate linear (`vExitTol`) and angular (`wExitTol`) bounds both at Arrest exit **and continuously in Hold mode** (catching coincident midpoint or exact-exit external velocity resets), alongside continuous Arrest-mode excursion checks (`maxArrestDisp`, `maxArrestAngle`, `maxFrameRotation`) and pulse representability (`time + tau > time`). Release takes priority over engagement (suppressing Arrest in Free mode while `release = true`), is irreversible within one event instant, gates `maxForce`/`maxTorque` strictly to `Hold` mode, and requires a cleared `engage` signal before recapture when `allowRecapture = true`.
- **Scope & offline verification:** Qualified for individually qualified captures and explicitly qualified **full-rank** perfectly plastic simultaneous active sets ([bilateral-capture qualification](../experiments/bilateral-capture/verify.py)). For overlapping elastic/unilateral shocks, arbitrate engagement requests using `capturing` / `UnilateralStop1D.mode == 2`. For statically indeterminate/redundant active sets (where single-run reactions split arbitrarily), audit mobility rank offline via `unilateral_impact.check_active_set_rank` / `bilateral_activation` and cross-check against `mech_sb` (`solve_constraint_activation_impulse`) or use the exact two-phase restart route (§14).

## 13. 1-D Open-System Variable-Mass Mechanics (`Sollab.Mechanics.OpenMass1D`)

Use `Sollab.Mechanics.OpenMass1D` whenever mass enters or leaves a 1-D translational control volume (finite-burn rockets, braking thrusters, swept accretion in stationary or moving ambient media) while composing directly with standard MSL `Translational` components (`Spring`, `Damper`, `Force`, `Mass`, `Fixed`) via `flange_a` and `flange_b`.

- **Sign conventions:**
  - `q = dm/dt` is the signed mass inflow rate: **`q < 0`** for ejection (mass leaving the control volume), **`q > 0`** for accretion (mass entering).
  - `v_stream` is always the **inertial-frame velocity along `+s`** of the crossing stream. For exhaust ejected at speed `v_rel > 0` in the `-s` direction relative to the body, set `q = -m_dot` and `v_stream = body.v - v_rel` (thrust `F_thrust = q*(v_stream - v) = +m_dot*v_rel`). For braking ejection toward `+s`, set `v_stream = body.v + v_rel`. For forward sweeping of a medium moving at `v_medium`, set `q = rho * A * max(body.v - v_medium, 0)` and `v_stream = v_medium`.
- **Control-volume balances & observables:** `OpenMass1D` integrates `der(m) = q` and `der(p) = F_flange + m*g_axis + q*v_stream` (`p = m*v`) and exports instantaneous rates (`P_conv`, `P_int`, `P_flange`) and cumulative ledgers (`P_stream`, `J_grav`, `J_flange`, `momentumResidual`, `E_conv`, `E_int`, `W_flange`, `energyResidual`). Positive `E_int` (`q < 0`) is propulsive mechanical work released; negative `E_int` (`q > 0`) is inelastic mixing dissipation.
- **Guards & limits:** `m_min > 0` and `m0 >= m_min` are asserted at initialization and `m >= m_min` is asserted fail-closed at runtime outside `when`. Strictly 1-D with constant uniform `g_axis`; rotational and multi-dimensional open-system terms are out of scope.
- **Worked examples:** `Sollab.Examples.VerticalRocketBurn1D` (finite burn, burnout, and apogee) and `Sollab.Examples.AccretingCartSpringDamper1D` (swept accretion composed with MSL `Spring` and `Damper`, recovering the exact Galilean-invariant closed form at `c = 0, d = 0`). Both close in §10's `energy_ledger`.

## 14. Topology changes and state handoff

**First check whether one run with the contact and bilateral-lock library (§12.1, §12.3) covers the transition**: wall lift-off, release from a surface, slack and re-tension, capture and bounce, full-rank permanent pin/weld capture, dynamic joint locking, and detachment all do. Phase handoffs below remain for changes the single-run library does not model: explosions, launch from a finite edge into a different model, rank-deficient/indeterminate multi-contact jumps, and exact instantaneous verification.

The [native B recipes](../experiments/transitions-b/verify_b.py) use ordinary component assemblies on both sides of each event. Check the native termination reason and the physical boundary, map the event state, audit the jump, then verify each independent start and the dependent states in the first native row.

| Transition | Component recipe and checks |
|---|---|
| Wall lift-off | Hold the compressed end against a fixed wall until its compressive reaction goes to zero. Restart two native masses joined by the same spring with continuous pose and speed. With `ElastoGap`, initialize its compression against the initial spring load and refine the contact stiffness. Include both springs' stored energy. |
| Ledge launch | Terminate a horizontal slide at the physical edge with positive outward speed. Transfer the lab-frame pose and velocity to a free body in the same gravity field. This point-of-release idealization takes the edge as a datum, with no transient corner pivot. |
| Sticking capture and ballistic pendulum | Terminate at coincidence of the attachment point and the particle. Compute the total mass, mass-weighted CM and CM inertia by the parallel-axis theorem. For a fixed pivot, conserve angular momentum about that pivot to get the common angular speed. The pivot can supply a linear impulse. Check positive kinetic loss and the subsequent swing energy. |
| Explosion | Transfer the parent pose to a native array of fragment bodies. Choose relative velocities with zero mass-weighted sum, scale them for the prescribed energy gain and add the parent velocity. Check total mass, vector momentum, energy gain and the CM's continuation in flight. This example starts from a nonspinning point parent. |
| Slack and re-tension | Stop the taut model as its required tension turns compressive. Fly with gravity and arm the full-extension event after entering the slack region. At outward full extension remove the outward radial relative speed by a tensile impulse. For a fixed pivot, tangential speed is unchanged. Restart the fixed-length rope in capture mode, check the measured length and zero outgoing radial speed, and keep the later slack guard active. |
| Pendulum strike | Keep both hinges in the frozen linearization of §12. Apply equal and opposite forces along the bob-to-bob normal, and use the derivative of the separation as the conjugate port rate. Compute the restitution impulse, restart the selected hinge states, and verify the new gap trend and positive support loads. |
| Continuous chain pickup | Feed `OpenMass1D` with `q = lambda * max(v, 0)` and `v_stream = 0` for stationary links swept from a horizontal bed. Stop at the end of the available chain. Compare mass against traveled length, momentum against its initial value and mixing heat against the lost kinetic energy. This omits discrete-link and pile dynamics. |

Use absolute physical tolerances in the jump audit. Restart positions come from the event row. A derived velocity or physical parameter belongs in the map only after the chosen impulse or energy balance has been checked.

`phase_transfer(run, bindings, atol=...)` handles the repeated restart step. Supply a callback that runs the successor with `**overrides` and returns named native trajectory columns. Pass a mapping such as `{"vx0": ("body.v[1]", vx_at_event)}`. The helper checks the first value of each bound column. Keep the termination and physics checks in the calling recipe, where the choice of conserved quantities is explicit.

For a new taut segment on an existing guide, impose the retained rows and the new length row together. Check position continuity, every old velocity row, outgoing length rate, tensile impulse and event energy. Read tension from the initialized successor over its supported interval. See the [retained-guide capture](../experiments/constrained-impacts/README.md). For a continuous time plot, add the previous phase's terminal time to the successor's relative clock in the caller.

### Rope length port: slack, capture and coupled unilateral events

`PlanarRope(useLengthPort = true)` replaces `L_total = L0` by a lossless 1-D port: `slackPort.s - datum.s = L0 - L_total` and `T = slackPort.f`. The attached MSL law decides tension and slack; the route, wrap and penetration guards stay fail-closed and assume the string stays **captive on its route** while slack. With the port the tension check refuses only compression. Worked problems and evidence: [rope length port](../experiments/rope-length-port/README.md).

| Intent | Wiring |
|---|---|
| Slack and re-tension in one run (preferred) | Ground `datum`; `UnilateralStop1D` on `slackPort` (exact release, energetic capture, no stiffness) |
| Slack phase (exact chain) | Ground `datum`, leave `slackPort` free (T = 0); stop with `when rope.slack <= 0`. Use `useInitialSlack = true` and `slack_start`, or `useInitialLength = false` with `L_fixed` |
| Compliant slack and re-engagement in one run (soft string) | Ground `datum`; MSL `ElastoGap(s_rel0 = 0)` from the ground to `slackPort` |
| Rim-fixed winding drum | `IdealGearR2T(ratio = ±1/r)` from the drum to `datum`; fix `slackPort` (ideal) or put the gap law between a **stationary** reference and `slackPort`. The true gap is `slackPort.s`, not `rope.slack`. A law across `datum` and `slackPort` cancels the payout |
| Effort probe for an event | Ground `datum` (or keep the drum gear), drive `slackPort` with an input `Force`; the gap-rate output is `-rope.L_rate` (fixed datum) or the true `slackPort` rate (moving datum) |

**Exact event (frictionless, plastic).** At the event pose build a probe with the genuine bilaterals retained and each zero-gap unilateral row (rope ports, floor or table flanges) replaced by an input effort and a gap-rate output, oriented toward opening. Then:

1. `op = operating_point(model, starts, tension_free=("rope",))` and `W, u = unilateral_impact.mobility(op, efforts, rates, feedthrough_tol=...)`, inputs and outputs **by name**.
2. `plastic_projection(W, u, velocity_tol=..., impulse_tol=...)` solves 0 ≤ J ⟂ u + WJ ≥ 0 for at most three rows. It reports the active, released and **undecided** rows (J = 0 and zero outgoing rate; settle these by the successor's free normal acceleration), merges index sets that give the same jump, checks non-penetration on every row and withholds impulses when the loaded rows are dependent.
3. Map `x0 + B J` to the successor's starts with `phase_transfer`, cross-check the declared active set against mech_sb's `solve_constraint_activation_impulse`, and audit with `check_event_balance`. A taut zero-tension coast uses `allowZeroTension`.

Restitution, friction, tangential impulses and driven brakes are refused or out of scope. The port energy change is the kinetic change only for stationary references; with a moving datum add the source's work.

**Compliant accuracy is per observable.** Claim a compliant result only for a named quantity in a stated window after passing the 3-gate rigid-limit audit in §12.1c (`tools/compliant_contact.py`: independent tolerance/grid refinement, stiffness & geometric/curvature penetration convergence, and relative-stiffness ratio sensitivity for competing contacts). Note the law-specific damping scaling: MSL `ElastoGap` (`n = 1`) symmetrically clamps its damping force (`|f_d| <= |f_c|`), so refining stiffness `c` at fixed $\beta = d/\sqrt{c\,m_{\rm eff}} = 2\zeta$ converges to a nonzero restitution whose **large-$\beta$ asymptote** is $e(\beta) \sim 1/(\sqrt{2}\,\beta)$ (diverging if misapplied at small $\beta$; use `restitution_elastogap(zeta)` for general $\zeta$). By contrast, `Sollab.Mechanics.CompliantStop1D` uses one-sided non-adhesive clipping (`N = max(0, c*delta - d*gapRate)`), whose exact closed-form restitution $e(\zeta) = \exp(-2\zeta\,\phi(\zeta))$ decays faster ($\sim 1/\beta^2$ for $\beta \gg 1$, $e(1) = e^{-2}$) yet still never reaches $e = 0$ at finite damping (`damping_for_restitution` refuses $e \le 0$). In the rope-port experiment (`ElastoGap`), a rope that stays loaded after capture reproduces the plastic path to 9e-7 m at β = 50 (at β = 2 it keeps a ~1 cm error however stiff); a string left at zero tension after capture reopens during the coast, and its landing-speed error scales with 1/β (−6.8e-3 at β = 50, −5.3e-4 at β = 500, unchanged from c = 1e7 to 1e8). For textbook plastic answers use the exact chain; for multi-contact compliant limits with unknown stiffness ratios, vary the ratios as well (§12.1c).

Point masses held only by strings need their orientation fixed (rails) or their real spin inertia; never invent inertia for an eccentric mount. When two string lengths fix a point, the configuration has two mirror-image roots: give the point's body a start position on the intended side (PlanarMechanics `Body` defaults to `r(start = {0, 0})`, which can sit between the roots; `r` is in world coordinates, so on a moving carrier include the carrier's initial position) and check the initial position on every run, because initialization otherwise picks either root without warning.

## 15. Circular-track friction and corner contact

**Preferred:** a bead on a circular track, inside or outside, with friction is `PointCirclePort(inside = …)` + `UnilateralStop1D` + `Brake` (§12.1). A box on a floor is two `PointLinePort`s at its corners with one law each, so tipping and lift-off need no restart (frictionless or one rough corner; two sticking rough corners are statically indeterminate). A disk rolling or sliding on a curved track, inside or outside, is `CircleCirclePort` (§12.1). The recipes below remain as fallbacks and for exact threshold analysis.

See the [component assemblies](../experiments/transitions-b/CurvedTrack.mo) and the [native checks](../experiments/transitions-b/verify_c.py).

| Situation | Composition and checks |
|---|---|
| Kinetic friction on a circular track | Project the body cut force onto the inward normal of the concave guide. Drive the orbit's rotational `Brake` with `N / fn_max` and set its geometry factor to the bead's orbit radius, so its torque is the tangential force times radius. Guard the unilateral branch at `N = 0`. |
| Curved slip-to-roll | Gear the disk's relative-spin flange by `-R/r`. Connect the gear output to the `Brake` shaft and the orbit flange to the brake support. On the inner track the signed slip is `R*orbit.w + r*spinRel.w`; the brake's rate is `-slip/R`. Observe native lock, verify the static reserve after lock, and compare mechanical loss with heat. |
| Rolling off a hemisphere | With the fixed rolling gear, roll inside an open lower hemisphere up to its rim. Verify positive normal load and a static friction reserve until the edge. Release at the geometric endpoint and carry CM position, velocity, orientation and spin into flight. Check clearance from the rim. A convex track with falling normal load requires a separate traction check before lift-off. |
| Topple versus slip | For a candidate stationary support, extrapolate the holding wrench to the support plane. Compare the center of pressure with the footprint and the tangential force with `muS*N`. The first exhausted reserve identifies the first invalid support assumption. |
| Corner pivot and detachment | Put a `Revolute` through the active corner and stop when the fixed-pivot traction or geometry becomes inadmissible. For an already sliding corner, mount that revolute on a horizontal `Prismatic` with a load-dependent `Brake`. Guard the normal reaction's well-posedness and the second-corner boundary. At zero load, transfer the whole rigid body's state and verify clearance of every corner in flight. The worked stationary-pivot and sliding-detachment cases have independent initial states. |

For a transition from full-footprint rest, require positive N and track both pressure-center and friction margins. Activate an edge revolute only as the center reaches that edge with adequate traction. The independent corner-start fixture checks motion once the pivot is active. A continuous threshold-to-pivot handoff would require its own event and restart check.

The pinned compiler can report a symbolic Jacobian diagnostic for table-driven friction. The worked friction cases compare executable time histories with independent force, motion and energy checks.

## 16. Multi-domain composition (mechanical, electrical, thermal)

Every MSL physical domain shares a port-power structure ($f\cdot v$, $\tau\cdot\omega$, $v\cdot i$, $\dot{Q}$). Compose standard MSL 4.1.0 electrical and thermal components directly with 1-D or `PlanarMechanics` assemblies and close them with the role-based `energy_ledger` (§10, `ENERGY_ROLES`). See the [multi-domain regression fixtures](../experiments/multidomain/README.md).

- **Grounding:** Every electrically isolated subcircuit needs exactly one `Modelica.Electrical.Analog.Basic.Ground` connected to its reference node; omitting it yields a singular linear system because Kirchhoff's laws fix only potential differences.
- **Electromechanical bridges (`TranslationalEMF`, `RotationalEMF`):** Use `Modelica.Electrical.Analog.Basic.TranslationalEMF(k = B * L)` for linear rails ($v = k\dot{s},\; f = -ki$) and `Basic.RotationalEMF(k = k_e)` (not `Basic.EMF`) for shafts ($v = k\omega,\; \tau = -ki$). Both are lossless transducers ($vi + f\dot{s} = 0$, $vi + \tau\omega = 0$); leaving `useSupport = false` fixes the stator/housing to ground.
- **Sign conventions across domains:**
  - *Mechanical sources* (`Force`, `Torque`): power into the system is $f\dot{s}$ or $\tau(\omega - \omega_{\text{support}})$.
  - *Electrical `OnePort` sources* (`ConstantVoltage`, `SignalVoltage`, `ConstantCurrent`, `SignalCurrent`): current `i` enters pin `p` and leaves `n`, so power supplied **into** the circuit is **`-v * i`**.
  - *Thermal boundary sources* (`FixedTemperature`, `PrescribedTemperature`, `FixedHeatFlow`, `PrescribedHeatFlow`): `port.Q_flow > 0` flows into the source, so heat entering the modeled network is **`-port.Q_flow`**.
- **`LossPower` vs `lossPower` and `useHeatPort`:** Electrical `ConditionalHeatPort` components (`Resistor`, `Ideal*Switch`) expose capitalized **`LossPower`**, whereas mechanical dissipators expose lowercase **`lossPower`**; both enforce `heatPort.Q_flow = -power`. In `energy_ledger`, dissipator loss is integrated into `ledger.heat` **only** when `useHeatPort = false`. When `useHeatPort = true`, connect `heatPort` to a `HeatCapacitor` (`ledger.thermal`) or thermal network so dissipation is accounted once with zero double-counting.
- **Ideal switches (`IdealTwoWaySwitch`):** MSL 4.1.0 names the SPDT switch `Modelica.Electrical.Analog.Ideal.IdealTwoWaySwitch` (not `IdealCommutingSwitch`) and defaults its parasitics to `Ron = 1e-5`, `Goff = 1e-5`. Those defaults dissipate measurable switch heat (`~6.03e-3 J` in `SwitchedRL`). Set `Ron = 0, Goff = 0` explicitly for a truly ideal topology switch, and drive `control` with `Modelica.Blocks.Sources.BooleanStep`.
- **$R \to 0$ singularity and consistent initialization:** Connecting a `TranslationalEMF` across a `Capacitor` through a finite series resistance $R > 0$ yields an exponential transfer ($\tau = RmC/(m + B^2L^2C)$) whose energy split $E_C/Q = m/(m + B^2L^2C)$ is independent of $R$ as $R \to 0^+$. Overriding `R = 0` into a compiled $R > 0$ binary divides by zero; removing the resistor structurally (`RodCapacitorNoR`) triggers Pantelides index reduction ($v_C = BLv$) and refuses inconsistent initial states ($v_0 \neq 0, v_C(0) = 0$) while accepting consistent ones. Sweep $R \to 0^+$ when characterizing the impulsive limit, or solve consistent initial states after index reduction.
- **`SI.Temperature` nominal scaling:** `HeatCapacitor.T` inherits `nominal = 300 K`, so DASSL scales its error bound by `300 * tolerance`. Keep the default `nominal` (avoiding alias-nominal conflicts against `port.T`) and tighten solver tolerance to `1e-11`–`1e-12` (with fine output steps when integrating boundary `Q_flow` offline, e.g. `dt = 0.05 s` on `CompositeWall` closes to `4.35e-4 J` — `2.2e-8` relative — on `20,000 J`).
- **Stiffness-ratio caveat for compliant unilateral surrogates:** Whenever a compliant contact (`ElastoGap`) stands in for a rigid stop interacting with another stiff element (such as a taut cord or hard constraint), a `1000:1` stiffness ratio is one tested witness (`10^{10}` vs `10^7\text{ N/m}` eliminating a `0.30 mm`, `12.3 ms` spurious rebound on the below-floor cart–bob catch), **not** a universal rule. Relative stiffness, contact damping, prestress, and the target contact law all govern rebound and bounce duration, so vary those dimensionless parameters and verify contact behavior directly for each assembly.

## 17. Thermodynamics, Phase Change, 1-D Lumped Waves, Fluid Efflux & Radiation

See the [waves and thermodynamics fixtures](../experiments/waves-thermo/README.md).

### Sealed ideal-gas processes (`Sollab.Thermo.IdealGasCylinder`)

Compose `Sollab.Thermo.IdealGasCylinder` (`flange_a`, `flange_b`, `heatPort`; constant $\gamma = 1 + R/C_v$ over $T \in [1, 10^4]\text{ K}$) directly with standard MSL mechanical and thermal boundaries — every classical process emerges solely from the attached connectors:
- **Isochoric:** lock both flanges with `Translational.Components.Fixed`; attach `FixedHeatFlow` to `heatPort` ($\Delta U = n C_v \Delta T = Q_{\text{in}}$).
- **Isobaric:** for an **exact** isobaric process, fix `flange_a` and connect `flange_b` directly to a constant gauge load `Force` with no piston inertia (`GasProcesses.Isobaric`), plus `FixedHeatFlow` ($\Delta T = Q_{\text{in}}/(n C_p)$, $V/T = \text{const}$). Adding a finite-mass piston is only **approximately** isobaric: from a balanced stationary start ($\dot{V}(0) = 0$), the initial heating slope is $\dot{T}(0) = Q_{\text{in}}/(n C_v)$ while piston inertia accelerates into expansion.
- **Adiabatic:** leave `heatPort` unconnected (`Q_flow = 0`) and drive the piston ($p V^\gamma = \text{const}$, $T V^{\gamma-1} = \text{const}$).
- **Isothermal:** connect `FixedTemperature(T = T0)` directly to `heatPort` ($p V = n R T_0$, $\Delta U = 0$).

Because the cylinder flanges carry **gauge** force $F = e A (p - p_{\text{amb}})$ while the internal gas uses absolute $-p\dot{V}$, total port power is $f_a\dot{s}_a + f_b\dot{s}_b + \dot{Q} = \frac{d}{dt}(U + p_{\text{amb}} V)$. The ledger (§10) therefore counts $n C_v(T - T_0) + p_{\text{amb}}(V - V_0)$ as the cylinder's stored energy; omitting $p_{\text{amb}} V$ fails closure by exact $p_{\text{amb}}\Delta V$.

*`SweptVolume` note:* `Modelica.Fluid.Machines.SweptVolume` + `Modelica.Media` is a valid native option for both **sealed** (`nPorts = 0`) and open-port (`nPorts > 0`) vessels as well as real-fluid media. Choose `Sollab.Thermo.IdealGasCylinder` when you specifically want a lightweight **two-moving-flange, constant-$C_v$ ideal-gas** contract without `Modelica.Media.Air.SimpleAir`'s `0–100 °C` range or `setState_psX` inversion bug.

### Solid–liquid phase change (`Sollab.Thermo.PhaseChangeBody`)

Connect `Sollab.Thermo.PhaseChangeBody` (`HeatPort_a port`, sole state `H` relative to pure solid at $T_m$) to any MSL thermal network. Initialize `H(start = ..., fixed = true)` explicitly (temperature alone is underdetermined on the plateau $0 \le H \le m L$). Both phase boundaries are located as exact OMC state events; `f_liq` is saturated event-free in `[0, 1]` so pre-switch extrapolation cannot trip a spurious `LOG_ASSERT`. In `energy_ledger`, `PhaseChangeBody` is a store with energy $H - H_0$.

### Lumped 1-D continuum waves (`Mass[N]` + `Spring`)

Discretize a uniform 1-D **transverse string** of length $L$, linear density $\mu$, and tension $T$ ($c = \sqrt{T/\mu}$, impedance $Z_0 = \sqrt{T\mu}$) into native MSL arrays (`parameter Integer N = 16 annotation(Evaluate = true);`). Longitudinal elastic rods use $k_{\text{cell}} = EA/\Delta x$ ($c = \sqrt{EA/\mu}$), and acoustic air columns use adiabatic compressibility $k_{\text{slab}} = \gamma p_0 A/\Delta x$ ($c = \sqrt{\gamma p_0/\rho}$; see the acoustic-column recipe below):
- **Fixed–fixed:** $N$ equal interior `Mass(each m = mu*dx)` and $N+1$ `Spring(each c = T/dx)` with `dx = L/(N + 1)`; connect in a `for i in 1:N - 1 loop` (supported directly by `energy_ledger`).
- **Fixed–free:** $N$ `Spring`s and $N$ `Mass`es (`dx = L/N`) with a **half-mass `0.5 * mu * dx` at the free end** `masses[N]`. Without the half-mass, odd harmonics lose $O(1/N^2)$ accuracy.
- **Matched-damper termination:** for $N$ endpoint-inclusive nodes (`masses[1]` and `masses[N]` half-mass, $N - 1$ springs), use **`dx = L / (N - 1)`** so represented length is $(N - 1)\Delta x = L$ and total mass is $\mu L$ (verify both plus end-to-end compliance $L/T$ or transit time $L/c$). Attach `Translational.Components.Damper(d = sqrt(T*mu), useHeatPort = true)` + `HeatCapacitor` to `masses[N]`. Note that $d = Z_0$ is a **continuum impedance approximation on a dispersive lattice**: `>99%` absorption of a smooth low-wavenumber pulse in `LumpedString.MatchedTermination` does not mean the boundary is reflection-free at every frequency (reflection grows toward the lattice cutoff $\omega_c = 2\sqrt{k/m}$).
- **Verification:** extract modes and eigenfunctions via `operating_point`/`spectrum`/`mode_shape` (normalizing mode comparisons by displacement components only, not the mixed $(s, v)$ state vector), verify $O(1/N^2)$ error halving-squared (`~4x` per doubling of $N$), and cross-check the **junction-node frequencies** of `TwoSegmentString` (not the full coupled spectrum) externally against `sim_waves`'s SymPy engine.
- *Partial vs. cookbook idiom:* A reusable Modelica partial for the chain is **not** warranted — the native `for`-loop idiom is ~10 lines, composes directly with any end condition or multi-segment junction mass `0.5*(m1 + m2)`, and closes in the array-aware ledger with zero custom equations.

### Cross-domain analogues, periodic-chain dispersion, band gaps & acoustic columns

Mechanical `Mass`/`Spring` chains, electrical `Inductor`/`Capacitor` ladders, and lumped ideal-gas acoustic air columns share the exact same discrete second-order wave operator and produce identical native `spectral_point` spectra (to `< 1e-12` relative). See the [cross-domain chains suite](../experiments/chains-dispersion/README.md) and the [acoustic column fixture](../experiments/chains-dispersion/AcousticColumn.mo).

- **Force–voltage analogue (`m ↔ L`, `1/k ↔ C`):** displacement $x_i \leftrightarrow$ charge $q_i = \int I_i\,dt$, velocity $v_i \leftrightarrow$ inductor current $I_i$, spring force $F_j \leftrightarrow$ capacitor node voltage $V_j$, damping $d \leftrightarrow$ resistance $R$, characteristic impedance $Z_0 = \sqrt{mk} \leftrightarrow \sqrt{L/C}$.
  - *Boundary correspondence:* a **fixed mechanical wall** ($v = 0$) maps to an **open circuit** ($I = 0$) at the terminal shunt capacitor; a **free mechanical end** ($F = 0$) maps to a **short circuit to `Ground`** ($V = 0$) at the terminal inductor.
  - *Neutral zero modes:* an open–open LC ladder conserves total charge $\sum C_j V_j = \text{const}$ (1 neutral mode $\lambda = 0$ alongside the exact same $2N$ oscillatory eigenvalues as a fixed–fixed mechanical chain); grounding either end (open–shorted LC $\leftrightarrow$ fixed–free mechanical) eliminates that zero mode.
  - *Matched LC pulse:* a symmetric T-section ladder (`N_cells` capacitors, `N_cells + 1` inductors with `0.5*L` end inductors, so total $L = N_{\text{cells}} L_{\text{cell}}$ and total $C = N_{\text{cells}} C_{\text{cell}}$) terminated by `Resistor(R = sqrt(L/C))` absorbs `>99.9%` of an incoming smooth low-wavenumber pulse (continuum impedance approximation on a dispersive lattice) and closes the electrical array path of `energy_ledger`.
- **Periodic rings, dispersion & diatomic band gaps:**
  - Close the `for`-loop chain (`masses[N] -> springs[N] -> masses[1]`) for periodic boundary conditions. Native `spectral_point` recovers $\omega(q_j) = 2\sqrt{k/m}|\sin(q_j a/2)|$ at $q_j = 2\pi j/(Na)$, exact zone-boundary cutoff $2\sqrt{k/m}$ at $q = \pi/a$, and $O(1/N^2)$ long-wave convergence $\omega(q_1)/q_1 \to a\sqrt{k/m}$.
  - Alternating `m1 < m2` across $N_{\text{cell}}$ unit cells yields acoustic and optical branches separated by the forbidden gap $(\sqrt{2k/m_2}, \sqrt{2k/m_1})$ with zero native modes inside. Because the unsigned gap $|\sqrt{2k/m_1}-\sqrt{2k/m_2}|$ is nonnegative on both sides of $m_2/m_1 = 1$, a two-sided `bracket` on `gap > 0` properly refuses; either locate a one-sided threshold (`gap <= eps`) on $[1, r_{\text{hi}}]$, or tag the two non-degenerate zone-boundary eigenvectors by sublattice weight (odd vs. even masses) so the signed splitting $\omega_{\text{sub1}}-\omega_{\text{sub2}}$ crosses zero cleanly at $m_2/m_1 = 1$.
  - *Numerical note on unconstrained chains:* a periodic ring or open–open column carries a 2×2 rigid-body Jordan block at $\lambda = 0$ whose eigenvalues split by $O(\sqrt{\varepsilon_{\text{mach}}\|A\|})$ under float64 linearization (`~3e-8 rad/s` for $\|A\|\sim 10^2$; `~7e-5 rad/s` for $\|A\|\sim 10^7$). Set `zero_tol` above $\sqrt{\varepsilon_{\text{mach}}\|A\|}$ ($\ll \omega_1$). `spectrum()` scales its eigenpair residual check by $\|A\|$, so stiff columns with large $(cN/L)^2$ are accepted.
- **Lumped acoustic air column (recipe — no new component):**
  - Discretize a column of length $L$, cross-section $A$, ambient pressure $p_0$, temperature $T$, adiabatic index $\gamma$, and molar mass $M_{\text{mol}}$ into $N$ cells ($\Delta x = L/N$) with slab mass $m_{\text{slab}} = \rho A\Delta x$ ($\rho = p_0 M_{\text{mol}}/(RT)$) and adiabatic stiffness $k_{\text{slab}} = \gamma p_0 A/\Delta x$ so $\Delta x\sqrt{k_{\text{slab}}/m_{\text{slab}}} = c(T) = \sqrt{\gamma R T/M_{\text{mol}}}$.
  - Cap a **closed** end with `Translational.Components.Fixed`; leave an **open** end free with a **half-mass `0.5*m_slab`** end slab. This recovers $f_n = nc/(2L)$ (closed–closed, open–open), $f_n = (2n-1)c/(4L)$ (closed–open), and exact $\sqrt{T}$ scaling via warm `T` overrides.
  - *End correction:* treat any open-end acoustic end correction (e.g. $\Delta L_{\text{end}} \approx 0.6 r_{\text{pipe}}$ per unflanged open end) simply by passing effective length $L_{\text{eff}} = L + \Delta L_{\text{end}}$ to the top-level parameter `L`.

### Fluid efflux (Torricelli recipe)

Compose `Modelica.Fluid.Vessels.OpenTank(redeclare package Medium = Modelica.Media.Water.ConstantPropertyLiquidWater, nPorts = 1, use_portsData = false)` + `Modelica.Fluid.Fittings.SimpleGenericOrifice(use_zeta = true, zeta = 1/Cd^2, allowFlowReversal = false)` + `Modelica.Fluid.Sources.FixedBoundary(p = system.p_ambient, T = system.T_ambient)` with an `inner Modelica.Fluid.System(use_eps_Re = false, dp_small = 1e-4)`. Always guard the positive liquid floor (`when tank.level <= h_min then terminate(...); end when;` plus fail-closed assertion) so the tank stops cleanly before hitting zero level against Torricelli's $\sqrt{h(t)} = \sqrt{h_0} - \frac{C_d A_{\text{orif}}}{2 A_{\text{tank}}}\sqrt{2g}\,t$.

### Thermal radiation (`BodyRadiation`)

Use `Modelica.Thermal.HeatTransfer.Components.BodyRadiation(Gr = eps_eff * A)` natively between two `HeatPort`s ($\dot{Q} = G_r \sigma (T_a^4 - T_b^4)$). `BodyRadiation` is already whitelisted in `ENERGY_ROLES["passive"]` as a power-conserving conduit (`port_a.Q_flow + port_b.Q_flow = 0`). Couple electrical heating directly by wiring `Resistor(useHeatPort = true)` to a `HeatCapacitor` body and `BodyRadiation` to a `FixedTemperature` ambient sink — `energy_ledger` closes the full electro-thermal-radiative budget with zero extra code.

### 1-D hydrostatic buoyancy (`Sollab.Fluids.SubmergedBody1D`)

`Sollab.Fluids.SubmergedBody1D` models a 1-D prismatic body moving along the **effective vertical** $-\mathbf{e}_{\text{eff}} / \|\mathbf{e}_{\text{eff}}\|$ ($\mathbf{e}_{\text{eff}} = (-a_x, -g - a_z)$), with cross-sectional area `A` normal to that effective vertical (the prism axis is aligned with the effective vertical) and optional finite-tank free-surface rise (`A_tank > A`). See the [buoyancy fixtures](../experiments/buoyancy/README.md).
- **Scope:** A partially immersed **upright** prism in a horizontally accelerating tank ($a_x \neq 0$, tilted free surface cutting the side walls asymmetrically) is **not** covered; the verified $a_x \neq 0$ benchmark is **fully submerged** (oblique tether aligned with the effective field).
- **Explicit omissions:** added mass, free-surface sloshing, viscous/form drag, tank-fluid kinetic energy, body rotation/tilting, and wetting/rewetting laws.
- **Guards:** `guardFloor` and `guardEmergence` are fail-closed domain **refusals** (latched `assert` outside `when`), not unilateral floor-contact or splash/re-entry laws. `energy_ledger` counts its $C^1$ buoyant potential $U_b(z)$ automatically.

### Verified MSL 4.1.0 fluid & thermal runtime traps

- **`FluidHeatFlow.Components.Pipe(m = 0, useHeatPort = true)` tearing bug:** Pass **`final tapT = 1.0`** (not non-final `tapT = 1.0`). Without `final`, OMC treats `tapT` as a runtime parameter and divides by `1 - tapT = 0` when tearing the zero-mass algebraic thermal loop; `final tapT = 1.0` folds `T_q = T` structurally.
- **`FluidHeatFlow` MSL 4.1.0 spellings:** `FluidHeatFlow.Components.OpenTank` names its height parameter **`hTank`** (not `height`), and `FluidHeatFlow.Media.Medium` uses **`lambda`** and **`nu`** (not MSL 3.x `lamda`/`nue`).
- **`SimpleAir.setState_psX` bug:** In MSL 4.1.0 `Modelica.Media.Air.SimpleAir`, `setState_psX` returns unphysical near-zero temperatures (`~1e-26 K`) whenever $p \neq p_{\text{ref}}$; use `setState_phX`, or use `Sollab.Thermo.IdealGasCylinder` for sealed constant-$\gamma$ gas assemblies.
- **Constant-parameter folding & `--unitChecking`:** Purely parameter-dependent variables are folded to `calculatedParameter` in `*_init.xml` (and omitted from CSV output, though kept in MAT `data_1`); enable `--unitChecking` to catch cross-domain unit mismatches (e.g. `Pa` vs `K`) during translation.



