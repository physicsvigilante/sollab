# Sollab Physics Laboratory: Direct MCP Authoring & Native OMEdit Animation Workflow

Consolidated workflow, findings, and authored Modelica models built on the active desktop runtime — isolated OpenModelica 1.28-dev (`127.0.0.1:3001`, see [OMEDIT-1.28-DEV.md](../OMEDIT-1.28-DEV.md)) — alongside OpenModelica 1.27.1 headless CI. For quick agent authoring idioms and gotchas, see [docs/AUTHORING-COOKBOOK.md](../../../docs/AUTHORING-COOKBOOK.md) and [docs/VISION.md](../../../docs/VISION.md).

## Current Default Workflow (for a Fresh Agent)

1. **Prerequisites (one-time per machine):**
   - Isolated OpenModelica 1.28-dev desktop runtime running with MCP on `http://127.0.0.1:3001/mcp` via `launch-omedit-1.28-dev.ps1` ([track-a/tools/](../track-a/tools/)).
   - Copy `PlanarMechanics` 1.7.0 (`8cfd91913caf663ee4b7918790165a266f477f95`) into `<profile>\AppData\Roaming\.openmodelica\libraries\PlanarMechanics 1.7.0` so `uses(PlanarMechanics(version = "1.7.0"))` resolves automatically even if OMEdit is restarted without `-Files .../package.mo`.
2. **Author directly in native Modelica via MCP (2 calls):**
   - Call `createClass(className="<Model>")` followed by `setSourceCode(className="<Model>", code=...)` on `http://127.0.0.1:3001/mcp`.
   - Save the plain `.mo` file for reproducibility. JSON specs and graphical diagram annotations (`Placement`, `Line`) are optional — omit them unless a 2D diagram is specifically needed.
   - Retain individual MCP tools (`getClassNames`, `getSourceCode`, `editSourceCode`, `listComponentParameters`, etc.) for discovery and incremental edits.
3. **Expose runtime-editable top-level parameters:**
   - Declare scalar top-level `parameter`s for masses, lengths, stiffnesses, forces, and initial conditions (without `Evaluate = true` or structural array dependencies).
   - Bind both physics and native 3D visual dimensions to them (e.g., `rod(r = {L, 0})`, `plankBar(r = {L_plank, 0})`, `cylinderDiameter = 2 * R`).
4. **Validate & simulate via MCP:**
   - Call `checkModel` and `simulate`, then read `<Model>_res.mat` (via `getSimulationResultPath`) for quick physical plausibility checks (or full conservation/analytical checks when requested or introducing new components).
5. **Open native 3D animation (manual click handoff):**
   - Leave `<Model>` loaded and active in OMEdit (`activeModel`).
   - User clicks **Modeling** → selects `<Model>` → **Simulation → Simulate with Animation** and handles camera, zoom, and playback directly.
   - *(Note: Track A Windows UI Automation scripts in [track-a/](../track-a/) and earlier browser-viewer probes are archived exploratory evidence only; manual OMEdit animation and camera controls are the approved default.)*
6. **Refresh parameters and geometry without recompiling:**
   - Once a model has been animated once, call MCP `resimulate(className="<Model>", variables={...})` (or edit values directly in OMEdit's **Variables Browser → Re-simulate**).
   - OMEdit reuses the open animation window, preserves the camera angle, and updates both motion and bound 3D geometry (lengths, radii, masses, stiffnesses, initial positions/velocities) in ~0.3 s with no recompilation.
   - *Note on simulation duration (`StopTime`):* Compiled OpenModelica CLI executables accept `-stopTime=<val>` and `-stepSize=<val>` without recompiling (note: `-override=stopTime=...` is ignored by OMC binaries), and OMEdit's **Simulation Setup** dialog can change duration without editing `.mo` source. The current MCP `resimulate` tool overrides model variables only, so changing duration through MCP alone still requires updating `experiment(StopTime=...)`.

---

## Measured Comparison: Direct Source Authoring vs. Component-by-Component MCP

Measured on `SollabMovingWedge` (12 components, 10 connections, 1214 balanced equations) recreated identically as `SollabMovingWedgeSource`:

| Metric | Component-by-component MCP (`author_model.py`) | Direct source (`createClass` + `setSourceCode`) | Direct source + inline `Placement(...)` |
|---|---|---|---|
| MCP calls to author | ~65 (`createClass`, `addComponent`, `setElementModifierValue`, `addConnection`, `checkModel`, `getSourceCode` poll, `editSourceCode`) | **2** | **2** |
| Authoring wall time | ~10.2 s (plus async `uses(...)` poll) | **0.443 s** (`0.118 s` + `0.325 s`) | ~0.44 s |
| Source length | 51 lines / 3,954 chars | 28 lines / 2,020 chars | 28 lines / 3,106 chars |
| 2D Diagram (`classDiagram`) | Icons + auto-routed orthogonal wires | Blank 2D canvas | Icons placed cleanly; no wires without `Line(points=...)` |
| 3D Animation & physics | Native `PlanarMechanics` | **Bit-for-bit identical** (`max \|diff\| = 0.000e+00` across trajectories) | **Bit-for-bit identical** |

`SollabCoupledCartPendulums` (14 components, 14 connections, 4 DOF, 1576 balanced equations) authored in **0.430 s (2 MCP calls)**, checked in `0.135 s`, simulated in `3.180 s`.

---

## Authored Physics Models (`models/`)

Nine models compose native `PlanarMechanics` 1.7.0 and Modelica Standard Library (MSL) 4.1.0 components using built-in library visualizers; `SollabCompoundAtwood.mo` combines native `PlanarMechanics` + `IdealGearR2T` physics with Sollab-authored native `Advanced.Shape` visuals, and `SollabRope.mo` is an **exploratory** scalar-ODE prototype (custom native equations + `Advanced.Shape` visuals, pending replacement by Milestone 1 `Sollab.Ropes.PlanarRope`):

| Model | System | Key verification / notes |
|---|---|---|
| [SollabMovingWedgeSource.mo](models/SollabMovingWedgeSource.mo) | Freely moving $30^\circ$ wedge ($M=4\text{ kg}$) + frictionless sliding block ($m=1\text{ kg}$) | $\max \|P_x\| = 2.665 \times 10^{-15}\text{ kg}\cdot\text{m/s}$, $\max \|\Delta E\| = 7.797 \times 10^{-9}\text{ J}$ (rel $1.76 \times 10^{-10}$), analytical match $\le 1.59 \times 10^{-9}\text{ m}$; `resimulate` verified at `wedgeBody.m = 1` kg with unchanged executable SHA-256. |
| [SollabCoupledCartPendulums.mo](models/SollabCoupledCartPendulums.mo) | 4-DOF two freely sliding carts + two hanging pendulums coupled by cart and bob springs | $\max \|P_x\| = 1.075 \times 10^{-7}\text{ kg}\cdot\text{m/s}$, $\max \|\Delta E\| = 9.362 \times 10^{-7}\text{ J}$ (rel $4.89 \times 10^{-8}$), resonant energy transfer ($\phi_2: 0 \to 0.2493\text{ rad}$ from $\phi_1(0)=0.25\text{ rad}$). |
| [SollabMovingWedgesSprings.mo](models/SollabMovingWedgesSprings.mo) | 4-DOF two opposing $30^\circ$ moving wedges coupled to walls and each other, with spring-tethered blocks on both inclines | 2304 balanced equations; both blocks stay on their $2.5\text{ m}$ inclines (`[0.250, 1.126] m` and `[0.249, 1.200] m`) with positive inter-wedge gap. |
| [SollabDoubleElasticPendulum.mo](models/SollabDoubleElasticPendulum.mo) | 4-DOF series double elastic pendulum with free rotation and radial extension | 1118 balanced equations; `elastic1.s` in `[0.970, 1.858] m`, `elastic2.s` in `[0.672, 1.667] m`. Also tested as FMI 2.0 ME FMU with `-d=visxml`. |
| [SollabInteractiveSpringMass.mo](models/SollabInteractiveSpringMass.mo) | 1-DOF damped spring-mass slider configured for OPC UA live parameter editing | Direct component parameters (`mass.m`, `spring.c_x`, `spring.d_x`) verified `isValueChangeable = true` in `_init.xml`. |
| [SollabRotatingRodMass.mo](models/SollabRotatingRodMass.mo) | Rotating rod with spring-connected sliding mass (centrifugal & angular-momentum coupling) | 1045 balanced equations; continuous rotation (`hub.w` in `[2.48, 8.17] rad/s` at $2.2\text{ m}$), tested with rod length updates and `resimulate` (`mass.m = 0.5`). |
| [SollabCylinderPlank.mo](models/SollabCylinderPlank.mo) | Solid uniform cylinder rolling without slipping on a finite freely moving pulled plank | All 8 top-level parameters (`M_plank`, `m_cyl`, `R`, `L_plank`, `F_plank`, `x_rel0`, `v_plank0`, `mu_s`) verified `isValueChangeable = true`; matches exact $a_{\text{plank}} = F/(M + m/3) = 1.6\text{ m/s}^2$, $a_{\text{rel}} = -\frac{2}{3}a_{\text{plank}}$, $N_{\text{cyl}} = 14.715\text{ N}$, $f_{\text{fric}} = 0.8\text{ N}$; cleanly terminates at the plank edge (`t = 8.605957 s`) with contact normal and static-friction reserve guards. |
| [SollabFourBarSprings.mo](models/SollabFourBarSprings.mo) | Grashof crank-rocker four-bar linkage with coupler radial spring and rocker torsional spring-damper | 1451 balanced equations; all 6 top-level parameters (`m_coupler`, `m_rocker`, `k_lin`, `k_rot`, `d_rot`, `w_crank0`) verified `isValueChangeable = true`; closed loop uses `StateSelect.always` on crank `jointA`. |
| [SollabMotorCrankPiston.mo](models/SollabMotorCrankPiston.mo) | Multi-domain DC motor (`RotationalEMF` + `R`/`L`/`V`) driving a planar crank-slider piston with viscous load | 1210 balanced equations; all 8 top-level parameters (`V_supply`, `R_arm`, `L_arm`, `k_emf`, `L_crank`, `L_rod`, `m_piston`, `d_load`) verified `isValueChangeable = true`; crank spins up `0.00 -> 8.57 rad/s`, piston strokes `[1.000, 2.000] m`. |
| [SollabCompoundAtwood.mo](models/SollabCompoundAtwood.mo) | Compound Atwood machine **with finite pulley inertias** ($I_1=0.02, I_2=0.015\text{ kg}\cdot\text{m}^2$, distinct from `lab/10` massless `IdealRope`) | `PlanarMechanics` + `IdealGearR2T` physics and `Advanced.Shape` sheaves/ropes/weights (`WeightView` top attachment fixed to exact `yTop`, `0.000 m` gap); verified against exact inertial acceleration solution (`+0.0793035, -0.0793035, +1.221921, -1.380528 m/s²`). |
| [SollabRope.mo](models/SollabRope.mo) | **Exploratory** vertically-guided oblique rope prototypes (`TwoPulleyOblique` and `SixPulleyOblique`) | Hand-written scalar vertical ODEs (implicit unrendered rails, no `PlanarMechanics` connectors, modulo-$2\pi$ `wrapAngle` subject to lift-off branch jumps if pushed outside nominal window); `mass1Box`/`mass0Box` attachment gap fixed to `0.000 m`. To be replaced by connector-based `Sollab.Ropes.PlanarRope` in Milestone 1. |

Related models already in this branch:
- Track A baseline models: [SollabSlider.mo](../track-a/models/SollabSlider.mo), [SollabCartPendulum.mo](../track-a/models/SollabCartPendulum.mo), [SollabCoupledPendulums.mo](../track-a/models/SollabCoupledPendulums.mo).
- Earlier authored baseline: [SollabPendulum.mo](../SollabPendulum.mo) (see [FINDINGS.md](../FINDINGS.md)).

---

## PlanarMechanics & MSL Composition Discoveries

- **Open rigid frames without kinematic loops (`PartialTwoFrames`):** `PlanarMechanics.Interfaces.PartialTwoFrames` asserts `cardinality(frame_b) > 0`. To draw rigid multi-edge frames (such as triangular wedges) without creating an overconstrained planar kinematic loop, build an open tree of `FixedTranslation` rods and terminate free `frame_b` ends with zero-mass, zero-inertia `PlanarMechanics.Parts.Body(m = 0, I = 0)` nodes.
- **Cartesian vs. radial springs:** `PlanarMechanics.Parts.Spring` applies world-aligned Cartesian forces `f_x = c_x*(s_relx - s_relx0)` and `f_y = c_y*(s_rely - s_rely0)` — exact for horizontal springs and non-rotating inclines, **not** radial for rotating links with non-zero rest length. For rotating radial springs (elastic pendulums, rotating rod), compose `PlanarMechanics.Joints.Revolute` + `PlanarMechanics.Joints.Prismatic(useFlange = true)` + `Modelica.Mechanics.Translational.Components.Spring`.
- **No-slip rolling on a moving surface:** `PlanarMechanics.Joints.IdealRolling` only rolls on the fixed world x-axis (`frame_a.y = R`, `vx = -w*R`). For rolling without slipping on a moving plank, compose `Prismatic(useFlange = true)` + `Revolute(useFlange = true)` + `Modelica.Mechanics.Rotational.Components.IdealGearR2T(ratio = -1 / R)` (leave the dependent revolute's `phi.fixed` / `w.fixed` unset to avoid overconstrained initialization). `Revolute(cylinderDiameter = 2*R, extraLine = true)` plus a `FixedTranslation` spoke clearly visualizes rotation.
- **Closed planar loops & MSL 4.1.0 electrical drive:** For 4-bar / crank-slider loops, set `stateSelect = StateSelect.always` on the driven crank `Revolute` and provide reasonable initial `phi.start` guesses on passive joints. In MSL 4.1.0, the rotational electromechanical transducer is `Modelica.Electrical.Analog.Basic.RotationalEMF` (not `Basic.EMF`).
- **Clean native pulley & rope visualization:** `PlanarMechanics` `Revolute` (`cylinderDiameter = 2*R, extraLine = true`) + `Prismatic` guide boxes can appear as dark/cluttered shapes in Qt Quick 3D. Setting `animate = false` on the physics joints/guides/bodies and attaching `PulleyLab.SheaveView` + `RodView` + `CompoundAtwood.OverheadRopeView` / `WeightView` produces clean sheaves, tangent ropes, and curved wraps.
- **Modelica array visualizers & `package` tabs:** When instancing `Shape` / `SheaveView` / `ArcWrapView` arrays, pass `parameter`s (`R`, `s`, `rgb`, `shapeType`) and `Shape.r` in the component declaration rather than in `equation` (avoids over-determined system errors). When authoring inside a `package` (e.g. `SollabRope`), double-click a specific `model` (such as `SollabRope.SixPulleyOblique`) in OMEdit's Libraries tree before clicking **Simulate with Animation**, as OMEdit disables the action while a `package` tab is active.
- **Multi-pulley `StateSelect`:** In `SollabRope.SixPulleyOblique`, setting `stateSelect = StateSelect.always` on `y_mov, v_mov` and `StateSelect.avoid` on `y0, v0` avoids OMC symbolic-Jacobian errors on dynamic state selection across multi-output tangent functions.

---

## Interactive Simulation Findings & Limitations (OpenModelica 1.28-dev)

1. **OPC UA Interactive Simulation (`-embeddedServer=opc-ua`, `libomopcua.dll`):**
   - Built into 1.28-dev (`OpcUaClient` / `OpcUaWorker` in OMEdit) and verified listening on `opc.tcp://<host>:<port>`.
   - Direct component parameters (`mass.m`, `spring.c_x`, `spring.d_x`) are marked `isValueChangeable = true` and can be changed live in OMEdit's Variables Browser without restarting or recompiling. (Wrapping them in top-level aliases turns the component parameters into `calculatedParameter` / `isValueChangeable = false`.)
   - **Limitation:** `OpcUaWorker` updates **2D plots** and the Variables Browser only; it does **not** simultaneously drive OMEdit's 3D `AbstractAnimationWindow`.
2. **FMU 2.0 Model Exchange + Interactive Control (`-d=visxml`):**
   - Exporting FMI 2.0 ME (`buildModelFMU(..., version="2.0", fmuType="me")` with `setCommandLineOptions("-d=visxml")`) embeds `<Model>_visual.xml` in `resources/` and runs real-time 3D animation in OMEdit (`VisualizationFMU`) via **Animation File** → **Play** → **Interactive Control**.
   - **Limitation:** OMEdit's **Interactive Control** panel (`initInteractiveControlPanel` / `setStateSolveSystem`) exposes **continuous state variables** (positions, extensions, angles, velocities) only — not tunable parameters such as mass, length, or spring stiffness, even though `modelDescription.xml` marks them `variability="tunable"`.
