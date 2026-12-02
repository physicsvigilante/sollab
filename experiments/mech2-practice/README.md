# Mechanics II Practical Composition Survey (`experiments/mech2-practice`)

Eight native, pure-component planar mechanics investigations authored using **MSL 4.1.0**, **PlanarMechanics 1.7.0**, and **Sollab** (`PlanarRope` + `Visualizers`) — with **zero hand-written equations of motion and zero hand-coded kinematic constraints** — to stress-test Sollab's authoring cookbook, Milestone 3 analysis tools (`tools/sollab_analysis.py`), inertial-sheave patterns (§11), and native 3D animation output (`+d=visxml` / OMEdit 1.28-dev).

## Models

### Authorability Controls

| Model | Pattern Tested | Key Quantitative Checkpoints |
|---|---|---|
| [`RollingSpoolLowerTangent.mo`](RollingSpoolLowerTangent.mo) | §11 lower-tangent winding spool with carried virtual rack, `IdealGearR2T` rolling + winding, finite-edge & static-traction guards | Acceleration ratio $a_{\text{load}}/a_{\text{spool}} = 1 - r/R$ across warm radius sweep $r \in \{0.10, 0.20, 0.30, 0.40\}\text{ m}$; exact signed velocities, leftward floor friction, wound inventory, physical rope power $< 5\times 10^{-15}\text{ W}$; init slip refusal & runtime edge guard; energy closure `1.1e-9 J` |
| [`SpringRedirectedRope.mo`](SpringRedirectedRope.mo) & [`SpringRedirectedRopeStatic.mo`](SpringRedirectedRopeStatic.mo) | Redirected horizontal spring–mass coupled over a fixed edge pulley to a hanging load (dynamic release + M3 static/mode sweep) | Warm stiffness sweep $k \in \{20, 30, 50, 80\}\text{ N/m}$: static $x_{\text{eq}} = m_B g/k$, $\omega = \sqrt{k/(m_A+m_B)}$ via `operating_point`/`spectrum`; dynamic release max extension $2 m_B g/k$, midpoint speed, quarter-extension acceleration & pair-vs-load net force; energy closure `6.5e-7 J` |

### Six-Pattern Practical Survey

| Model | Pattern Tested | Native Composition | Key Verified Invariants & Checkpoints |
|---|---|---|---|
| [`VerticalHoopReaction.mo`](VerticalHoopReaction.mo) | Constrained motion on a smooth vertical circular track | `Fixed` → `Revolute` → `FixedTranslation` → `Body` + `ArcWrapView` hoop | Launched at $v_0 = \sqrt{4 g R}$: inward normal $N(\alpha) = m g (2 + 3\cos\alpha)$ exact across trajectory; zero-reaction crossing at $\alpha = \frac{\pi}{2} + \arcsin(2/3) = 131.8103^\circ$ and $t = \sqrt{R/g}\ln\tan(\frac{\pi}{4} + \frac{\alpha}{4})$ |
| [`SlidingBeadsOnRotor.mo`](SlidingBeadsOnRotor.mo) | Variable moment of inertia / redistributing rotor (zero gravity) | `Fixed` → `Revolute` → `Body` (rod) + two radial `Prismatic` rails on `shaft.frame_b` → two `Body` beads | Exact axial angular momentum conservation $(I_{\text{rod}} + 2 m r^2)\omega = \text{const}$, radial end-stop velocity, perpendicular Coriolis cut force $2 m \dot{r}\omega + m r \dot{\omega}$, energy closure `8.0e-8 J` |
| [`SphereRollingInHemisphere.mo`](SphereRollingInHemisphere.mo) | Pure rolling on a curved circular track (finite ball radius) | `Fixed` → `Revolute(orbit)` → `FixedTranslation(R-r)` → `Revolute(spinRel)` → `Body` + `Rotational.Components.IdealGear(ratio=-R/r)` + `ArcWrapView` bowl | Zero slip $R\dot{\theta} + r\dot{\psi} = 0$, $K_R/K = 2/7$, $K_T/K = 5/7$, exact $f(\theta) = \frac{2}{7} m g \sin\theta$, and bottom normal $N = \frac{17}{7} m g$ invariant across warm ball-radius sweep $r/R \in \{0.067, 0.125, 0.250\}$ |
| [`HingedFallingRod.mo`](HingedFallingRod.mo) | Supported falling rigid rod & full world-frame hinge reactions | `Fixed` → `Revolute` → `FixedTranslation(L/2)` → `Body` → `FixedTranslation(L/2)` → massless tip `Body` | Exact $\alpha$, tip speed, COM acceleration, and world hinge reaction $(F_x, F_y)$ at $30^\circ$ from vertical; energy closure `1.2e-7 J` |
| [`MassivePulleySpringDrop.mo`](MassivePulleySpringDrop.mo) | Horizontal spring coupled over a massive disc sheave to a hanging mass | §11 single-sheave `PlanarRope` + `IdealGearR2T` on hanging load rack → `Revolute` + `Body` (disc) | Effective inertia $m + M/2$ independent of pulley radius $R_p$; exact speed $v(x)$, two-sided tension jump $T_{\text{right}} - T_{\text{left}}$, physical rope power `3.6e-14 W`, energy closure `2.4e-7 J`; verifies `checkTaut=true` boundary refusal at $T_{\text{left}}(0)=0$ |
| [`ObliqueSpringRing.mo`](ObliqueSpringRing.mo) & [`ObliqueSpringRingStatic.mo`](ObliqueSpringRingStatic.mo) | Closed-loop rotating radial spring + M3 nonlinear equilibrium & mode sweep | Vertical `Prismatic` + `Body` closed by `Revolute` + `Prismatic(useFlange=true)` + `Revolute` + `Translational.Components.Spring` | Exact horizontal-crossing speed and rod normal force $N_x(y)$; M3 `operating_point` + `spectrum` sweep over $L_0 \in \{0.60, 0.80, 1.00, 1.20\}\text{ m}$ matching nonlinear equilibrium root and small-oscillation $\omega$; energy closure `6.8e-7 J` |

## Running Verification

From the repository root using the pinned OpenModelica 1.28-dev Python/OMPython environment:

```powershell
& <python.exe> experiments/mech2-practice/verify_controls.py <scratch-output-dir>/controls
& <python.exe> experiments/mech2-practice/verify_survey.py <scratch-output-dir>/survey
```

Every model also exports clean native 3D visualization XML under `omc` `+d=visxml` (zero missing MAT references, zero nonfinite bindings) and can be opened directly in OMEdit 1.28-dev via **Simulation → Simulate with Animation**.

## Summary of Recurring Limitations & Proposed Fixes

No tested pattern required hand-written equations of motion. The highest-impact recurring friction points observed across all 8 models were:

1. **Helper friction (`sollab_analysis.py`):** `energy_ledger` rejects all Cookbook §4 models with `if animate;` visualizers because OMC 1.28-dev serializes `condition` as `{"binding": true}` rather than bare `true`; `SUPPORTED_ENERGY_CLASSES` omits passive `IdealGear`, `ArcWrapView`, `SheaveView`, and `PlanarMechanics.Visualizers.Advanced.Arrow`; and passive visualizer pose bindings inflate `audited_equations` lists to 15–27 strings. *Proposed fix:* unwrap `{"binding": bool}` in `sollab_analysis.py`, whitelist those passive classes, skip passive visualizer pose bindings during equation audit, and surface `getErrorString()` on build failures.
2. **Visualization gaps (`PlanarRope` & `Visualizers`):** `PlanarRope(animate=true)` renders non-physical virtual-tail spans in §11 winding/split-sheave assemblies and draws a static sheave behind overlaid spinning `DiskView` drums; `DiskView` lacks a `showSpoke` toggle for tiny point beads; there is no zero-load `ArrowView` for dynamic force vectors. *Proposed fix:* add `animateSpan` / `animateSheave` booleans (`Evaluate=true`) to `PlanarRope` and `showSpoke` to `DiskView`.
3. **Cookbook clarifications (applied in `docs/AUTHORING-COOKBOOK.md`):** Documented `Revolute.z` and connector flow-sign conventions (§2), `ArcWrapView` for hollow hoops and curved tracks (§4), exact single-assignment `t_refusal` `when`-equation syntax and separated `connect`/guard sections (§7.1 #4), and `checkTaut=false` with explicit non-negative tension guards when an unstretched spring meets `PlanarRope` (§11).
4. **Candidate cookbook pattern (proposal):** Promote the verified pure-component curved-rolling composition (`Revolute` + `FixedTranslation(R-r)` + `Revolute` + `IdealGear(-R/r)` + traction guard) once `IdealGear` is whitelisted in `sollab_analysis.py`.
