# Native symbolic extraction

Experimental extraction qualified on OpenModelica 1.28.0-dev.2213 (gc3316fef06) and 1.27.1 with MSL 4.1.0 and PlanarMechanics 1.7.0 on Windows. Set `SOLLAB_OMHOME` to the 1.27.1 install to reproduce that runtime.

## Route comparison

| Export | Fidelity and parameter retention | Parser consequences |
|---|---|---|
| `instantiateModel` | Flattens native components and connections before index reduction, state selection and tearing. Structural branches are already specialized. CartPendulum still exposes the prismatic vector binding `slide.e = slide.r / sqrt(...)`. A parameter declaration alone is insufficient evidence that the backend retained a dependency. | Requires a Modelica parser for declarations, functions, arrays and equation/algorithm sections, then DAE reduction for the selected coordinates. Useful for investigating missing backend bindings. |
| `dumpXMLDAE(...,"backEnd",addMathMLCode=true)` | Includes differentiated equations and compiler variables. SpringMass exports 17 equations including generated `$DER.` names. SeriesRLC splits its export across `equations` and `simpleEquations`. Specialization has already occurred. | Content MathML makes elementary operators structured. A consumer still needs OMC-specific derivative forms, every equation section, alias and parameter provenance, and its own elimination order. |
| `*_info.json` with `-d=infoXmlOperations`, plus `*_init.xml` | Uses simulation-stage assignments, residuals and tear membership. The companion build XML identifies states, signed aliases and independent changeable parameters. The three Folded controls have `isValueChangeable=false`. A missing scalar binding still forces refusal even when native code computes it. | JSON structures equation kinds and block membership. Expressions remain compiler text, so this prototype accepts a small scalar grammar and rejects unsupported shapes. |
| Symbolic linearization | OMC differentiates the compiled system and evaluates the matrices at the native operating point. Existing PendulumRest exports at stiffness 7 and 14 give A[2,1] of 2.81 and -4.19 at zero angle. Parameters are specialized to the run. | Small numeric matrix with state labels. Useful for local stability and frequency checks. It does not supply a nonlinear balance or a symbolic parameter family. |

The prototype uses the third route because it can reuse OMC's solve decomposition and check state and parameter metadata from the same build. See the [OMC scripting API](https://openmodelica.org/doc/OpenModelicaUsersGuide/latest/scripting_api.html) for export commands. Build pairing is the caller's responsibility. Model-name agreement alone cannot establish that two files came from the same build.

## Reproduce

Run `python experiments/native-symbolic/verify.py` with the pinned native toolchain and a Python environment containing SymPy, SciPy and NumPy. The script builds in a fresh temp directory and prints its path. Run `python -m unittest discover -s tests -p test_native_symbolic.py` for export-level controls.

`verify.py` compares each admitted rate system with an independent balance in SymPy. For the double pendulum, cart–pendulum and two-mass chain, it derives the kinetic and potential energies from the geometry and compares the extracted rates, mass, unforced generalized forces and rest stiffness symbolically with the Euler–Lagrange equations. Those three models use constant torque or force sources with independently varied parameters to probe the acceleration response.

OMC runs for 2 s at 400 output intervals and solver tolerance 1e-10. The rate check compares the extracted field with native derivative channels. The trajectory check compares a high-accuracy integration of the independent balance at the native sample times and initial state. Errors are the maximum across channels of absolute error divided by the peak reference magnitude, with acceptance at 2e-6. Frequencies are the magnitudes of the imaginary eigenvalues at unforced zero state and agree with the independent Jacobian at relative tolerance 1e-8. The cart has one zero-frequency translation mode.

| Case | 1.27.1 rate errors | 1.27.1 trajectory errors | 1.28-dev rate errors | 1.28-dev trajectory errors |
|---|---|---|---|---|
| SpringMass | 0 / 3.45e-15 | 3.82e-8 / 1.20e-8 | 0 / 3.45e-15 | 7.66e-9 / 8.24e-9 |
| SeriesRLC | 2.02e-16 / 1.11e-15 | 2.50e-8 / 3.94e-8 | 2.02e-16 / 1.11e-15 | 2.16e-8 / 4.07e-8 |
| Pendulum | 5.09e-16 / 8.33e-16 | 3.19e-8 / 2.07e-8 | 3.82e-16 / 8.33e-16 | 1.44e-7 / 9.03e-8 |
| DoublePendulum | 1.26e-15 / 1.89e-15 | 2.18e-7 / 3.01e-7 | 1.12e-15 / 1.71e-15 | 2.03e-7 / 6.16e-7 |
| CartPendulum | 1.11e-15 / 1.33e-15 | 5.36e-8 / 3.61e-8 | 1.11e-15 / 9.95e-16 | 3.46e-7 / 3.95e-8 |
| TwoMassChain | 3.81e-16 / 1.08e-15 | 1.90e-8 / 8.85e-9 | 2.02e-16 / 1.08e-15 | 1.07e-7 / 6.52e-8 |

The cart exercises an array equation for `slide.e`. The chain exercises parameter-section scalar assignments for the two components of `scaled`. The spring also verifies the native relation `body.a`. The verification script lists the parameter tuples and prints the frequencies for both points. [Verification script](verify.py)

## Mechanical reduction

Pass the complete position and velocity state pairs to `system.mechanical_reduction` with an ordered mapping from independent symbolic parameter names to native source flange paths. For example, the two-mass chain uses `efforts={"push1": "force1.flange", "push2": "force2.flange"}`.

The export must identify an MSL 4.1 `ConstantForce` or `ConstantTorque` with disabled support and a direct unit binding from the independent parameter to the source. The MSL equations set the flange flow into the source to minus that parameter. The reducer resolves the flange position through scalar relations and signed aliases and differentiates it along the extracted kinematics. It requires exact agreement with the paired state velocity in the matching SI units, proving the delivered power is `u * v`. Unresolved sources and scaled, reversed or non-conjugate flange motions are refused.

The acceleration Jacobian with respect to the verified probes gives inverse mass. The reducer checks affine effort dependence, symmetric position-dependent mobility and nonsingularity. It refuses a mass that fails Sylvester's criterion and exposes any unresolved leading principal minor inequalities in `positive_definite`. The ladder checks those inequalities at both parameter points, at rest and at every sampled native position. Apply the returned `nonzero` and `positive_definite` conditions over the intended domain. The optional `stiffness` method differentiates the unforced forces at a verified rest equilibrium.

| Probe control | Native witness |
|---|---|
| `IdealGear` with ratio 2 | Source speed equals twice rotor speed. |
| Reversed orientation with ratio -1 | Source and rotor speeds have opposite signs. |
| Swapped double-pendulum probe pairing | The two sources follow distinct joint speeds. |

The reducer refuses all three on both runtimes. Export fixtures also cover scaled or reversed effort bindings and a negative mass response.

### Effort isolation (independent review, 2026-12-04)

**Defect.** An independent review found that the reducer silently accepted a probe that also drives a second source. Its `Echo` model adds an MSL `Force` with `echo.f = drive.f_constant` to a spring–mass. The native release acceleration is 2u/m, but the reducer returned M = m/2 and K = k/2. Both are positive definite, and M·dv/dt = F + u holds identically, so no later check could notice.
- The reviewer confirmed this on OMC 1.27.1 (Linux).
- Neon had found the same gap earlier, with a 2-DOF cart–pendulum.

**Cause.** OMC merges the second source into the flange flow sum, which becomes `2*drive.f_constant`, and keeps `echo.f` only as an alias of `drive.f_constant`. In the compiled export, a legitimate joint torque connected to the source is also an alias of `drive.f_constant`. So the compiled equations cannot separate the two cases.

**Correction.** Pass `flat_path`, the `instantiateModel` output of the same build, to `extract`. In the flattened model, the independent parameter, the source parameter and the source force variables may appear only in:
- their own declarations, with the source parameter bound to exactly the independent parameter;
- the source's own equations;
- one connection flow sum that contains the source flange flow once.

Any other use is refused with the offending statement: a second source, a calculated parameter, a start value, an initial equation or an algorithm. Without `flat_path` every probe is refused. The compiled-export checks are kept, and now report their reason.

| Control (`EffortIsolation.mo`) | Native release acceleration | Reducer |
|---|---|---|
| `Single`: one ConstantForce probe | u/m | Admitted: M = m, K = k. Native x(t) matches u/k·(1 − cos(√(k/m)·t)) within 1.32e-9 m (1.28-dev) and 3.91e-9 m (1.27.1) |
| `Echo`: `echo.f = drive.f_constant` | 2u/m | Refused: `echo.f = drive.f_constant` |
| `DirectEcho`: `echo.f = u` | 2u/m | Refused by the compiled-export alias check |
| `HalfViaFlange`: `extra.f = 0.5*drive.flange.f` | u/(2m) | Refused: `extra.f = 0.5 * drive.flange.f` |
| `ReversedTwice`: `extra.f = -2*drive.f_constant` (total coefficient −1) | −u/m | Refused: `extra.f = -2.0 * drive.f_constant` |
| `EchoElsewhere`: echo on a second mass | u/m on each mass | Refused: `echo.f = drive.f_constant` |
| `CalculatedEcho`: `final parameter copy = 3*drive.f_constant` | 4u/m | Refused by the compiled-export parameter check |
| `ScaledCartPendulum`: both cart–pendulum probes echoed | (not simulated) | Refused: `driveExtra.tau = drive.tau_constant` |

The same results hold on 1.27.1 and 1.28-dev. Every published rate, trajectory and frequency figure above is unchanged on both runtimes; see [`evidence/`](evidence/). `tests/test_native_symbolic.py` adds 13 flattened-model controls with synthetic text.

**Scope.** The isolation check reads the flattened model's declarations and equations as text, after removing strings. It refuses rather than parses anything it does not recognise: for example, a probe used inside `if`, `for` or `when` statements, or in a function call. Pairing of the flattened model with the build is the caller's responsibility, like the existing JSON/XML pairing; only the class name is checked.

## Guarded rope

`RopeRest` is refused on both runtimes. Each export has four wrap-exit indicators and a regular `when` updating `rope.wrapExited[1]`. The guards reference computed wrap angles and sine and cosine values. Both exports also contain a nonlinear torn block for dependent position `b.s`: its residual enforces squared end-to-pulley distance and does not provide a selected symbolic root over a supplied domain. Fixing the wrap flag would still require a valid branch of that constraint and a proof that the resulting trajectory stays inside the mode guards. Both exports have a separate one-variable velocity solve and a three-variable linear block for `a.a`, `b.a` and `rope.T`. Enlarging the linear solve alone would leave the nonlinear branch and guard checks unresolved, so the block limit stays at two. Automatic reduced mass and stiffness for rigid-body rope assemblies remains open.

The native-only rope pose and tension checks at spring stiffness 16 and 24 gave relative errors of 0 / 3.69e-16 on 1.27.1 and 0 / 2.9e-16 on 1.28-dev. These point checks cover the initialized equilibria.

## Refusal contract

The extractor imports the complete supported **regular scalar real** system or raises `SymbolicRefusal`. It admits resolved scalar assignments and linear torn blocks with at most two tear variables. Calculated Real parameters can use a scalar assignment in the parameter section, including an assignment to a scalarized array element. The supported whole-vector form is a one-dimensional Real parameter vector divided by a scalar square root, with matching contiguous component metadata and matching compiler dependency names. The calculated binding must resolve through parameters or constants. Missing, ambiguous, cyclic or non-parameter dependencies are refused, including calculated parameters with only start or initial values. The square-root and divisor checks still apply.

Active events, sampled time events, top-level inputs, active friction logic, tables, external objects and unsupported calls, runtime conditions or guards, missing rates, unsupported arrays or blocks, and singular solves are refused. A runtime assertion is admitted only when the supported scalar parser proves its comparison true. For instance, the RLC's fixed-temperature margin reduces to a positive constant. Compiler Jacobian rows are derived metadata; the extractor differentiates the recovered vector field itself.

Only explicitly selected independent changeable Real parameters remain symbolic. Folded, absent, calculated, or unused selections are refused. Other settings use the existing compiled/default configuration. Static equations are the state rates set to zero, and `linearization` checks the supplied equilibrium before differentiating. Returned `nonzero` conditions include original scalar divisors and torn block determinants even when they cancel. The expressions are conditional on these constraints and successful OMC initialization. Initialization equations, parameter validity assertions and physical admissibility remain native checks. Successful algebraic extraction does not qualify extrapolation across singularities or changes of topology.
