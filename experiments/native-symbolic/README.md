# Native symbolic extraction

OpenModelica 1.28.0-dev.2213 (gc3316fef06), MSL 4.1.0 and PlanarMechanics 1.7.0 on Windows; the table reports this runtime. Coordinator qualification on OpenModelica 1.27.1 (`SOLLAB_OMHOME` pointing at a 1.27.1 install) reproduced every refusal and admitted case: rate errors at most 1.61e-15, trajectory errors at most 2.07e-7 and identical frequencies.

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

`verify.py` compares each admitted reduced state-rate system with an independent balance in SymPy. The double pendulum comparison substitutes the extracted accelerations into independently constructed Euler-Lagrange residuals. OMC runs for 2 s at 400 output intervals and solver tolerance 1e-10. The rate check compares against native derivative channels. The trajectory check compares with a high-accuracy integration of the independent balance at native sample times and native initial state. Each error is the maximum channel error divided by that channel's peak reference magnitude, with acceptance at 2e-6. Frequencies are the magnitudes of the imaginary eigenvalues at zero state, compared with the independent Jacobian at relative tolerance 1e-8. For the two damped cases they are damped frequencies.

| Case and parameter order | Parameter points | Relative rate errors | Relative trajectory errors | Frequencies in rad/s |
|---|---|---|---|---|
| SpringMass (m, k, d) | (2, 12, 0.8) / (1.4, 18, 0.3) | 0 / 3.45e-15 | 7.66e-9 / 8.24e-9 | 2.441311 / 3.584085 |
| SeriesRLC (R, L, C) | (0.6, 2, 0.2) / (1, 1.4, 0.3) | 2.02e-16 / 1.11e-15 | 2.16e-8 / 4.07e-8 | 1.574008 / 1.501133 |
| Pendulum (m, L, g) | (2, 0.9, 9.81) / (3, 1.2, 8) | 3.82e-16 / 8.33e-16 | 1.44e-7 / 9.03e-8 | 3.301515 / 2.581989 |
| DoublePendulum (M, m, L, ell, g) | (3, 2, 0.9, 0.7, 9.81) / (2, 1.1, 1.2, 0.8, 8) | 1.61e-15 / 1.01e-15 | 5.65e-7 / 1.66e-7 | (2.734581, 5.834884) / (2.224307, 4.570097) |
| CartPendulum | Refused | `slide.e[1]` is a calculated parameter with no supported scalar binding | — | — |
| RopeRest | Refused, 4 event indicators and 1 regular `when` | Native-only pose and tension comparison at spring stiffness 16 and 24 gave relative errors 0 / 2.9e-16 | — | — |

The spring fixture also verifies the derived native relation `body.a`. The two-link fixture supports a 2-by-2 reduced solve in joint coordinates. Its 18 torn assignments and 20 exported Jacobian entries contrast with 7 and 8 for the single pendulum. Rotation derivatives and trigonometric products are already visible at two links. The prototype does not perform symbolic index reduction, branch continuation or a coordinate change. `RopeRest` also exports three torn systems, including one with three tear variables, and a wrap state; handling its events alone would leave the coupled constraint and dependent-coordinate problem open. Automatic reduced mass and stiffness for rigid-body rope assemblies remains open.

## Refusal contract

The extractor imports the complete supported **regular scalar real** system or raises `SymbolicRefusal`. It admits resolved scalar assignments and linear torn blocks with at most two tear variables. It has no general Modelica function evaluator. Active events, sampled time events, top-level inputs, active friction logic, tables, external objects and unsupported calls, runtime conditions or guards, unresolved or cyclic bindings, missing rates, unsupported arrays or blocks, and singular solves are refused. A runtime assertion is admitted only when the supported scalar parser proves its comparison true. For instance, the RLC's fixed-temperature margin reduces to a positive constant. Compiler Jacobian rows are derived metadata; the extractor differentiates the recovered vector field itself.

Only explicitly selected independent changeable Real parameters remain symbolic. Folded, absent, calculated, or unused selections are refused. Other settings use the existing compiled/default configuration. Static equations are the state rates set to zero, and `linearization` checks the supplied equilibrium before differentiating. Returned `nonzero` conditions include original scalar divisors and torn block determinants even when they cancel. The expressions are conditional on these constraints and successful OMC initialization. Initialization equations, parameter validity assertions and physical admissibility remain native checks. Successful algebraic extraction does not qualify extrapolation across singularities or changes of topology.
