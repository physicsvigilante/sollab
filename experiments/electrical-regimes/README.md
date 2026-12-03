
# Electrical feedback, magnetic coupling, and dielectric limits

Run `python experiments/electrical-regimes/verify.py` from the repository root with the Windows native analysis toolchain and its SciPy environment. The verifier compiles native Modelica with `tools/native_run.py` and uses a temporary directory for build and simulation output. Results below are from OpenModelica 1.28.0-dev.2213 and MSL 4.1.0+maint.om.

## Electrothermal feedback

An ideal current source drives an ohmic resistor with a positive, constant temperature coefficient. The resistor and body share a single temperature and the body rejects heat through a linear conductance to a fixed bath. The model assumes constant heat capacity and neglects spatial gradients, radiation, changes in material properties beyond the linear resistance law, and source compliance limits.

The independent thermal balance gives a temperature-rise growth rate `(I^2 R0 alpha - G)/C`. The native circuit and thermal network reproduce the stable, zero-rate and unstable cases.

| Current (A) | Growth rate (1/s) | Rise at 6 s (K) |
|---:|---:|---:|
| 1.4 | -0.149426 | 10.804234 |
| 1.936492 | 0 | 31.304348 |
| 2.4 | 0.167791 | 82.946216 |

The critical case grows linearly because the initial heating remains positive. The unstable case demonstrates the feedback of the idealized constitutive laws over the test interval. Predicting a material failure temperature or the subsequent transient needs additional material and source data.

## Coupled coils

Two isolated resistive loops use an MSL linear mutual inductor with constant self and mutual inductances. The primary is driven by a constant voltage from zero winding currents. Core loss, saturation and stray capacitance are excluded. The isolated-loop wiring follows [physlab's E4_TransformerRectifier](https://github.com/physicsvigilante/physlab/blob/991c4d0eb2d5a28ac0d806ed586ebd84b787c534/benchmarks/r3a/E4_TransformerRectifier.mo) under the sibling reuse grant. This experiment uses a resistive secondary and a DC transient.

A SciPy Radau integration of the independent two-loop voltage balance checks both winding currents. The energy ledger includes the mutual term in the magnetic energy.

| Coupling | Peak secondary current magnitude (A) | Inductance matrix condition number |
|---:|---:|---:|
| 0 | 0 | 1.70 |
| 0.6 | 0.529230 | 4.48 |
| 0.95 | 0.962556 | 42.0 |
| 0.999 | 1.066784 | 2140 |

At exactly unit coupling the inductance matrix has rank one. With both currents constrained to start at zero, the applied winding voltage has a nonzero projection onto the null direction. The zero-current initial condition is therefore incompatible and OMC fails during initialization. An exact ideal-coupling investigation would need compatible initialization or a separately formulated ideal transformer circuit with a magnetizing branch.

## Dielectric limit

A linear lumped capacitor starts uncharged and charges through an ohmic resistor under constant voltage. The specified symmetric voltage limit represents a uniform field threshold with a fixed gap. The model uses a native state event to stop at either polarity. It covers the pre-breakdown circuit and the first crossing. Post-breakdown conduction, arc energy, and recovery require a constitutive model and independent evidence.

| Supply (V) | Result | Final time (s) | Final capacitor voltage (V) |
|---:|---|---:|---:|
| 5 | Below threshold | 6 | 4.915601 |
| 6.5 | Asymptotic approach | 6 | 6.390281 |
| 9 | Positive crossing | 1.882973 | 6.5 |
| -13 | Negative crossing | 1.018926 | -6.5 |

The independent RC transient gives both the voltage trajectory and the finite crossing time. At a supply equal to the voltage limit, the exact trajectory remains below it at every finite time. The numerical control checks that behavior over the six-second test window.

## Verification and capability candidates

The verifier scales trajectory errors by the peak reference signal and checks relative crossing-time and crossing-voltage errors. The electrothermal and dielectric runs close energy with Sollab's audited `energy_ledger` (tolerance `1e-6` of the supplied work); the dielectric stop condition is the only audited non-connect statement. `energy_ledger` refuses the MSL `Basic.Transformer`, so the coupled-coil runs use a hand-assembled ledger with stored energy `i^T L i / 2` (tolerance `2e-5`, allowing for sampled power quadrature near the short leakage time scale). Oracles read every component parameter back from the native result. Across all successful runs, the maximum relative trajectory and energy errors were `8.23e-8` and `2.52e-6`, respectively.

The Modelica assemblies required component parameters, connections and the dielectric stop condition. The Python verifier still assembles the coupled-coil energy balance, constructs the inductance matrix and its singular-limit compatibility check, and derives the closed-form temperature and voltage oracles. Candidates for follow-up are `energy_ledger` support for `Basic.Transformer` (mutual inductance) and a documented ideal-coupling initialization recipe. A physical dielectric-breakdown component would need an owner decision about the discharge regime and its validation data.
