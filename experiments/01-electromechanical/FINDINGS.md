# Findings — Exploration 01

**Executed:** commit [62050c6](https://github.com/physicsvigilante/sollab/commit/62050c6c176e9559826c33b53ded908b6efc0702), [Actions run 46456777829](https://github.com/physicsvigilante/sollab/actions/runs/46456777829), job 141981839444. All steps passed. Artifact [15395614275](https://github.com/physicsvigilante/sollab/actions/runs/46456777829/artifacts/15395614275), SHA-256 `f6e17e9e405e6adc057e7c8340f80e74dec07336da283bf7345e9d8bfdbd30fc`; downloaded ZIP digest matches, contains 11 files including trajectory.csv, flattened.mo, linearized.mo, result.json, status.json (exit 0). Artifact retention is seven days; this text preserves the salient results beyond that. Re-run the source commit to regenerate full evidence.

**Runtime:** Linux OMC 1.27.1, MSL 4.1.0, NumPy 1.21.5, SciPy 1.8.0, SymPy 1.9. The simulation and the separate native linearization took roughly 1.26 s and 1.24 s to compile respectively, and 0.027 s and 0.012 s to execute (OMC-reported timings; not total Actions wall time).

## Results

| Check | Observed | Criterion |
| --- | --- | --- |
| Trajectory sample count | 802 | >=801 |
| Max position difference vs independent DOP853 | 3.199e-9 m | <2e-6 m |
| Max velocity difference | 2.167e-8 m/s | <2e-6 m/s |
| Max current difference | 1.920e-8 A | <2e-6 A |
| Max energy residual | 8.169e-8 J | <1e-5 J |
| Max stored-energy observable difference | 1.332e-15 J | <1e-8 J |
| Native pole error | 1.776e-15 /s | <1e-5 /s |
| Max relative transfer-response error, seven sampled frequencies | 1.360e-15 | <2e-5 |

Final position 0.2999995501063 m, current 1.999999863018 A (expected equilibrium 0.3 m, 2 A). Maximum **sampled** displacement 0.302090252247 m at 1.91 s; not a continuous-extremum guarantee.

Native OMC exported:
```modelica
parameter Real A[3,3] = [-4,0,-6; 0,0,1; 3,-20,-1.2];
parameter Real B[3,1] = [2;0;0];
parameter Real C[1,3] = [0,1,0];
parameter Real D[1,1] = [0];
```
with zero state and input at linearization. State ordering: coil.i, damper.s_rel, damper.v_rel. Input u, output y. Because the damper's other flange is fixed at zero, these coordinates equal current, mass position and velocity in this specific model. Poles: -2.2104484907 and -1.4947757546 ± 5.8272974715 j per second. All have negative real parts. The independent transfer function is H(s)=6/(s^3+5.2 s^2+42.8 s+80), DC gain 0.075 m/V.

## What we learned

- A reusable native MSL plant can be placed inside a separate investigation model with free energy equations. No custom components, registry or physics engine required for this case.
- OMC's native instantiateModel and linearize supply two different kinds of mathematical evidence: flattened equations and a numerical state-space realization. Both are useful. Do not confuse a flattened system with an independently verified reduced ODE.
- State selection is compiler-dependent: the selected states in the actual export were not ordered or named as in our hand derivation. Preserve the mapping and compare physical input/output behavior instead of requiring matrix entries in an assumed ordering.
- An independently derived reference ODE validates the simulation for the tested initial conditions and excitation. Conservation is useful corroboration; the accumulation equations use the same native trajectories and do not independently establish model intent.
- Native linearization plus simple numerical analysis yields stability and frequency response without writing a general linearizer. The comparison used an independent analytical state-space system, not a separate forced-sinusoid experiment.
- The first case is exactly linear, at a known equilibrium. It establishes an encouraging capability, not correctness for nonlinear or switched models. The matrix parser is deliberately experiment-specific. No generalized verification infrastructure was added.
- Local Windows execution remains untested. No changes were made outside SolLab. No failures occurred in this run.

## Next exploration candidate

A genuinely nonlinear coupled electrothermal system, with temperature-dependent resistance, feedback, and an operating point found by physical reasoning and native initialization. Test when steady-state and linearized conclusions agree with direct transient perturbations, including a case where thermal equilibrium ceases to exist. This is a proposed scientific direction, not yet implemented.
