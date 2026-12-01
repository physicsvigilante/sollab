# Milestone 1 Qualification Suite — `Sollab.Ropes.PlanarRope`

Reproducible dual-runtime qualification suite for the standard Modelica package [`Sollab/`](../../Sollab/package.mo) (`Sollab.Geometry`, `Sollab.Ropes.PlanarRope`, `Sollab.Visualizers`, `Sollab.Examples`).

## Run Command

```powershell
# Isolated active desktop runtime (OpenModelica 1.28-dev)
python tests/m1_planar_rope/qualify_m1.py `
  --omc <path-to-1.28-dev-omc.exe> `
  --appdata <path-to-isolated-profile-AppData-Roaming> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>

# Stable OpenModelica 1.27.1 runtime
python tests/m1_planar_rope/qualify_m1.py `
  --omc <path-to-1.27.1-omc.exe> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>
```

## Verified Dual-Runtime Results (2026-12-01)

All 23 checks passed on **both** runtimes (`23/23` on `OpenModelica v1.27.1 (64-bit)` and `23/23` on `v1.28.0-dev.2213+gc3316fef06.cmake`) using `Modelica 4.1.0` and `PlanarMechanics 1.7.0` (`8cfd9191`).

| ID | Benchmark / Qualification Check | `1.27.1` (Stable) | `1.28.0-dev.2213` (Desktop) |
|---|---|---|---|
| **Q01** | `Sollab.Geometry` (`signedTangent`, `wrapSweep`) | PASS (`max_err = 4.44e-16`, 0 warns) | PASS (`max_err = 4.44e-16`, 0 warns) |
| **Q02** | Direct taut tether (`nPulleys = 0`) | PASS (`|T-T_exact| = 1.07e-14 N`, `|dE| = 3.64e-8 J`) | PASS (`|T-T_exact| = 1.07e-14 N`, `|dE| = 9.30e-8 J`) |
| **Q03** | `mech_sb` Atwood transverse bias (`15` vs `303/20`) & reversal (4/4) | PASS (`max_err = 2.10e-16`) | PASS (`max_err = 3.55e-15`) |
| **Q04** | `mech_sb` external unequal-radius common tangent (`R=(6,1)`, `53/11`) | PASS (`max_err = 1.71e-14`) | PASS (`max_err = 1.42e-14`) |
| **Q05** | `mech_sb` internal crossed common tangent (`R=(2,1)`, `50/3`) | PASS (`max_err = 2.96e-14`) | PASS (`max_err = 2.84e-14`) |
| **Q06** | `mech_sb` eccentric rotating carrier (`10/3`, `5/3`) & relabeling | PASS (`max_err = 3.55e-15`) | PASS (`max_err = 3.55e-15`) |
| **Q07** | `mech_sb` translating wedge + pulley (`T=15`) & contact separation (`-560/359`) | PASS (`max_err = 8.88e-16`, refused) | PASS (`max_err = 8.88e-16`, refused) |
| **Q08** | `mech_sb` two independent ropes on one pulley hub (`15`, `30`, `-90 N`) | PASS (`exact`) | PASS (`exact`) |
| **Q09** | `mech_sb` two grooves one carrier (`36/11`), Galilean boost & reversal | PASS (`max_err = 8.88e-16`) | PASS (`max_err = 8.88e-16`) |
| **Q10** | `mech_sb` 4-pulley `Y_center_end` self-anchor (`ThreeMovablePulley`) | PASS (`L0_err = 0.00`, `acc/T = 5.33e-15`) | PASS (`L0_err = 7.11e-15`, `acc/T = 7.11e-15`) |
| **Q11** | `mech_sb` redirected movable pulley + spring (`ω² = 20/11`, 5 s) | PASS (`eq = 0.00`, `5s = 3.80e-8`) | PASS (`eq = 0.00`, `5s = 1.80e-7`) |
| **Q12** | Independent polar-RK4 transient oracle (`primary`, 129 steps) | PASS (`max\|dq\| = 5.87e-12`, `\|dT\| = 4.47e-11`) | PASS (`max\|dq\| = 9.27e-12`, `\|dT\| = 3.14e-11`) |
| **Q13** | Independent polar-RK4 transient oracle (`mounted`, 129 steps) | PASS (`max\|dq\| = 7.69e-12`, `\|dT\| = 1.13e-11`) | PASS (`max\|dq\| = 1.24e-11`, `\|dT\| = 3.85e-11`) |
| **Q14** | `TwoPulleyOblique` invariance (visual/spin/reversal) & 100 s drift | PASS (`vis = 2.13e-14`, `rev = 2.13e-14`, `100s \|dE\| = 1.09e-6 J`, `phase = 9.25e-8`) | PASS (`vis = 2.13e-14`, `rev = 4.26e-14`, `legacy = 4.91e-7`, `100s \|dE\| = 2.20e-6 J`) |
| **Q15** | `SixPulleyOblique` parity, energy, phase & cost | PASS (`\|dE\|/E = 5.05e-8`, `phase = 2.98e-7`, `backend = 4.01 s`, 0 warns; legacy failed build on 1.27.1) | PASS (`legacy_diff = 2.17e-6`, `\|dE\|/E = 5.66e-8`, `backend = 1.41 s` 0 warns vs legacy `12.38 s` 39 warn lines) |
| **Q16** | Lower lift-off (`m1 = 3.0`) across `tol = 1e-4, 1e-8, 1e-10` (assert & terminate) | PASS (5/5 caught at `1.0855–1.0863 s`, `minSin >= 0.0010`) | PASS (5/5 caught at `1.0856–1.0863 s`, `minSin >= 0.0010`) |
| **Q17** | Upper `2*pi` wrap boundary (assert & terminate) | PASS (`assert` refused, `terminate` at `1.8672 s`, `wrap = 6.28219 rad`) | PASS (`assert` refused, `terminate` at `1.8672 s`, `wrap = 6.28219 rad`) |
| **Q18** | Grazing / brief dip below `minWrap` caught on first crossing | PASS (`t_stop = 0.31868 s`, exact `0.31868 s`) | PASS (`t_stop = 0.31868 s`, exact `0.31868 s`) |
| **Q19** | Dynamic slackness (`T -> 0`, assert & terminate) | PASS (`assert` refused, `terminate` at `y = 0.500000`, exact `0.5`) | PASS (`assert` refused, `terminate` at `y = 0.500000`, exact `0.5`) |
| **Q20** | Degenerate tangent leg (static & dynamic, assert & terminate) | PASS (`static` & `dyn` refused, `terminate` at `L1 = 0.05000`) | PASS (`static` & `dyn` refused, `terminate` at `L1 = 0.05000`) |
| **Q21** | Fixed-length initialization (`useInitialLength = false`) & infeasible refusal | PASS (`xB = 4.8`, `T = 64/19`, `alpha = 32/19`, `L=1` refused) | PASS (`xB = 4.8`, `T = 64/19`, `alpha = 32/19`, `L=1` refused) |
| **Q22** | Warm `-override` & `-stopTime` without recompilation (`isValueChangeable`) | PASS (4/4 changeable, `\|dE\|/E = 6.57e-8`) | PASS (4/4 changeable, `\|dE\|/E = 1.83e-7`) |
| **Q23** | Matched authoring & translation cost (`Sollab` vs legacy `SollabRope.mo`) | PASS (`TwoPulley` 103 LOC, `SixPulley` 98 LOC vs legacy 341 LOC; 0 warns) | PASS (`6-pulley` backend `1.41 s` 0 warns vs legacy `12.38 s` 39 warn lines) |

Native 3D scene XML export (`-d=visxml`, 1.28-dev): `Sollab.Examples.TwoPulleyOblique` produces **38 shapes** (`55.5 KB`) and `Sollab.Examples.SixPulleyOblique` produces **92 shapes** (`134.1 KB`) with zero warnings.

## Engineering Findings Caught by Dual-Runtime Qualification

1. **`wrap[k]` requires `stateSelect = StateSelect.always`:** Without it, OpenModelica's Old Backend Pantelides index reduction can demote `wrap[k]` to a dummy state when all rope nodes share a moving carrier (`T06_TranslatingWedgePulley`). Fixing `wrap[k]` as a continuous state makes both `1.27.1` and `1.28-dev` translate cleanly with zero warnings.
2. **Discrete `wrapExited[k]` latch required for `1.27.1` fail-closed enforcement:** On OpenModelica `1.27.1`, an `assert(false, ...)` placed directly inside a `when` clause can be suppressed during event-search retries (`Found event, previous asserts are ignored.`). Latching `discrete Boolean wrapExited[k] = true` inside `when` and asserting `assert(not wrapExited[k], ...)` outside `when` guarantees deterministic fail-closed aborts on both `1.27.1` and `1.28-dev`.
