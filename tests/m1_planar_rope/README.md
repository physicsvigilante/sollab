# Milestone 1 Qualification Suite — `Sollab.Ropes.PlanarRope`

Reproducible dual-runtime qualification suite for the standard Modelica package [`Sollab/`](../../Sollab/package.mo) (`Sollab.Geometry`, `Sollab.Ropes.PlanarRope`, `Sollab.Visualizers`, `Sollab.Examples`).

## Run Commands

```powershell
# Harness fail-closed self-test (no OpenModelica required; verifies NaN/Inf/truncation/build-error rejection)
python tests/m1_planar_rope/qualify_m1.py --self-test --out <scratch-self-test-dir>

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

## Verified Dual-Runtime Results (2026-12-01, M1 + Geometric & Visual Authoring)

- **Harness self-test (`--self-test`):** **12/12 PASSED** (rejects synthetic `NaN`, `Inf`, truncated `100 s` trajectories, non-monotonic timestamps, duplicate-timestamp padding, missing interior grid points, build/translation failures masquerading as refusals, wrong-category runtime errors, wrapper-name collisions on Q17/Q19, and post-init runtime errors on Q21).
- **Qualification suite:** **29/29 PASSED** on **both** `OpenModelica v1.27.1 (64-bit)` and `v1.28.0-dev.2213+gc3316fef06.cmake` using `Modelica 4.1.0` and `PlanarMechanics 1.7.0` (`8cfd9191`).
- **Desktop showcase regression (`Sollab.Examples.WedgeMultiPulleySprings`, 2.0 s, Q29):** PASS on both runtimes (`|dE| = 1.72e-6 J` on `1.27.1`, `2.10e-6 J` on `1.28-dev`, `anim_t0 <= 1.1e-14`, unrotated-rail `BoxView` `slope_dir = 0.0`, flush `seat_gap <= 9.7e-16 m`, dual `SpringView` `spring_err <= 1.3e-15 m`).

| ID | Benchmark / Qualification Check | `1.27.1` (Stable) | `1.28.0-dev.2213` (Desktop) |
|---|---|---|---|
| **Q01** | `Sollab.Geometry` (`signedTangent`, `wrapSweep`) | PASS (`max_err = 4.44e-16`, 0 warns) | PASS (`max_err = 4.44e-16`, 0 warns) |
| **Q02** | Direct taut tether (`nPulleys = 0`, 2 s transient) | PASS (`\|T-T_exact\| = 1.07e-14 N`, `\|dE\| = 3.64e-8 J`) | PASS (`\|T-T_exact\| = 1.07e-14 N`, `\|dE\| = 9.30e-8 J`) |
| **Q03** | `mech_sb` Atwood transverse bias (`15` vs `303/20`) & reversal (`t = 0` snapshot, 4/4) | PASS (`max_err = 2.10e-16`) | PASS (`max_err = 3.55e-15`) |
| **Q04** | `mech_sb` external unequal-radius common tangent (`R=(6,1)`, `53/11`, `t = 0` snapshot) | PASS (`max_err = 1.71e-14`) | PASS (`max_err = 1.42e-14`) |
| **Q05** | `mech_sb` internal crossed common tangent (`R=(2,1)`, `50/3`, `t = 0` snapshot) | PASS (`max_err = 2.96e-14`) | PASS (`max_err = 2.84e-14`) |
| **Q06** | `mech_sb` eccentric rotating carrier (`10/3`, `5/3`) & relabeling (`t = 0` snapshot) | PASS (`max_err = 3.55e-15`) | PASS (`max_err = 3.55e-15`) |
| **Q07** | `mech_sb` translating wedge + pulley (`t = 0` `T=15` & contact separation `-560/359` refusal) | PASS (`max_err = 8.88e-16`, refused) | PASS (`max_err = 8.88e-16`, refused) |
| **Q08** | `mech_sb` two independent ropes on one fixed pulley hub (`15`, `30`, `-90 N`, `t = 0` snapshot) | PASS (`exact`) | PASS (`exact`) |
| **Q09** | `mech_sb` two grooves one carrier (`36/11`), Galilean boost & reversal (`t = 0` snapshot) | PASS (`max_err = 8.88e-16`) | PASS (`max_err = 8.88e-16`) |
| **Q10** | `mech_sb` 4-pulley `Y_center_end` self-anchor (`ThreeMovablePulley`, `endMountPulley = 2`, `t = 0`) | PASS (`L0_err = 0.00`, `acc/T = 5.33e-15`) | PASS (`L0_err = 7.11e-15`, `acc/T = 7.11e-15`) |
| **Q11** | `mech_sb` redirected movable pulley + spring (`ω² = 20/11`, 5 s transient) | PASS (`eq = 0.00`, `5s = 3.80e-8`) | PASS (`eq = 0.00`, `5s = 1.80e-7`) |
| **Q12** | Independent polar-RK4 transient oracle (`primary`, 129 samples over `0.125 s`) | PASS (`max\|dq\| = 5.87e-12`, `\|dT\| = 4.47e-11`) | PASS (`max\|dq\| = 9.27e-12`, `\|dT\| = 3.14e-11`) |
| **Q13** | Independent polar-RK4 transient oracle (`mounted`, 129 samples over `0.125 s`) | PASS (`max\|dq\| = 7.69e-12`, `\|dT\| = 1.13e-11`) | PASS (`max\|dq\| = 1.24e-11`, `\|dT\| = 3.85e-11`) |
| **Q14** | `TwoPulleyOblique` invariance, 100 s drift & independent polar-circle length (`2002` rows) | PASS (`vis = 1.07e-14`, `rev = 3.91e-14`, legacy unavailable on 1.27.1, `100s \|dE\| = 1.21e-6 J`, `phaseRes = 1.03e-7` chord, `polar\|dL\| = 6.07e-8 m`) | PASS (`vis = 1.07e-14`, `rev = 1.07e-14`, `legacy_y1y2 = 4.91e-7`, `100s \|dE\| = 2.20e-6 J`, `phaseRes = 1.97e-7` chord, `polar\|dL\| = 1.08e-7 m`) |
| **Q15** | `SixPulleyOblique` `y0` parity, energy, phase & cost vs legacy | PASS (`y0(1.1) = -1.4916551`, legacy unavailable on 1.27.1, `\|dE\|/E = 5.05e-8`, `phaseRes = 2.98e-7` chord, `backend = 3.15 s`, 0 warns) | PASS (`legacy_y0_diff = 2.17e-6`, `\|dE\|/E = 5.66e-8`, `phaseRes = 9.06e-7` chord, `backend = 1.90 s` 0 warns vs legacy `9.71 s` 39 warn lines) |
| **Q16** | Lower lift-off (`m1 = 3.0`) across `tol = 1e-4, 1e-8, 1e-10` (assert & terminate, `minSin >= 0.0005`) | PASS (5/5 caught at `1.0855–1.0863 s`, `minSin >= 0.00100`) | PASS (5/5 caught at `1.0856–1.0863 s`, `minSin >= 0.00100`) |
| **Q17** | Upper `2*pi` wrap boundary (assert & terminate, `\|wrap - (2*pi - 1e-3)\| < 2e-3`) | PASS (`assert` refused dynamically, `terminate` at `1.8672 s`, `wrap = 6.28219 rad`) | PASS (`assert` refused dynamically, `terminate` at `1.8672 s`, `wrap = 6.28219 rad`) |
| **Q18** | Grazing / brief dip below `minWrap` caught on first crossing | PASS (`t_stop = 0.31868 s`, exact `0.31868 s`) | PASS (`t_stop = 0.31868 s`, exact `0.31868 s`) |
| **Q19** | Dynamic slackness (`T -> 0`, assert & terminate) | PASS (`assert` refused dynamically, `terminate` at `y = 0.500000`, exact `0.5`) | PASS (`assert` refused dynamically, `terminate` at `y = 0.500000`, exact `0.5`) |
| **Q20** | Degenerate tangent leg (static & dynamic, assert & terminate) | PASS (`static` & `dyn` refused, `terminate` at `L1 = 0.05000`) | PASS (`static` & `dyn` refused, `terminate` at `L1 = 0.05000`) |
| **Q21** | Fixed-length initialization (`useInitialLength = false`) & infeasible refusal (`L_fixed = 1.0`) | PASS (`xB = 4.8`, `T = 64/19`, `alpha = 32/19`, `L=1` refused) | PASS (`xB = 4.8`, `T = 64/19`, `alpha = 32/19`, `L=1` refused) |
| **Q22** | Warm `-override` (`m1=2.0, R1=0.40`) & `-stopTime=1.0` without recompilation (auto-`L0` mode) | PASS (4/4 changeable, `L0: 6.5795 -> 6.7023`, `\|dE\|/E = 6.57e-8`) | PASS (4/4 changeable, `L0: 6.5795 -> 6.7023`, `\|dE\|/E = 1.83e-7`) |
| **Q23** | Matched authoring & translation cost (single-model LOC + full legacy `SollabRope.mo` pkg) | PASS (`TwoPulley` 103 vs legacy model 83; `SixPulley` 98 vs legacy model 118, full legacy pkg 341; `3.15 s` 0 warns vs legacy unavailable) | PASS (`TwoPulley` 103 vs legacy model 83; `SixPulley` 98 vs legacy model 118, full legacy pkg 341; `1.90 s` 0 warns vs legacy `9.71 s` 39 warn lines) |
| **Q24** | Dynamically interacting two-rope compound Atwood (`T_up = 280/11`, `T_lo = 120/11`, `0.1 s`) | PASS (`12 rows`, `max_err = 7.11e-15`, 0 warns) | PASS (`12 rows`, `max_err = 7.11e-15`, 0 warns) |
| **Q25** | Same-plane overlapping pulley disk refusal & `pulleyPlane = {1, 2}` exemption (Pro CE-A) | PASS (default refused; `plane2 = 2` `max_err = 1.78e-15`, `T=15`, `a=±5`) | PASS (default refused; `plane2 = 2` `max_err = 8.88e-16`, `T=15`, `a=±5`) |
| **Q26** | Nonincident span-pulley obstruction refusal (Pro CE-B) & narrow `ThreeMovablePulley` exemption | PASS (CE-B refused; `ThreeMovablePulley(endMountPulley=0)` refused) | PASS (CE-B refused; `ThreeMovablePulley(endMountPulley=0)` refused) |
| **Q27** | `Sollab.Geometry.placeTangentNode` & `framePoint` round-trips & invalid `(R=1, s=0)` refusal | PASS (`5/5 + framePoint max_err = 1.11e-16`, invalid refused) | PASS (`5/5 + framePoint max_err = 1.11e-16`, invalid refused) |
| **Q28** | `InclineFourPulleySpring` warm `-override`, `BoxView`/`SpringView` seating, `G1` & footprint guards | PASS (`12/12` changeable, `anim_diff = 1.1e-16`, `sha_same=True`, `sup_err = 0.0`, `dir <= 6.7e-16`, `seat <= 1.7e-16 m`, `sp <= 1.1e-15 m`, `R2` `+0.08 m`, `G1` & `fp` refused) | PASS (`12/12` changeable, `anim_diff = 2.1e-14`, `sha_same=True`, `sup_err = 0.0`, `dir <= 6.7e-16`, `seat <= 1.9e-16 m`, `sp <= 1.1e-15 m`, `R2` `+0.08 m`, `G1` & `fp` refused) |
| **Q29** | `WedgeMultiPulleySprings` `animate` invariance, unrotated-rail `BoxView` & dual `SpringView` | PASS (`2 s`, `anim_t0 = 1.1e-14`, `anim_diff = 2.6e-11`, `\|dE\| = 1.72e-6 J`, `slope_dir = 0.0`, `seat_gap = 9.7e-16 m`, `spring_err = 1.3e-15 m`) | PASS (`2 s`, `anim_t0 = 0.0`, `anim_diff = 1.4e-13`, `\|dE\| = 2.10e-6 J`, `slope_dir = 0.0`, `seat_gap = 9.0e-16 m`, `spring_err = 1.1e-15 m`) |

### Qualification Notes & Caveats

- **`phaseResidual` units:** `phaseResidual[k] = |(cos(wrap[k]), sin(wrap[k])) - (cos_wrap[k], sin_wrap[k])|` is a **dimensionless** Euclidean chord defect on the unit circle (not radians).
- **Snapshot vs. transient checks:** `Q03–Q10` validate full trajectory completion and check analytical `t = 0` accelerations/tensions/reactions; `Q02`, `Q11`, `Q12`, `Q13`, `Q14` (2 s & 100 s), `Q15`, `Q22`, `Q24`, and `Q25` (exempted) check full time-domain trajectories.
- **Independent geometric length check (`Q14`):** The 100 s `TwoPulleyOblique` drift check reconstructs geometric rope length directly from exported `(y1, y2)` via pure Python polar-circle `atan2`/`acos` formulas (`two_pulley_oblique_polar_length`) without reading any `PlanarRope` internal variables, confirming `max |L_polar(t) - L_polar(0)| <= 1.08e-7 m` across all 2,002 samples.
- **Legacy `SollabRope.mo` availability:** On `OpenModelica 1.27.1`, legacy `SollabRope.TwoPulleyOblique` and `SollabRope.SixPulleyOblique` fail to build due to the legacy `atan2`-inside-differentiated-constraint formulation; Q14/Q15 report `legacy_unavailable_on_omc` on `1.27.1` and compare `y1, y2` (Q14) and `y0` (Q15) directly against legacy on `1.28-dev`.
- **`Q21` initialization warning:** `T15a_FixedLengthSeeded` emits OMC's informational `NLSJac3` zero-start warning for auxiliary nonlinear initialization variables while converging to exact analytical values (`max_err < 1e-10`).
- **`Q22` sweep semantics:** `TwoPulleyOblique` uses default `useInitialLength = true`, so overriding `R1` from `0.35` to `0.40` preserves the `t = 0` pose and recomputes `L0` (`6.5795 -> 6.7023 m`). Constant-material-length sweeps use `useInitialLength = false` with explicit `L_fixed` (see `Q21` and `docs/AUTHORING-COOKBOOK.md`).
- **Native 3D scene export (`-d=visxml`, 1.28-dev):** `Sollab.Examples.TwoPulleyOblique` produces **38 shapes** (`55.5 KB`), `Sollab.Examples.SixPulleyOblique` produces **92 shapes** (`134.1 KB`), `Sollab.Examples.InclineFourPulleySpring` produces **77 shapes** (`821 <cref>` bindings, `110.5 KB`, including `BoxView`, `SpringView`, `blockEye`, and `pulley1BracketVis`), and `Sollab.Examples.WedgeMultiPulleySprings` produces **65 shapes** (`674 <cref>` bindings, `92.1 KB`) with zero warnings. Live desktop OMEdit 3D playback requires launching OMEdit in the user's visible desktop session.

## Engineering Findings Caught by Qualification & Review

1. **`wrap[k]` requires `stateSelect = StateSelect.always`:** Without it, OpenModelica's Old Backend Pantelides index reduction can demote `wrap[k]` to a dummy state when all rope nodes share a moving carrier (`T06_TranslatingWedgePulley`). Fixing `wrap[k]` as a continuous state makes both `1.27.1` and `1.28-dev` translate cleanly with zero warnings.
2. **Discrete `wrapExited[k]` latch required for `1.27.1` fail-closed enforcement:** On OpenModelica `1.27.1`, an `assert(false, ...)` placed directly inside a `when` clause can be suppressed during event-search retries (`Found event, previous asserts are ignored.`). Latching `discrete Boolean wrapExited[k] = true` inside `when` and asserting `assert(not wrapExited[k], ...)` outside `when` guarantees deterministic fail-closed aborts on both `1.27.1` and `1.28-dev`.
3. **Explicit same-plane geometric admissibility & narrow exemptions (F1):** `PlanarRope` enforces same-plane pulley disk separation (`d_jk > R_j + R_k - clearanceTol`) and nonincident span-to-pulley clearance (`dist(span_i, C_k) > R_k - clearanceTol`) at initialization and runtime, with explicit opt-out only for distinct axial planes (`pulleyPlane`) and declared endpoint-on-hub attachments (`startMountPulley` / `endMountPulley`).
4. **Fail-closed harness discipline (F2):** Every positive check validates finite values (`math.isfinite`), initial time `t = 0`, monotonic timestamps, distinct-timestamp count, requested time-grid coverage (`expected_dt`, allowing extra event rows), and target horizon (preventing Python `max(0.0, NaN) == 0.0`, truncated-CSV, or duplicate-timestamp padding false passes); every negative check rejects build/translation failures (`build_failed`), strips generic OMC wrapper-name/file-path preambles before matching specific component diagnostic phrases, requires initialization failure (`t = 0`, no `"initialization finished successfully"`) for init refusals, and requires `t_end > 0` for dynamic boundary refusals.
