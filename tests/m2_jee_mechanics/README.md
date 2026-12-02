# Milestone 2 Phase 2A Qualification — Broader JEE Mechanics

Focused dual-runtime qualification suite for the three Phase 2A archetypes in [`Sollab.Examples`](../../Sollab/Examples/package.order) (`CylinderOnMovingPlank`, `FallingRodBaseComparison`, `ElasticImpactSlipToRoll`) and [`Sollab.Visualizers.DiskView`](../../Sollab/Visualizers/DiskView.mo).

## Run Commands

```powershell
# Fail-closed predicate self-test (no OpenModelica required)
python tests/m2_jee_mechanics/qualify_m2.py --self-test

# Primary development & desktop runtime (OpenModelica 1.28-dev)
python tests/m2_jee_mechanics/qualify_m2.py `
  --omc <path-to-1.28-dev-omc.exe> `
  --appdata <path-to-isolated-profile-AppData-Roaming> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>

# Acceptance cross-check runtime (OpenModelica 1.27.1)
python tests/m2_jee_mechanics/qualify_m2.py `
  --omc <path-to-1.27.1-omc.exe> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>
```

## Verified Dual-Runtime Results (2026-12-02, Phase 2A Acceptance Patch)

- **Predicate self-test (`--self-test`):** **12/12 PASSED** (rejects single-row `NaN` time, duplicate-row `animate` padding, truncated/penetrating/no-impact histories, corrupted `N_slide`, reversed `frictionForce` sign, broken spin conservation across impact, missing/shifted/corrupted/spiked animation interiors, interior gaps on warm trajectory sweeps, and sentinel/out-of-range/premature impact or rolling timestamps; accepts legitimate event-side duplicate timestamps).
- **Qualification suite:** **7/7 PASSED** on **both** `OpenModelica v1.27.1 (64-bit)` and `v1.28.0-dev.2213+gc3316fef06.cmake` using `Modelica 4.1.0` and `PlanarMechanics 1.7.0` (`8cfd9191`), with **0 warnings** across all checks. All three hardened F3 harness predicates (`check_anim_invariance`, warm-run `max_dt` checks on `M2-02`, and `check_impact_and_roll_timestamps` on `M2-06`/`M2-07`) were additionally verified directly against the retained `4506c34` native `.mat` outputs from both runtimes with zero model changes.
- **Native 3D scene export (`-d=visxml`, `1.28-dev`):**
  - `Sollab.Examples.CylinderOnMovingPlank`: **5 shapes**, **52 `<cref>` bindings** (`6.5 KB`)
  - `Sollab.Examples.FallingRodBaseComparison`: **8 shapes**, **83 `<cref>` bindings** (`10.8 KB`)
  - `Sollab.Examples.ElasticImpactSlipToRoll`: **7 shapes**, **74 `<cref>` bindings** (`9.1 KB`)

| ID | Archetype / Check | `1.27.1` (Stable) | `1.28.0-dev.2213` (Desktop) |
|---|---|---|---|
| **M2-01** | `CylinderOnMovingPlank` (`M01`/`M04`) slip-to-roll, signed `frictionForce` (F2), edge exit & `DiskView` | PASS (`t_exit = 2.74220 s`, `traj = 1.6e-13`, `f_sign = 0.0` (`-3.924 N`), `heat = 2.2500 J`, `dP = 8.9e-16`, `dE = 7.3e-13`, `anim = 0.0`, `seat = 0.0`) | PASS (`t_exit = 2.74220 s`, `traj = 2.2e-13`, `f_sign = 0.0` (`-3.924 N`), `heat = 2.2500 J`, `dP = 1.8e-15`, `dE = 4.0e-9`, `anim = 0.0`, `seat = 0.0`) |
| **M2-02** | `CylinderOnMovingPlank` warm `-override` (`M01` `+f`, `M04` `V=10/L=40`, sphere `k=0.4`, F4 tiny `R=0.02`) | PASS (`10/10` changeable, `sha_same=True`, `M01 = 1.2e-12` (`+3.924 N`), `M04 = 8.6e-12`, `sph = 4.2e-13`, `tinyR_corner = 0.01945 m`) | PASS (`10/10` changeable, `sha_same=True`, `M01 = 5.0e-9` (`+3.924 N`), `M04 = 5.6e-9`, `sph = 3.6e-9`, `tinyR_corner = 0.01945 m`) |
| **M2-03** | `CylinderOnMovingPlank` fail-closed `stopAtEdge=false` & invalid `startOffset` refusals | PASS (`edge_assert=True`, `bad_startOffset=True`) | PASS (`edge_assert=True`, `bad_startOffset=True`) |
| **M2-04** | `FallingRodBaseComparison` (`M08`) exact reactions (incl. `N_slide` F6), vertical COM & `H_piv` reversal | PASS (`t_hit = 0.5904 s`, `th_sl = 89.9°` vs `th_piv = 57.3°`, `H_rev = True`, `H = 1.0e-9`, `N_piv = 2.2e-9`, `N_sl = 1.0e-8`, `xCOM = 2.0e-9`, `anim = 0.0`) | PASS (`t_hit = 0.5904 s`, `th_sl = 89.9°` vs `th_piv = 57.3°`, `H_rev = True`, `H = 8.3e-9`, `N_piv = 5.6e-9`, `N_sl = 5.2e-8`, `xCOM = 1.4e-8`, `anim = 0.0`) |
| **M2-05** | `FallingRodBaseComparison` warm `-override` (`theta0=0.55, L=2.6, m=3.5`, full traj + `N_slide`) & refusals | PASS (`5/5` changeable, `sha_same=True`, `t_hit = 0.6102 s`, `sw_H = 4.3e-9`, `sw_Nsl = 2.6e-8`, `bad_th0=True`, `floor_assert=True`) | PASS (`5/5` changeable, `sha_same=True`, `t_hit = 0.6102 s`, `sw_H = 1.6e-8`, `sw_Nsl = 4.4e-8`, `bad_th0=True`, `floor_assert=True`) |
| **M2-06** | `ElasticImpactSlipToRoll` (`M07`) direct event-side impulse invariants (F3) & synchronized slip-to-roll | PASS (`t_imp = 0.40000 s`, `ev(p=0, rest=0, spin=0)`, `t_roll = 0.90968 s`, `v = (1, 2)`, `heat = (3, 3) J`, `dL = 9.0e-14`, `anim = 0.0`) | PASS (`t_imp = 0.40000 s`, `ev(p=0, rest=0, spin=0)`, `t_roll = 0.90968 s`, `v = (1, 2)`, `heat = (3, 3) J`, `dL = 9.5e-14`, `anim = 0.0`) |
| **M2-07** | `ElasticImpactSlipToRoll` 6 validated warm sweeps (`e=0.5`, sphere, sliding, unequal, simul, F5 zero-slip) & F1 refusals (`e=0`, `e=0.1`) | PASS (`11/11` changeable, `sha_same=True`, `F1(e=0,e=0.1)=True`, `bad_gap=True`, max err `1.0e-12`) | PASS (`11/11` changeable, `sha_same=True`, `F1(e=0,e=0.1)=True`, `bad_gap=True`, max err `1.2e-8`) |

## Key Engineering Findings & Acceptance Patch Closures

1. **No-slip is never imposed during slip:** Both `CylinderOnMovingPlank` and `ElasticImpactSlipToRoll` use `IdealGearR2T(ratio = +1/R, useSupportT = true)` purely as a kinematic/power map (`v_contact = v + R*omega_CCW`, `tau = R*f`), leaving slip vs. pure rolling governed by Coulomb friction.
2. **Signed public friction force (F2):** `CylinderOnMovingPlank.frictionForce` now exports `-contact.f` (force acting *on* the cylinder, verified against `m_cyl * cylinder.a` in both slip directions).
3. **Single isolated separating impact domain (F1, F5):** `ElasticImpactSlipToRoll` enforces `e in (0, 1]` at initialization, latches `nonSeparatingImpact` if outgoing separation `<= 1e-9`, asserts persistent outside-`when` `impactCount <= 1` and `gap >= -1e-5` (refusing both `e=0` sustained contact and `e=0.1` secondary recontact/Zeno accumulation), and records `t_rollA`/`t_rollB = time` immediately if a disk exits impact at zero slip.
4. **Fail-closed trajectory, animation-invariance & event-timestamp verification (F3, F6):** Every nominal and warm run validates distinct-timestamp grid coverage (including explicit `max_dt` on all `M2-02` warm sweeps) and completion horizon; `check_anim_invariance` enforces interior time coverage (`max_dt`), compares both pre- and post-event rows per timestamp, and rejects unmatched interior spikes against peer brackets; `check_impact_event_pair` and `check_impact_and_roll_timestamps` validate impulse invariants and ensure `t_impact`, `t_rollA`, and `t_rollB` are finite, in-interval, matched to detected event latch rows, and consistent with zero slip after latch; `M2-04`/`M2-05` verify the exact analytical `N_slide(theta)` formula.
5. **Spoke rim containment (F4):** `DiskView` caps spoke width at `0.50 * radius`, keeping the spoke far corner (`0.973 * R`) strictly inside the outer rim down to the minimum permitted radius (`R = 0.02 m`).
