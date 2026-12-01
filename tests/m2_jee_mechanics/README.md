# Milestone 2 Phase 2A Qualification — Broader JEE Mechanics

Focused dual-runtime qualification suite for the three Phase 2A archetypes in [`Sollab.Examples`](../../Sollab/Examples/package.order) (`CylinderOnMovingPlank`, `FallingRodBaseComparison`, `ElasticImpactSlipToRoll`) and [`Sollab.Visualizers.DiskView`](../../Sollab/Visualizers/DiskView.mo).

## Run Commands

```powershell
# Isolated active desktop runtime (OpenModelica 1.28-dev)
python tests/m2_jee_mechanics/qualify_m2.py `
  --omc <path-to-1.28-dev-omc.exe> `
  --appdata <path-to-isolated-profile-AppData-Roaming> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>

# Stable OpenModelica 1.27.1 runtime
python tests/m2_jee_mechanics/qualify_m2.py `
  --omc <path-to-1.27.1-omc.exe> `
  --planar <path-to-PlanarMechanics/package.mo> `
  --sollab Sollab/package.mo `
  --out <scratch-output-dir>
```

## Verified Dual-Runtime Results (2026-12-02, Phase 2A)

- **Qualification suite:** **7/7 PASSED** on **both** `OpenModelica v1.27.1 (64-bit)` and `v1.28.0-dev.2213+gc3316fef06.cmake` using `Modelica 4.1.0` and `PlanarMechanics 1.7.0` (`8cfd9191`), with **0 warnings** across all checks.
- **Native 3D scene export (`-d=visxml`, `1.28-dev`):**
  - `Sollab.Examples.CylinderOnMovingPlank`: **5 shapes**, **52 `<cref>` bindings** (`6.5 KB`)
  - `Sollab.Examples.FallingRodBaseComparison`: **8 shapes**, **83 `<cref>` bindings** (`10.8 KB`)
  - `Sollab.Examples.ElasticImpactSlipToRoll`: **7 shapes**, **74 `<cref>` bindings** (`9.1 KB`)

| ID | Archetype / Check | `1.27.1` (Stable) | `1.28.0-dev.2213` (Desktop) |
|---|---|---|---|
| **M2-01** | `CylinderOnMovingPlank` (`M01`/`M04`) nominal slip-to-roll, edge exit & `DiskView` seating | PASS (`t_exit = 2.74220 s`, `traj_err = 1.58e-13`, `heat = 2.2500 J`, `dP = 8.9e-16`, `dE = 7.3e-13`, `anim = 0.0`, `seat = 0.0`, `spoke = 0.0`) | PASS (`t_exit = 2.74220 s`, `traj_err = 2.23e-13`, `heat = 2.2500 J`, `dP = 1.8e-15`, `dE = 4.0e-9`, `anim = 0.0`, `seat = 0.0`, `spoke = 0.0`) |
| **M2-02** | `CylinderOnMovingPlank` warm `-override` (`M01` pure-spin, `M04` `V=10/L=40`, sphere `k=0.4`) | PASS (`10/10` changeable, `sha_same=True`, `M01 = 1.69e-13`, `M04 = 1.84e-12`, `sph = 1.11e-13`) | PASS (`10/10` changeable, `sha_same=True`, `M01 = 2.42e-13`, `M04 = 5.60e-9`, `sph = 1.10e-13`) |
| **M2-03** | `CylinderOnMovingPlank` fail-closed `stopAtEdge=false` & invalid `startOffset` refusals | PASS (`edge_assert=True`, `bad_startOffset=True`) | PASS (`edge_assert=True`, `bad_startOffset=True`) |
| **M2-04** | `FallingRodBaseComparison` (`M08`) analytical reactions, vertical COM & `H_piv` reversal | PASS (`t_hit = 0.5904 s`, `th_sl = 89.9°` vs `th_piv = 57.3°`, `H_rev = True`, `H_err = 1.0e-9`, `N_err = 2.2e-9`, `xCOM = 2.0e-9`, `anim = 0.0`) | PASS (`t_hit = 0.5904 s`, `th_sl = 89.9°` vs `th_piv = 57.3°`, `H_rev = True`, `H_err = 8.3e-9`, `N_err = 5.6e-9`, `xCOM = 1.4e-8`, `anim = 0.0`) |
| **M2-05** | `FallingRodBaseComparison` warm `-override` (`theta0=0.55, L=2.6, m=3.5`) & refusals | PASS (`5/5` changeable, `sha_same=True`, `sw_H = 4.3e-9`, `bad_th0=True`, `floor_assert=True`) | PASS (`5/5` changeable, `sha_same=True`, `sw_H = 1.6e-8`, `bad_th0=True`, `floor_assert=True`) |
| **M2-06** | `ElasticImpactSlipToRoll` (`M07`) elastic impact, synchronized slip-to-roll & `DiskView` | PASS (`t_imp = 0.40000 s`, `t_roll = 0.90968 s` A&B, `v = (1, 2)`, `heat = (3, 3) J`, `dE = 3.0e-13`, `dL = 9.0e-14`, `anim = 0.0`) | PASS (`t_imp = 0.40000 s`, `t_roll = 0.90968 s` A&B, `v = (1, 2)`, `heat = (3, 3) J`, `dE = 3.6e-9`, `dL = 9.5e-14`, `anim = 0.0`) |
| **M2-07** | `ElasticImpactSlipToRoll` warm `-override` (inelastic `e=0.5`, sphere `k=0.4`, sliding striker) & refusal | PASS (`11/11` changeable, `sha_same=True`, `inel = 7.7e-14`, `sph = 4.2e-13`, `slip = 1.0e-12`, `bad_gap=True`) | PASS (`11/11` changeable, `sha_same=True`, `inel = 3.6e-9`, `sph = 3.4e-9`, `slip = 6.4e-9`, `bad_gap=True`) |

## Key Engineering Findings (Phase 2A)

1. **No-slip is never imposed during slip:** Both `CylinderOnMovingPlank` and `ElasticImpactSlipToRoll` use `IdealGearR2T(ratio = +1/R, useSupportT = true)` purely as a kinematic/power map (`v_contact = v + R*omega_CCW`, `tau = R*f`), leaving slip vs. pure rolling strictly governed by Coulomb friction.
2. **MSL `PartialFriction` (`SupportFriction`) + `reinit()` limitation:** Inspecting MSL 4.1.0 `PartialFriction.mo` confirmed that `locked` remains `true` if `reinit()` instantaneously jumps `v_relfric` out of `Stuck` mode without an external drive exceeding `f0_max`. `ElasticImpactSlipToRoll` handles this cleanly with an explicit 3-mode `slipDir in {-1, 0, +1}` updated in `when ... elsewhen`, and computes post-impact velocity candidates as continuous algebraic expressions outside `when` so sequential `reinit()` calls never observe mutated state.
3. **Demand-driven `DiskView`:** Two of three Phase 2A archetypes (`M01/M04` and `M07`) needed exact-radius rolling cylinders with visible spin spokes (Qt Quick 3D ignores cylinder `extra` spin stripes, while `SheaveView` shrinks discs for rope chord sagitta). `Sollab.Visualizers.DiskView` meets this recurring need cleanly with zero mechanical load.
