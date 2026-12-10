# Bilateral Capture & Constraint Activation Qualification (`lab/bilateral-capture-v1`)

Self-cleaning 6-suite native OMC 1.28-dev qualification harness (`verify.py`) verifying:
- `Sollab.Mechanics.BilateralLock1D` (1-D translational bilateral capture, hold, and release)
- `Sollab.Mechanics.RotationalLock1D` (1-D rotational bilateral capture, hold, and release)
- `Sollab.Mechanics.FrameLock2D` (geometry-agnostic planar Pin / Rigid-Weld capture, hold, and release)
- `tools/unilateral_impact.py` (`check_active_set_rank` and `bilateral_activation`) cross-checked against `.assessment-refs/mech_sb`

## Suites
1. **Swinging gravity-loaded hinged rod (Pin & Weld):** `tau/10` (`1e-4 -> 1e-5 -> 1e-6`) convergence, independent tolerance refinement (`1e-9` vs `1e-11`), bilateral tension holding, and matched `[t0, t0 + tau]` pivot-impulse reconciliation against `mech_sb` + exact Phase-2 native joints.
2. **Simultaneous multi-body captures & broader constraint activation:** `SardanaII462Q51` (free rod Pin & Weld, stationary + moving/spinning/gravity, zero duplicate bodies), 2 simultaneous welds on a hinged rod (8 coupled constraints), colliding spinning disks (`CircleCirclePort` + `FrameLock2D`), start-locked payload detachment, double-pendulum knee lock/unlock (`RotationalLock1D`), line-slide & `Prismatic` lock (`BilateralLock1D`), and bilateral capture lifting a block off a unilateral floor (`FrameLock2D` + `UnilateralStop1D`).
3. **Astra Gate 1 (fail-closed guards, build-separated):** `lockStart` nonzero initial speed refusal, `Pin` with `maxTorque > 0` refusal, Astra's `+0.5 J` coincident external impulse counterexample refused by `vExitTol`, `maxArrestDisp` sweep refusal, and float64 unrepresentable pulse interval refusal (`time + tau == time`).
4. **Astra Gate 2a (closed-loop & rank checks):** regular 1-DOF crank-slider lock/unlock via `BilateralLock1D`, overconstrained 2-row pin on 1-DOF crank tip (`rank 1/2`), and Stress S1 redundant double weld (`rank 3/6`) caught fail-closed by `check_active_set_rank` / `bilateral_activation`.
5. **Astra Gate 2b (overlapping elastic rebound):** unarbitrated overlap with `UnilateralStop1D(e = 0.8)` refused by overlap monitor (`mode == 2` and `capturing`); arbitrated engagement yields clean elastic bounce.
6. **Astra Gate 2c (release & breakaway semantics):** `maxForce` breakaway while `engage` (`gap <= 0`) remains continuously `true` (0 same-timestamp reacquisition for both `allowRecapture = false` and `true`), hysteretic re-arm recapture after genuine clearance, pure-couple `maxTorque` breakaway (`Fmag == 0`, `releaseReason == 3`), and simultaneous symmetric dual-latch breakaway.

## Running
```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
& 'C:\Users\samee\Documents\sollab-viewer\assessments\m3-2026-12-02\tool-env\Scripts\python.exe' sollab-review-wt\experiments\bilateral-capture\verify.py
```
Runs strictly inside `tempfile.TemporaryDirectory()` with redirected `TEMP`/`TMP`, leaving `0` generated build/MAT bytes on disk.
