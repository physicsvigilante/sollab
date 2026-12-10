# Bilateral Capture & Constraint Activation Qualification (`lab/bilateral-capture-v1`)

Self-cleaning 6-suite native OMC 1.28-dev qualification harness (`verify.py`) verifying:
- `Sollab.Mechanics.BilateralLock1D` (1-D translational bilateral capture, hold, and release)
- `Sollab.Mechanics.RotationalLock1D` (1-D rotational bilateral capture, hold, and release)
- `Sollab.Mechanics.FrameLock2D` (geometry-agnostic planar Pin / Rigid-Weld capture, hold, and release)
- `tools/unilateral_impact.py` (`check_active_set_rank` and `bilateral_activation`) cross-checked against `.assessment-refs/mech_sb`

## Suites
1. **Swinging gravity-loaded hinged rod (Pin & Weld):** `tau/10` (`1e-4 -> 1e-5 -> 1e-6`) convergence, independent tolerance refinement (`1e-9` vs `1e-11`), explicit event-timestamp assertions, bilateral tension holding, and matched `[t0, t0 + tau]` pivot-impulse reconciliation across all three pulse widths against `mech_sb` + exact Phase-2 native joints.
2. **Simultaneous multi-body captures & broader constraint activation:** `SardanaII462Q51` (free rod Pin & Weld, stationary + moving/spinning/gravity with lock/slip checks, zero duplicate bodies) vs OMC `operating_point` mobility + `mech_sb`, 2 simultaneous welds on a hinged rod (8 coupled constraints), colliding spinning disks (`CircleCirclePort` + `FrameLock2D`), eccentric two-bar weld (`FixedTranslation` on `frame_b`), `RotationalLock1D` sign/breakaway closure, start-locked payload detachment, double-pendulum knee lock/unlock, line-slide/`Prismatic`/`PlanarRope` clamping, and unilateral floor lift-off (`FrameLock2D` + `UnilateralStop1D`).
3. **Astra Gate 1 & review regressions (fail-closed guards, build-separated):** `lockStart` nonzero speed / initial overload refusals, `engage(0)=true` init refusal, `Pin` with `maxTorque > 0` refusal, Astra midpoint (`t0 + 0.5*tau`) & exact-exit (`t0 + tau`) coincident external impulse refusals, `maxArrestDisp` & reversing-carrier continuous `maxFrameRotation` refusals, float64 unrepresentable pulse refusal, and held `release = true` engagement suppression.
4. **Astra Gate 2a (closed-loop & rank checks):** assembled 1-DOF crank-slider lock/unlock via both `BilateralLock1D` and `RotationalLock1D` reconciled against OMC `operating_point` mobility, dual-lock rank-1/2 detection, overconstrained 2-row pin on 1-DOF crank tip (`rank 1/2`), Stress S1 redundant double weld (`rank 3/6`), indefinite counterexamples (`[[1,1],[1,0]]`, `[[1e-12,1e-3],[1e-3,1]]`) rejected, and mixed-scale `diag(1,1e-12)` / `diag(1e-2,1e-2,1e8)` accepted full-rank (`cond = 1.0`).
5. **Astra Gate 2b (overlapping elastic rebound):** same-DOF overlap fails closed (singular DAE), distinct-DOF overlap caught by assembly monitor (`mode == 2` and `capturing`), arbitrated engagement yields exact elastic bounce (`v+ = +1.6 m/s`).
6. **Astra Gate 2c (release & breakaway semantics):** `maxForce` breakaway while `engage` (`gap <= 0`) remains continuously `true` (0 same-timestamp reacquisition for both `allowRecapture = false` and `true`), hysteretic re-arm recapture after genuine clearance, pure-couple `maxTorque` breakaway (`Fmag == 0`, `releaseReason == 3`), and simultaneous symmetric dual-latch breakaway.

## Running
```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
& 'C:\Users\samee\Documents\sollab-viewer\assessments\m3-2026-12-02\tool-env\Scripts\python.exe' sollab-review-wt\experiments\bilateral-capture\verify.py
```
Runs strictly inside `tempfile.TemporaryDirectory()` with redirected `TEMP`/`TMP`, leaving `0` generated build/MAT bytes on disk.
