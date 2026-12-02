# Native impact trials

An impact between two equal carts still exchanges their velocities when the target is attached to a third cart by a finite spring. The spring force acts after the collision. An ideal rolling constraint *during* a strike does change the collision impulse. The active constraints at impact determine which reset is valid.

| Problem class | First choice | Author effort in these trials | Accuracy and limit |
|---|---|---|---|
| Isolated free-body strike, including a finite spring load | A, native event reset | One approach guard and two scalar velocity resets | Momentum and energy checks passed. Peak spring compression was 0.410624 m. Recompute the map if an impulsive constraint is added. |
| Strike on a constrained mechanism | B, native unilateral compliance, for finite contact. C, native phases with a projected impulse, for a rigid boundary. | B needed a contact displacement port and a damping calibration. C needed one unit-force solve per active constraint set, a scalar restitution solve, and consistent restart velocities. | For the ideal rolling wheel B and C agreed within 2e-6 on outgoing velocities. Fixed geometry, one contact direction and a known active set. |
| Specified eccentric impulse or friction/spin transfer | A when the supplied impulse fixes the jump. Use an explicit admissible friction branch for a forward rough impact. | Three velocity resets plus a slip-to-roll event in the wheel trial. | The prescribed strike stopped the center and left 3.47826 rad/s spin. Relative slip selected leftward friction. A locked ground contact gave a different result. |
| Repeated floor impacts | A with an explicit rest cutoff and tail bound for a rigid floor. B for a compliant floor under load. | A needed a rearming guard, a restitution reset and a rest mode. C needed 12 native flights for the same prefix. | At the cutoff the remaining ideal flight time was 11.17 ms. B settled at the static indentation; its early bounces converged toward the rigid law with increasing stiffness. |

The standard energy inventory has no handler for MSL `ElastoGap`. These trials integrate its loss power, include its stored compression energy, and check the mechanical balances from the native output. Model parameters and outputs use SI units. The wheel uses a local eccentric port with a fixed moment arm.

## Reproduce

From the worktree root on the pinned Windows native toolchain, using Python with NumPy, pandas and SciPy, run the following commands with a dedicated output directory.

```powershell
python experiments/impacts/native.py C:/TEMP/sollab-impact-build
python experiments/impacts/verify.py C:/TEMP/sollab-impact-build
```

The first command compiles the experiment models with OpenModelica and MSL 4.1.0. The second runs the native executables, writes CSVs and solver logs there, and checks event balances, phase restarts, stiffness sweeps and damping calibration. The shared code is local to the trials. The measured case-specific work is choosing a contact law, specifying the active constraints, and mapping restart states.
