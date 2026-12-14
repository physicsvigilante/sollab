# C4 | One liquid inventory, multiple bodies

Use [sharedLevel](../../Sollab/Fluids/sharedLevel.mo) for known bottom clearances and [SharedBuoyancy1D](../../Sollab/Fluids/SharedBuoyancy1D.mo) for a mechanical assembly. Keep the B3 functions for a single prism. For instance, two 1 kg guided blocks in [Motion](../../Sollab/Examples/SharedTank.mo) need one shared component and one connection per block. No individual tank equations or manual interaction forces.

```modelica
Sollab.Fluids.SharedBuoyancy1D bath(
  A=.05, B={.01,.01}, H={.2,.2}, rim=.45, g=9.81, V=.01);
// In the equation section, connect each mass at its base datum.
for i in 1:2 loop
  connect(bath.flange[i],body[i].flange_a);
end for;
```

## Contract

SI units. Use non-overlapping, upright, constant-section prisms with sum(B) < A and liquid access under the bases. Geometry and placement are the caller's responsibility. Positive flange position is upward clearance from the floor. Use MSL Mass with L=0 or a suitable offset. Supply gravity, loads, supports and initial conditions separately. A compliant stop must have clearance above the floor for its travel. No negative z, sealed base or overflow. The function has no rim input. The wrapper refuses h >= rim. Assertions detect invalid states and do not locate collision times.

A h = V + sum(B[i] d[i]), with d[i] = clip(h-z[i],0,H[i]). Each horizontal interval has a strictly positive uncovered area. The function advances through at most 2n section edges, treating ties together. No nonlinear root iteration. Poorly conditioned near full coverage. The wrapper applies positive upward lift once. Its potential is the liquid's gravitational energy relative to the floor. Its time derivative is rho g h der(V) minus the total buoyancy power delivered to the bodies. With large static energies check changes using an equilibrium reference. External filling here has no jet momentum or thermal ledger.

This is the textbook **hydrostatic approximation**. Motion of the bodies can be dynamic, but the liquid redistributes instantly. It omits added mass, slosh, drag, entry impact and squeeze losses. The function alone may leave no solver event. The wrapper exposes wet, covered and belowRim transitions. Refine before measuring transitions. C3 found that a 0.667 kg vertical-column estimate missed nearly half the 1.16 kg potential-flow added mass for one specified section. At 40% blockage the example gives 12.79 rad/s for symmetric heave versus about 8.69 in the C3 rectangular potential-flow calculation. That reference splits antisymmetric motion into modes near 5.78 and 8.50 rad/s. The cancellation below belongs only to this idealization. Do not infer actual tank periods from this model.

## Interactive checks

* In Sollab.Examples.SharedTank.Load, compare internal=0 and 1 for 10 s. Plot h and z[2], then support[1]. An external dose raises the second body until the first grounds. Transferring tank water cancels the level rise while both float. After grounding the level falls. D is the required draft under positive load. Solving with z=0 and effective heights min(D,H) caps each displacement at that supportable by the load. The example shows the lowest clearance at neutral buoyancy. Check reaction and clearance together. For the equal footprint C1 control set second=.01 and dose=2. Expect a 5.556 mm rise and 14.17 N final first support.
* In Motion compare k=0 and 32.7 N/m at damping=0, extra=0. In partial immersion the shared off-diagonal stiffness is rho g B^2/(A-2B). The spring contributes -k, so cancellation keeps the other float still. Try k=60, damping=1, or extra=.001 m3. Plot body[2].s, tank.h and balance. The schematic boxes and waterline are passive. Coupling is vertical and is omitted from the drawing.

## Qualification

The geometry and transfer controls build on sim_fl b07f4768eb56194b086c213ea1940ff851c485d0 and C1-C3. Tests use the native library alone. Compare B3 single-body drafts, C1 loading and C2 clipped transitions and unequal modes. The verifier independently bisects volume, integrates Newton's equations and checks all-row forces, energy and event-sided histories using W4. Use Python with NumPy and SciPy and the thermal-a native toolchain. From here, build in a fresh directory with the commands below. Keep the recorded evidence unchanged on replay.


```
python -B buildrig.py fresh Load Motion Solo Transfer Guard Audit
python -B cases.py fresh standard 1e-10
python -B cases.py fresh fine 1e-11
python -B verify.py fresh
```

OpenModelica 1.28.0-dev.2213, Modelica 4.1.0, PlanarMechanics 1.7.0, Python 3.10, NumPy 1.26.2, SciPy 1.11.4. Use the pinned Windows checkout for byte and exact metric replay. Native outputs are retained in the local milestone, outside Git. The original 1e-9 exploratory cross run missed the 2 microjoule energy threshold (2.50 microjoules). Use the two qualified batches. The reported energy check is absolute, not relative to the small oscillation energy. Zero overrides can issue OpenModelica parameter advisories.

Both qualified batches exercise 39 accepted histories (18 independent rational geometry probes) and ten refusals, including a dynamic rim violation. Independent geometry probes include near-total coverage and coincident edges. See evidence.json. Time and tolerance refinement are combined for moving cases. The external free-surface check from C3 is scope evidence only.
