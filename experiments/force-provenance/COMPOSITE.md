# Composite rigid body and connection-set regression

Exploratory experiment on the source-only baseline at 06dda65. Part A passed on OpenModelica 1.27.1 and 1.28.0-dev.2213 with MSL 4.1.0 and PlanarMechanics 1.7.0. The Part B regression used 1.28.0-dev.2213 to match the preserved reports.

## Reproduction

Run from the checkout root with the harness Python. Give each run an output directory under temp. The second command reads the preserved scratch reports for comparison.

```powershell
$python = "../assessments/m3-2026-12-02/tool-env/Scripts/python.exe"
& $python -B experiments/force-provenance/composite.py "$env:TEMP/force-composite-dev"
& $python -B experiments/force-provenance/regression.py "$env:TEMP/force-regression-dev" ../experiments/force-provenance

$env:SOLLAB_OMHOME = (Resolve-Path ../../sim_therm/.tools/OpenModelica).Path
& $python -B experiments/force-provenance/composite.py "$env:TEMP/force-composite-stable"
```

The composite report retains the native sample cuts, the attributed load application points, wrenches, and moments, and the full-history error maxima. Native build products and reports live in the supplied output directories.

## Part A

PlanarMechanics Frame declares world x/y and CCW angle as the connector's non-flow fields. A connection set equates those fields. The cluster traversal crosses only connection-set identity and the internal link of a FixedTranslation or FixedRotation. It discovers A, B and C, with A and C sharing a frame node. Neither revolute is traversed internally. In A's rotating coordinates, B-A stays at (0.43, -0.21) m and C-A at (0, 0) m. Across both runs the componentwise position drift is at most 1.4e-16 m and relative angle drift is zero. D's angle relative to A varies by 3.205 rad and its position relative to A varies in both local coordinates.

The oracle rotates parameter offsets using the native pivot and hinge angles. It computes the pivot inertia using the parallel-axis theorem. For the two angular accelerations it substitutes D's translational balance into the cluster moment about the pivot and D's moment about its COM, solving the resulting two-by-two system. Its hinge force comes from that prediction, as does the cluster acceleration and the pivot reaction from the cluster translational equation. The oracle reads no native accelerations, positions, cuts, or attribution results. The attributed acceleration uses the reported boundary moments and inertia. Native angular acceleration is pivot.z, defined by the Revolute as der(w). The native force comparisons use the cluster-side cuts and the attribution reads their opposite external-side cuts.

The table gives the 0.50 s values. Oracle, native, and attributed values agree to the displayed precision. Errors are maximum absolute differences divided by the maximum absolute oracle channel across all 202 samples per runtime. Each sample also passes rtol=1e-9, atol=1e-10.

| Runtime | Quantity | Oracle | Native | Attributed | Native / attributed relative errors |
|---|---|---:|---:|---:|---:|
| 1.27.1 | Angular acceleration (rad/s^2) | 3.226100 | 3.226100 | 3.226100 | 5.23e-16 / 5.23e-16 |
| 1.27.1 | Pivot force (N) | (-3.217683, 39.817694) | (-3.217683, 39.817694) | (-3.217683, 39.817694) | 2.58e-16 / 2.58e-16 |
| 1.27.1 | Hinge force on cluster (N) | (3.318657, -6.548547) | (3.318657, -6.548547) | (3.318657, -6.548547) | 2.42e-16 / 2.42e-16 |
| 1.28-dev | Angular acceleration (rad/s^2) | 3.226100 | 3.226100 | 3.226100 | 5.23e-16 / 5.23e-16 |
| 1.28-dev | Pivot force (N) | (-3.217683, 39.817694) | (-3.217683, 39.817694) | (-3.217683, 39.817694) | 2.58e-16 / 2.58e-16 |
| 1.28-dev | Hinge force on cluster (N) | (3.318657, -6.548547) | (3.318657, -6.548547) | (3.318657, -6.548547) | 3.63e-16 / 3.63e-16 |

The cluster has a mass of 2.45 kg and has pivot inertia 1.01688 kg m^2. Its COM relative to the pivot is (0.081746, -0.545156) m in world coordinates at 0.50 s. The attributed COM and inertia agree with the parameter-based predictions to peak relative errors of 4.03e-16 and 6.55e-16. The applied force is (3.1, -1.2) N with lever (-0.312316, -0.480581) m and moment 1.864582 N m. Vertical gravity contributions at the member COMs are -11.772, -7.848, and -4.4145 N. The hinge applies the equal and opposite force on D's side through its own rigid link, at a common pivot with zero hinge couple.

The source split into A and C is refused. Each native body cut is still available. At the shared flange the split of spring and damper ownership is also refused, while their combined force on the two masses is -0.970779 N at 0.50 s. Across 202 samples per runtime the boundary sum matches the native combined cut to 1.57e-16 relative error.

## Part B

All fields of the preserved SpringMass, CartPendulum, SpringCartPendulum, MovingWedgeGF, HeldOut, TwoPulleyOblique, ThreeMovablePulley and TwoPulleyRenamed reports matched exactly. The regression re-ran native SharedNode and reproduced its refusal. The two-receiver rope test still refuses. The inertial-sheave stop is exercised using a synthetic SplitSheave-style input with two continuous ropes and a shaft. The existing ideal-rope pass requires one continuous rope and refuses that input before reading or assigning tension channels.

- Reused native_toolchain locations and environment, and its signed MAT loader for the composite. Reused export_energy_instance in the simulation session for the instance plus equation inventory. The older attribution arithmetic and sample reports stay in the existing planar and rope audit functions.
- Reused _assembly_elements and _assembly_connections for active inherited elements and authored pairs, and _expand_array_names and _eval_omc_subscript for indexed names. _loop_ranges_for_ports consumes _assembly_connect_equations and supplies candidate integer loop environments.
- New experiment code resolves both endpoints in a common environment, retains their port subscripts, and unions the pairs. A separate rigid traversal connects only explicitly rigid links across the resulting frame nodes. New code also supplies composite boundaries, the analytic oracle, and the report comparison. _connected_ports was inspected directly. It accumulates a flat set of (component, port) values, drops pairing, skips references whose length differs from two parts, and uses only the port name from the final part. It cannot serve as the connection-set source.

The pass is bounded to the tested typed assemblies and their connector conventions. It refuses unresolved conditions and ambiguous symbolic loop environments. The fixtures exercise indexed rope ports, while general expanded Modelica connection syntax and custom compliant or driven components are outside this experiment. The oracle checks dynamics given native states. Trajectory integration accuracy, arbitrary rigid mechanisms, and physical inertial-sheave attribution remain open.
