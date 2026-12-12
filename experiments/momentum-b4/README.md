# B4 | Stationary fittings and moving jet deflection

## Choose the model

Use Modelica.Fluid to establish the hydraulic state. Use [fittingLoad](../../Sollab/Fluids/fittingLoad.mo) to turn two known section states into a load for native mechanics. [Momentum](../../Sollab/Examples/Momentum.mo) contains a fixed elbow and a separate moving-vane experiment.

    (total,moment,inlet,outlet) = Sollab.Fluids.fittingLoad(
      rate,rho,A1,A2,p1,p2,e1,e2,r1,r2);

Use SI units. Supply positive mass flow, common positive density and positive flow areas. Both unit vectors follow the flow, including at entry. Each r points from the chosen reference to a section centre. Express all four vectors in the same axes. Subtract the same uniform exterior pressure from each static pressure. Signed gauge pressures are allowed. Check the actual absolute pressures and single-phase validity separately.

For uniform normal plug flow the thrust at section i is Ti = pi Ai + rate^2/(rho Ai). The inlet contributes T1 e1 and the outlet contributes -T2 e2. Their sum acts on the fitting. The counterclockwise moment sums the two planar cross products of offset with contribution. The restraint needed for balance has the opposite sign. Apply either the resultant plus moment once at the reference or the two contributions at the centres. [Mount](Mount.mo) compares these alternatives on separate supports.

This is a steady horizontal balance. It excludes changing momentum storage, moving fittings, swirl, nonuniform profiles, additional flange loads and in-plane gravity. It neither solves head loss nor enforces energy feasibility. Keep offsets local and check uncertainty near cancellation. At zero or reversed flow the function refuses the state. Static pressure loading is physically possible at zero flow but outside this interface.

## Try the examples

* Load Sollab.Examples.Momentum.Bend. The teal inlet and red outlet bound the blue arc. Gold marks the reference. The 20 mm bore, 80 mm radius bend uses prescribed mass flow and outlet gauge pressure. MSL SimpleGenericOrifice provides the local loss. Supply lossFactor for the chosen geometry (illustrative default 0.3). Turn is signed in radians. Yaw rotates the assembly. Pivot is measured from the inlet in local axes. Compare local total with world root.frame.fx and root.frame.fy. The default 0.8 kg/s at 20 kPa back pressure gives a 972.683 Pa drop, local load (8.625946, -8.320369) N and moment -0.761056 N m. The example limits back pressure to nonnegative values.
* Set pivot to {0.04,0.039} m. With other defaults, increase back from 0 to 60000 Pa. Moment changes sign near 31450.1 Pa even though the drop is unchanged. This crossing depends on lossFactor. The hydraulic loss stays fixed during an angle sweep unless you change that parameter too.
* Load Sollab.Examples.Momentum.Vane. Compare angle = pi/2 and retention = 1 with angle = pi/3 and retention = 0.65. Blue shows the incoming jet and gold the deflection geometry. The teal segment represents instantaneous laboratory exit velocity scaled by 0.06 s. It does not trace a parcel. The finite drawing of the guide imposes no travel stop.
* Inspect U, v, hit, reaction, work, stored, heat, outgoing and residual. The nozzle is an MSL orifice with unit loss coefficient used to establish a constant free-jet speed. A PlanarMechanics cart moves under the intercepted flux rho A (U-v). Retention scales relative exit speed. The growing incoming jet stores energy. At 0.8 s the default 2.56 J supplied divides into 0.522449 J of work, 0.406578 J of additional jet energy and 1.630973 J exiting. Heat denotes relative kinetic energy dissipated at the vane. The balance begins at the nozzle exit.
* The vane represents a translating point interaction with no liquid inventory or pressure feedback. It requires U > v, x > -0.355 m, positive mass and head, absolute turn below pi and retention in (0,1]. At very small heads MSL regularizes the flow. Use the solved U. The teal indicator has a 1 micrometre length floor pointing along +x near zero. Check clearance separately. Finite blades, reimpact and jet flight under variable supply require further physics.

## Why specify a loss coefficient?

Independent review identified a conflict in the stated range of MSL 4.1.0 Fluid.Dissipation.PressureLoss.Bend.dp_curvedOverall. Its documentation requires R/d at most 3 and arc length divided by diameter at least 10. For a circular arc through at most pi radians the latter ratio cannot exceed 3 pi. Reducing the radius alone cannot satisfy both. The earlier CurvedBend research at R/d = 4 also returned 0.765246 kg/s on inverting the 920.542 Pa drop computed at 0.8 kg/s. That study is an extrapolation. B4 uses a prescribed loss to isolate momentum balance. It makes no empirical prediction of the loss coefficient. Neither structural pipe-wall tension nor additional end-cap loads are included.

## Qualification

Run in this directory with the thermal-a toolchain, NumPy and SciPy. Use a fresh build name. Generated outputs stay in ignored results directories.

    python -B build_b4.py repeat
    python -B cases.py repeat tight 1e-11
    python -B cases.py repeat base 1e-9

[Evidence](evidence.json) records 62 successes and 17 expected refusals per tolerance. The suite includes 17 independently authored [audit cases](audit.py) using circular-face quadrature, absolute pressure and exterior traction, origin shifts, rotations, reflection and tangent intersections. The largest absolute audit discrepancy was below 2.5e-14 in SI units. A parallel offset of 100 mm at 24 N per section transmits 2.4 N m with zero resultant. A signed-gauge diffuser crosses zero force. [Reducer](Reducer.mo) compares a bend and abrupt contraction as one fitting and as two loads with cancelling internal thrust. The vane checks include guide reaction, impulse, kinetic energy, relative losses and shifting both stream and initial cart speeds by 0.5 m/s. Maximum energy discrepancy across eight cart trajectories was below 4.5e-8 J at the looser tolerance. The existing B3 suite and independent audit passed 44 and 29 checks respectively.

Optional viewer acceptance requires one dedicated Live Viewer 0.6 browser on port 18970 using this checkout. It replaces the scene. Run python -B live.py repeat after the tight run. All 54 channel samples matched the native MAT values across two loads and two incremental parameter changes. Eight stopped frames were captured, including a rotated right bend. This check covers geometry and sampled state. Playback performance remains unmeasured.
