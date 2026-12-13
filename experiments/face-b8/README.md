# B8 | One face in a monatomic molecular gas

Only [freeMolecularFace](../../Sollab/Fluids/freeMolecularFace.mo) joins the library. All apparatus, including the Contact adapter and the comparison view, lives here. [Rig.mo](Rig.mo) contains executable examples. [Bridge.mo](Bridge.mo) cross-checks B7.

## Orientation and energy

Choose the normal from the gas into the wall. Supply p in absolute Pa, gas T and wall Tw in K, molar mass in kg/mol, exposed area A in square metres and normal speed u in m/s **positive into gas**. For stationary gas on the left and wall speed v to the right, u = -v. The two force outputs are scalars in the gas-to-wall direction. Multiply them by the appropriate normal before summing over faces.

~~~modelica
(total, extra, heat, production) =
  Sollab.Fluids.freeMolecularFace(p, T, Tw, molarMass, A, u, alpha);
~~~

* For an isolated face use total. At equilibrium it is p A. Vacuum gives zero for all four outputs with valid thermal and velocity inputs.
* For opposing equal static pressures or an existing static pressure force, use extra. Never add total and extra. A native IdealGasCylinder already supplies mechanical pressure work. Supply extra u - heat to that gas through its heat port. With the full pressure force the corresponding gas energy input in the gas frame is total u - heat.
* Heat enters the wall in its rest frame. The gas-to-wall mechanical power in the gas frame is -total u. Production is the entropy rate including remixing in the gas, heat (1/Tw - 1/T) + extra u/T. A specular wall has zero heat even when it does work.

## Domain and independent controls

Fresh equilibrium incidence, normal motion only, planar wall and monatomic gas. Each incident molecule reflects specularly with probability 1-alpha or re-emits diffusely at Tw with probability alpha. No absorption. Require a locally free molecular regime and negligible correlated returns. Do not apply this memoryless law to a collisionless sealed piston. In the earlier B8 doubling experiment at u magnitude 0.1 thermal spreads, maintained incidence predicts 0.850 p0 V0 work despite only 0.500 p0 V0 axial energy being available. Explicit returns give 0.373 p0 V0.

Let b = sqrt(R T / molarMass), z = u/b and Ij the j-th moment over w > 0 of the unit Gaussian centred on z, without renormalizing. Incident mass rate is p A I1 / b. Specular normal impulse doubles the incident normal momentum, and diffuse recoil adds the effusive mean normal speed b sqrt(pi Tw/(2T)). Thus total/(p A) = (2-alpha) I2 + alpha I1 sqrt(pi Tw/(2T)). Tangential incident energy contributes R T per mole and diffuse departure carries 2 R Tw per mole. Combining I3 = z I2 + 2 I1 with these energies gives heat/(p A b) = alpha [z I2/2 - 2 (Tw/T-1) I1].

The tested numerical interval is |z| < 5. Evaluate I2 directly for the receding tail. For extra, use erf to remove the static half moment and rationalize the difference of square roots. At z = 1e-17 with specular reflection and p A = 1e-8 N, total rounds to p A while extra resolves 1.596e-25 N. Tests exercise both signs and reject out-of-range speeds, invalid pressure, temperatures, area, mass and diffuse fractions. These checks cannot infer mean free path or validate an experimental gas distribution.

At rest, Bridge calls molecularFlux for the incident and diffuse streams. Matching molar rates requires outgoing concentration p/(R sqrt(T Tw)). Compare independently reconstructed momentum and kinetic powers in helium, neon, argon and xenon. Across twenty cases, force and heat differences stay below 7e-24 N and 4e-21 W.

## Experiments and limits

Generator composes a native translational mass, heat capacitor, radiation, TranslationalEMF and winding and load resistors. The stationary baths cancel static pressure. Electrical energy delivered to a load is dissipated there. Extracted energy also includes the separate winding. In the 1.8 s zero-emissivity test, about 3.964 ohms delivers 1.614 nJ compared with 1.039 nJ at 1 ohm. The weak-accommodation limit requires no competing cooling. Finite travel with vanishing delivered energy is consistent with the resistive power law proportional to speed squared.

Chambers assumes instantaneous equilibrium remixing in two sealed gas inventories between encounters. This is an idealized boundary condition. No mixing timescale or realistic sealed geometry is inferred. At 30 m equivalent volume per area, one specular right face leaves 5.174 m displacement. With 0.1 accommodation the plate returns to centre by 80 s after reaching 3.309 m, delivering 3.218 nJ. The right gas then shares the final temperature. The model excludes radiation and external resistor entropy from its gas and wall entropy ledger.

Load Rig.View with Rig.mo as an additional file against this checkout. Top has a specular right face, bottom has 0.1 accommodation. Positions use initial chamber length as unit. Gas colours span 300 to 600 K, wall 300 to 1200 K. Energy bars reach full span at 6 nJ. At the 8 s display endpoint the lower plate is still approaching centre. Binary scene checks cover all 2,002 rows at each tolerance and ten shapes. The 80 s equilibrium check uses the native Chambers model separately.

## Reproduce

From this directory in the Sollab viewer workspace with the native toolchain configured, choose a fresh alphanumeric label.

~~~text
python -B buildrig.py fresh
python -B qualify.py fresh
python -B replay.py fresh
python -B replay_audit.py fresh
~~~

Use Python 3.10, NumPy, SciPy, OMC dev 2213, MSL 4.1.0 and PlanarMechanics 1.7.0. Visual packing requires the adjacent live-pilot and shared viewer modules. The two passes use tolerances 1e-10 and 1e-12, tightened to 1e-12 and 1e-13 for weak accommodation. The runner checks effective overrides, native assertion diagnostics and finite double-precision histories. Qualification compares physical quantities with tolerances. Replay additionally requires exact agreement with evidence.json on the original toolchain and checkout bytes. Use the archived qualified folder for offline replay. No executables are needed for that step. Earlier builds one and final predate Bridge. Their matching runs are excluded from the reported totals.

## Qualification record

The primary suites check 230 accepted histories (582,940 rows) and 24 expected refusals across both tolerances. In the tighter pass the maximum generator exergy residual is 2.64e-17 J or less. The finite gas energy and entropy discrepancies are below 1.26e-17 J and 1.71e-19 J/K respectively. The DOP853 reference and quadrature have their own numerical floors. A small native balance residual alone cannot validate the modelling assumptions.

Independent Maxwellian and microscopic entropy quadrature in audit.py exercises 23 cases at each of 1e-11 and 1e-12. Worst relative total force error is below 2.46e-13. At z=2 a 420 K wall advancing into 300 K neon receives 28.58 microwatts. Mechanical dissipation more than compensates for the negative thermal entropy term, giving positive production of 0.4914 microwatts per kelvin. The hotter wall gains heat because incident molecules have extra kinetic energy in its frame.

The initial joint perturbation z = +/-1e-6 and d = (Tw-T)/T = 1e-6 missed the 1e-5 reciprocity threshold at 1.04166e-5. Its thermal derivative estimate includes an even-in-speed contribution proportional to z^2/d. Halving both perturbations reduced this to 5.20833e-6, and at 1e-7 to 1.04104e-6. The threshold is unchanged. The initial scripts and output remain in results/joined/qa, qb and refine. For independent confirmation response.py uses 24 more helium and xenon runs. Varying speed and temperature separately gives slopes of extra/(p A) against d and heat/(p A b) against z equal to alpha/4 = 0.1575 within 1.6e-9. With the thermodynamic force 1/Tw - 1/T the cross terms have opposite sign and cancel from quadratic entropy production.

The 300 accepted runs include 583,080 rows in all. Counts exclude preliminary runs and repeats. Results joined and repeat used the pre-normalization Bridge.mo preserved in results/joined. For replay of those builds use that file and its companion evidence.json in a separate copy. The archive contains the original build logs and numerical records. Modelica sources and audit.py use pinned checkout line endings here so a Windows checkout can reproduce their hashes.
