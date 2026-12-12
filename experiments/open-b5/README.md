# B5 | Open phase-change calorimetry

Use [OpenPhaseChangeStore](../../Sollab/Thermo/OpenPhaseChangeStore.mo) for a well-mixed, constant-pressure inventory of one substance with solid and liquid phases. Use PhaseChangeBody when no mass crosses the boundary. Use separate temperatures and an explicit interface when warm water can coexist with ice. A native OpenTank is suitable for that liquid inventory.

## Inputs and limits

Set M0 in kg and H0 in J. Supply L in J/kg, both heat capacities in J/(kg K) and temperatures in K. Choose validity limits for the material and pressure, with T_min < T_m < T_max. Stay strictly above the positive mass cutoff m_min, which defaults to 1e-8 kg. The store stops on domain violations. The caller owns phase availability, outlet composition and cessation of each stream.

Pure solid at T_m has zero specific enthalpy. On this reference use c_s (T-T_m) for solid, L f_liq for an equilibrium mixture and L + c_l (T-T_m) for liquid. To initialize multiply by M0. A plateau temperature by itself does not fix H0. Use the same reference for every stream, including any fully condensed steam feed. Add the corresponding fusion offset when converting a steam table referenced to liquid at T_m.

Bind net to the sum of signed mass rates in kg/s, positive inward. Bind advected to the sum of each signed rate times its own specific enthalpy, in W. Connect MSL heat transfer to port, positive into the store. For equal inlet and outlet rates q, net is zero but advected is q times the difference of specific enthalpies. Do not add stream energy a second time through port. With a directly attached MSL HeatCapacitor, leave its initial temperature free and initialize the store. See [Copper](Copper.mo).

M and H integrate these balances. Temperature stays at T_m from H=0 through H=M L. Liquid mass is H/L on the plateau. Outside the plateau the remaining energy heats liquid or cools solid. The model excludes vapor storage, changing pressure, hysteresis, non-equilibrium phase exchange, kinetic and potential energy. It cannot infer a boiling temperature, source quality or phase-selective drainage.

## Try Wash

Load [Sollab.Examples.Wash](../../Sollab/Examples/Wash.mo). Start at G=5 W/K and pin before changing to 50 W/K. Compare ice[1], ice[2], ice[3] and carry in kg. Inspect dT separately as temperature above melting. Equal-height stacks denote equal total masses. The heights are scaled by 2 scene units per kg. Blue shows liquid and gray shows ice. The orange strip counts exported solid. These are inventories, so positions do not indicate a waterline or buoyancy.

Each starts with 100 g ice and 100 g water. Warm feed and withdrawal are both 2 g/s with a 40 K inlet excess. Left retains all solid and equilibrates immediately. Middle withdraws a representative slurry. Right retains the solid and uses MSL OpenTank, Convection and a melting interface with fixed conductance until exhaustion. The left ice melts by 99.69 s. In the middle, ice disappears by 69.16 s because 30.63 g leaves unmelted. At 150 s with G=5 W/K, the right vessel retains 58.73 g ice alongside water 22.50 K above melting. At 50 W/K the last ice melts near 130.03 s.

[Freeze](Freeze.mo) is an idealized textbook control using 540 cal/g for vaporization and 80 cal/g for fusion. The vapor rate and imposed heat input both stop at liquid exhaustion. This example does not model a vacuum pump or subsequent warming.

## Reproduce

Use the pinned Windows toolchain, NumPy and SciPy. Run in this directory with a fresh build label. The harness checks source digests, override application, finite trajectories and ordered double-precision rows including event pairs.

    python -B build_b5.py repeat
    python -B cases.py repeat tight 1e-12
    python -B cases.py repeat finer 1e-13

The optional live check replaces the private viewer scene. Use a dedicated server on port 18970 pointing at this checkout with one browser and the sibling viewer-b5 candidate. Run python -B live.py repeat after the tight cases. It checks two conductances against native MAT channels at four times and captures stopped frames.

## Qualification

[Evidence](evidence.json) records source hashes, compiler and results with MSL 4.1.0 and PlanarMechanics 1.7.0. At each tolerance 28 positive cases retained 57,967 rows and 12 invalid inputs or trajectories produced the expected diagnostics. Repeating each suite with the same binaries reproduced the metrics byte for byte. The viewer matched all 56 requested values in two runs. The eight captured frames sample the animation at rest.

The independent [Audit](Audit.mo) harness and [piecewise analytical reference](audit.py) exercise both moving boundaries, cooling and heating reversals, conductance, non-water parameters and scaling. In the hot pour the final temperature was 296.6421 K. Holding the latent threshold fixed at its initial value would predict complete melting 13.946 s early. The largest crossing discrepancy was below 3.1e-11 s. The independent flux integral and store energy agreed within 2.1e-9 J. Trapezoids on sampled power alone missed up to 0.286 J. Across the five Wash runs the largest finite-interface energy residual fell from 2.10e-5 J to below 7e-7 J on tightening tolerance.

Some Audit inputs are manufactured boundary signals. In particular, continuing to remove a fixed enthalpy per kg across freeze-out tests the balance equations only. A physical liquid outlet must stop when liquid is exhausted. Freeze exercises this separate responsibility. The library uses solid and liquid as the material-independent inventory names. Wash exposes ice for its water-specific comparison.
