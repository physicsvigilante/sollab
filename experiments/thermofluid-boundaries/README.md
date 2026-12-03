# Thermofluid boundaries

Run `python experiments/thermofluid-boundaries/verify.py` from the repository root with the native harness environment. The verifier builds fresh native executables and reads component parameters and initial samples from their results. Use `SOLLAB_OMHOME` to select OpenModelica 1.27.1 or the default 1.28-dev toolchain.

## Insulated piston

A free piston starts 25 mm into compression at 300 K. The sealed gas expands against atmospheric pressure and then oscillates. The independent oracle integrates piston momentum with the isentropic law $pV^\gamma=\mathrm{constant}$, where $\gamma=1+R/C_v$. The native stroke runs from −25.000 to +10.983 mm, temperature from 274.0506 to 300 K, and pressure from 85.504 to 117.374 kPa. On 1.27.1 and 1.28-dev, respectively, the worst excursion-scaled trajectory errors are 2.09e−8 and 3.62e−9. Ledger residuals relative to peak piston kinetic energy are 2.64e−7 and 8.19e−8.

Native linearization of the gas piston itself (`PistonEquilibrium`, the same assembly started at the pressure-balanced isentropic state) gives one oscillatory pair at 96.592819 rad/s on both runtimes. It matches the isentropic tangent `sqrt(gamma * p_amb * A^2 / (V_eq * m))` to 7.8e−16 relative, with a neutral entropy direction. The symbolic extractor refuses the nonlinear assembly at the cylinder's exported `assertions` section. This trajectory stays inside the volume and temperature limits. The event-free spring–mass control only exercises the extractor on a surrogate with the hand-derived tangent stiffness; it does not test the gas model, which the native linearization does. Its extracted rates reduce exactly to the harmonic oscillator equations. Both runtimes give a stiffness of 15,861.2935 N/m and an angular frequency of 96.592819 rad/s. The worst trajectory error against the cosine solution is 8.45e−7 of the initial displacement, and the worst ledger residual is 1.72e−6 of the initial spring energy.

## Buoyant prism and floor contact

The prism starts from rest at elevation 0.99 m with the floor at elevation 0.54 m. It stays partially immersed on the predicted free-flight trajectory. Volume conservation in the tank gives draft `(surfaceZ0 - z) / (1 - A / A_tank)`, and force balance gives a harmonic oscillator around the equilibrium where the displaced liquid mass equals the prism mass. Solving for a turning point at the floor predicts grazing at a tank area of 0.45351474 m².

| Configuration | Predicted minimum clearance or observed outcome |
|---|---|
| 0.10000000 m² | +160.722 mm |
| 0.44897959 m² (99% of grazing area) | +0.459 mm |
| 0.45804989 m² (101% of grazing area) | Floor guard refuses at 0.476680 s |
| Wide reservoir | Floor guard refuses at 0.409447 s, with incoming velocity −0.882450 m/s |
| Wide reservoir, guard disabled | Free hydrostatic solution penetrates by 45.464 mm |

Both runtimes agree at the displayed precision. Across the three completed hydrostatic runs the largest amplitude-scaled trajectory error is 9.47e−9, and the largest ledger residual relative to the peak oscillatory kinetic energy is 1.91e−8. The guard-disabled trajectory closes the ledger because it obeys the same conservative hydrostatic force law through the floor. The symbolic extractor refuses the prism export at its event-indicator check.

## Candidate gaps

- Floor contact for a buoyant body needs a normal reaction and an impact or compliance law. The current component can detect penetration and stop. This experiment supplies a grazing threshold and incoming state for a future contact benchmark. A follow-up needs a choice of contact law and validation data.
- Symbolic extraction could admit assertions it can prove over a declared operating domain. The nonlinear piston is a candidate for that work.
