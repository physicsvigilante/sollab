# B9 sealed wet-steam cylinder

Live Viewer 0.6 accepted a cold load and a pinned change from heating to cooling. The test compared eight channels at nine times for each run with the qualified native trajectories. Maximum differences were below 0.00024 Pa and 1.2e-10 m. A negative conductance was refused without replacing the active run. Playback resumed after a valid change.

## Authoring

Use Sollab.Thermo.WetSteamCylinder for a fixed inventory of pure water in instantaneous liquid-vapour equilibrium. Supply V0, area A, T0, initial vapour mass fraction x0 and strictly positive constant absolute exterior pressure in SI. Start a translational mass at zero displacement with a chosen initial velocity. Add spring, damper or other loads externally. A fixed flange is also tested. Use a thermal conductor to a finite bath or prescribe heat flow into port. Leave disconnected for insulation.

Stay within 350 to 622 K and strictly between 0.001 and 0.999 vapour mass fraction. Temperature has a 1e-8 K inversion allowance. Assertions reject invalid starts and excursions, without continuing into another phase. Stop before either limit. The property clamps protect nonlinear trial evaluations only. Qualification excludes a massless pressure constraint, direct imposed temperature, finite-rate boiling, superheat, fluid ports, piston friction inside the component and passage across the IF97 saturation branch change near 623.15 K.

V = V0 + A s. At each pressure the MSL StandardWater forward saturation endpoints give x from V/M and U = M[(1-x)hf + x hg] - p V. The initial mixture sets M. Internal energy is the selected water state. Heat and absolute piston work give dU/dt = Q - p A v. Force on the load is A(p - exterior). Count exterior work separately when checking combined energy. This avoids differentiating an inverse pressure-enthalpy density correlation for piston work. The heat-transfer entropy check excludes damper heat. Independent direct saturation entropy checks found a small IF97 consistency difference (up to 2.78e-4 J/K for the half-quality example). Agreement between IF97 implementations is distinct from accuracy against IAPWS-95. The latter differed by up to 327 Pa in the reviewed cases. Real boiling dynamics remain unvalidated.

The tested initial volume range is 0.0001 to 0.1 cubic metres. State nominals are fixed. Requalify solver accuracy before changing scale substantially. Outside the saturation trial limits the residual can have an unphysical root. Such a solution is rejected and a large step can fail. The regression label vacuum exercises negative exterior pressure. The release controls separately verify zero exterior pressure refusal and insulation with a disconnected port.

## Experiment

Load Sollab.Examples.WetPiston for two seconds with DASSL. Compare delta = 25 and -25 K at G = 5000 W/K. The upper liquid and vapour segments show equivalent lengths V_i/A with the moving cap at the actual piston. The lower bar compares phase masses on a fixed scale. The split does not predict a spatial interface.

At 550 K the initial 10% vapour mass occupies 72.7393% of the volume. At 2 s the warmer bath gives x = 0.130955 and displacement +0.163906 m. The colder bath gives x = 0.071088 and -0.170055 m. Reducing G to 500 W/K with the warmer bath gives +0.027290 m. Plot water.x, water.p and piston.s separately.

## Checks

OpenModelica v1.28.0-dev.2213, Modelica 4.1.0 and PlanarMechanics 1.7.0. Explicit DASSL. The release build compiled without warnings. The immediately preceding build produced byte-identical metrics before Modelica line ending normalization.

- Each tolerance covers 24 accepted cases and 14 expected refusals. Cases include both temperature limits, x0 = 0.002 and 0.998, a factor of 1000 in initial volume, preload, insulation, finite thermal exchange, changed mass and stiffness, and locked heating. Refusals cover invalid starts and all four dynamic temperature and quality exits.
- Worst combined energy error fell from 1.93e-7 to 8.24e-9 J. The tighter run bounded the impulse residual by 3.24e-9 N s, the water heat and work residual by 1.75e-8 J and the contact entropy residual by 5.63e-12 J/K. The damper dissipates externally. Contact production checks only heat exchange between bath and water.
- Five additional native example runs use the actual scene packer. All 20,010 packet samples agree with MAT phase dimensions and piston positions within 5.97e-8 m. No clipping. This check does not exercise browser rendering.
- reference.py uses CoolProp 7.2.0 IF97 saturation values and integrates temperature using DOP853. With U = B(T)V + D(T)M the heat capacity at fixed volume is B'V + D'M. Native temperatures set interpolation bounds only. Across 23 moving bench cases and five examples, maximum errors were 1.16e-8 m, 0.0235 Pa and 2.40e-7 K. Doubling spline resolution changed pressure by under 2e-6 Pa. Locked heating is checked separately at sampled times by scalar inversion. Both methods share the IF97 formulation. CoolProp is test-only.

## Reproduction

Use the pinned Windows toolchain from thermal-a with Python 3.10, NumPy, SciPy, the adjacent live-pilot scene packer and CoolProp 7.2.0. Keep assertions enabled. Install the test dependency with `python -m pip install CoolProp==7.2.0` in the test environment or explicitly point PYTHONPATH at a compatible package directory. The reference script uses normal Python imports. It compares the complete output to reference.json exactly, including version and refinement diagnostics. A different numerical stack can change the last digits. Inspect any mismatch before updating a baseline. From this folder use a new alphanumeric label for each build.

```
python -B buildrig.py fresh
python -B cases.py fresh base 1e-10
python -B cases.py fresh tight 1e-12
python -B visual.py fresh packets 1e-10
python -B reference.py fresh
python -B replay.py fresh
```

replay.py requires exact recorded source bytes and metrics for the same environment. For offline replay from the local archive use release instead of fresh in the last two commands. The archive retains results, including earlier exploratory builds. release.json contains source digests and native metrics. reference.json records the independent trajectory errors. The installed compiler, MSL and PlanarMechanics remain external rebuild dependencies.
