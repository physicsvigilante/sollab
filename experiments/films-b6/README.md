# B6 | Spherical gas and film experiments

B6 provides [SphericalGas](../../Sollab/Fluids/SphericalGas.mo) and two [examples](../../Sollab/Examples/Films.mo). Native MSL handles mass, energy, stream enthalpy, chamber storage, tube resistance, thermal capacity and contact. No new viewer protocol or external library is required.

## Authoring

- Connect a heat boundary to heatPort. A fixed temperature sets the isothermal gas state. For independent gas heating initialize T once. Use an inner Modelica.Fluid.System with constant positive p_ambient and SimpleAir at 273.15 to 373.15 K. Select nPorts before translation. Use finite resistance between the ideal ports and pressure boundaries.
- Prescribe positive tension per interface in N/m. Use doubleSurface=true for a soap film, false for a single interface. The component returns r, V, area across all interfaces, absolute p, jump, m and T. A virtual piston of area A satisfies V=A s. Applying -A jump with jump=2 faces gamma/r gives jump dV=gamma d(area). The cylindrical wall is never used to compute spherical heat transfer.
- Supply a regular tension law. In isothermal operation require d(pV)/dr positive along the intended branch. A maximum of p alone is permissible. Set minimumRadius above the tube mouth. Stop before violation. Assertions reject a run, without determining a precise rupture time. No gravity deformation, film inertia, drainage, evaporation, real surfactant transport, acoustics or nucleation.
- Use the documented top-level controls only. Overriding nested thermal starts, internal MSL components or initial states is outside qualification.

### Two outcomes at fixed inventory

Load Sollab.Examples.Films.Pair. Pin bias=0.04, change only bias to 0.12. Inspect r[1], r[2] in metres, centre as absolute Pa, loss in W. The 40 L chamber is deliberately large. The rod is schematic and the chamber is omitted. The spheres share an 80x scale. Both trials start with mean radius 5 mm at 300 K. Initial chamber charge is compensated so the sum of pV across all three gas volumes remains identical. At 60000 s the small split approaches 4.936668 mm on each side. The larger split gives 7.373004 and 3.614160 mm. Interchanging the bubbles gives the mirror solution.

Tension is .045 (1+.99 ln(r/.005)) N/m. At fixed chamber volume, offset is the change in total nRT divided by chamber volume relative to two 5 mm bubbles and an initial chamber gauge pressure of 35.90213395655 Pa. It is not the final pressure difference. Keep compensated initial gauge magnitude below 100 Pa and choose radii with positive tension. For very small volumes first match bubble inventories. Arbitrarily changing capacity with the same radii can demand an impossible initial charge.

[cycle.py](cycle.py) solves equal pressure and inventory independently. For unequal ratio q>1 the smaller r/.005 is exp(-1/.99 + ln(q)/(q-1)). Minimizing inventory along this branch gives a fold at offset -0.11148606 Pa. Equal radii lose stability at +0.02048370 Pa. Inside this interval there are two stable classes, three labelled outcomes. At offset zero there is also an unstable unequal pair. Instability does not imply unlimited growth.

The 80000 s holds follow offsets -0.15, -0.06, 0, +0.06, 0, -0.06, -0.15, 0 Pa in both orientations. Each restart preserves the preceding final radii except for a declared opposite 50 nm seed at +0.06 Pa. The chamber compensates the seed too. Exact symmetry otherwise hides instability. The identical offset zero visits settle equal, unequal, equal. This demonstrates quasistatic hysteresis by charge steps. The thresholds are analytical, not measured switching pressures during a continuous ramp. The hours-long ideal trajectories do not predict real film survival.

### Finite film heat

Load Sollab.Examples.Films.Pulse. Change G from 1e-6 to .001 W/K with thickness=1e-6 m. The sphere is enlarged 400x. The upper strip is gas T and lower is film Tf, both with length .01 m + .04 m/K times the rise from 300 K. Color clips below zero rise. Inspect Tf numerically for the slight cooling when G=0. A gas heat pulse adds 1000 J/mol over 10 s. At shutoff, gas rises 15.619 and 2.966 K respectively. Extend the weak-contact run to 120 s for equilibration at +2.952 K. Liquid mass is fixed and based on one initial area. Both interfaces enter the surface entropy. The gas pressure work and the film heat Tf slope der(area) have separate paths. Use thickness 0.1 to 10 micrometres and |slope| <= 0.00015 N/(m K). A zero slope works with explicit film temperature state selection.

## Evidence and reproduction

[Evidence](evidence.json) summarizes build five. In this directory with the pinned Windows toolchain run the following, choosing fresh build and run labels.

    python -B build_b6.py fresh
    python -B cycle.py fresh path 1e-12
    python -B thermal.py fresh heat 1e-12
    python -B transfer.py fresh ctrl 1e-12
    python -B visual.py fresh packed 1e-11

Repeat the three numerical suites with suffix 2 on each run label and tolerance 1e-11. Use OMC v1.28.0-dev.2213, Modelica 4.1.0, PlanarMechanics 1.7.0, Python 3.10 with NumPy and SciPy. The packer uses the workspace live-pilot and shared directories and native OMC result reader. Archived replay.py targets the original research results layout and needs no compilation.

Across two tolerances, 66 accepted runs, 76154 float64 rows and 14 expected refusals. Maximum normalized pair inventory error below 3.53e-8 of one reference bubble, settled radius error below 6e-11 m, thermal discrepancy below 3.58e-8 K. Transfer checks one and two surfaces with metered injection and withdrawal through a pressure maximum. At fixed gas temperature and equal stream temperature gas heat flow is -V dp/dt. The thermostat changes sign as pressure peaks even with continuing gas addition. Four further viewer packet runs checked 15010 rows, time identity, centres, sizes and thermal strips. Raw results and trial failures are intentionally outside Git.

Research baseline 48bafaf0e018854ebf0a5b3515bf941c2fc40549. Independent reviews in workspace experiments/b6-astra. Earlier studies in experiments/phase-b6 and experiments/b6-storage, archived under B6Films, B6Controls, B6Storage, B6Entropy and B6Stability.

## Live Viewer 0.6 acceptance

The release candidate passed both comparisons above using tolerance 1e-11 and output intervals of 10 s for Pair and 0.02 s for Pulse. Each cold load and pinned warm change matched all four native channels at five times (80 values total). The browser acknowledged complete scenes and incremental updates. Negative G triggered the expected refusal and preserved the last accepted run. Workspace evidence is in experiments/b6-live.

Qualification covers closed gas and a single open port with isothermal streams at the gas temperature. Multi-port mixing and out-of-range temperature refusals have not been tested. The Pair charge bound applies only at initialization. Treat the radius cutoff as a validity bound.
