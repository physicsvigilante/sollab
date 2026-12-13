# B11 | Reversible conversion with a mechanical shaft

Use [ReversibleConverter](../../Sollab/Thermo/ReversibleConverter.mo) when fixed entropy transfer per radian is a defensible assumption. Use [IdealGasCylinder](../../Sollab/Thermo/IdealGasCylinder.mo) and actual boundary motion when stroke geometry, compression work, switching or thermal inertia determines performance. [Conversion](../../Sollab/Examples/Conversion.mo) contains both comparisons. The two models can predict opposite directions of cold-side heat flow.

## Component contract

Set a positive k in J/(K rad). Connect a and b to thermal boundaries and flange to a rotational load, inertia or compatible speed source. Temperatures are absolute and strictly positive. The labels a and b are fixed, even if the temperatures cross. The MSL support is grounded by default. With useSupport=true connect support to the housing. Positive w is rotation of flange relative to the housing.

    j = k w
    Qa = Ta j                 Qb = -Tb j
    flange.tau = -k (Ta - Tb)
    power = -flange.tau w = Qa + Qb

Heat flow is positive into the component. Positive power is delivered to the mechanical network. With a moving housing, include both mechanical port powers. Counting absolute shaft speed alone introduces fictitious work. The housing torque opposes the shaft torque. Qa/Ta + Qb/Tb is identically zero. A stationary shaft relative to its housing can carry torque without transferring heat. Neither temperature order nor rotation sign alone identifies an engine.

The core has no inertia, thermal storage, internal friction, check valve, controller, fixed efficiency or stroke schedule. The shaft can back-drive a source. An ideal imposed torque and fixed temperatures may be incompatible or leave speed undetermined. Give the assembly a physical operating law. Do not prescribe both torque and speed independently.

For fixed speed and one linear rejection contact to a positive fixed bath, steady heat rejection requires |j| < G. At equality the algebraic system is singular. Above it the algebraic root has negative absolute temperature and is refused. A buffer of capacity C instead obeys C dT/dt = G Tbath + (|j|-G) T, so a positive temperature guard cannot detect every runaway. Check that limit at the assembly level. Different contact laws have different limits.

## Experiments

**Sollab.Examples.Conversion.Cycle** runs two independent machines on common fixed baths. The cylinder has one-second hot, insulated, cold and insulated strokes. Only piston motion and switching are imposed. Colour shows gas temperature, length shows volume and the thin strip marks hot or cold contact. Plot gas.p against gas.V. Inspect cumulative Qc, meanCold, work and meanWork. Use differences over 20 to 24 s to exclude startup. The actuator delivers gauge work, so add ambient pressure times volume change to recover absolute work over a partial stroke.

The cylinder keeps the same swept volumes and gas charge in either direction. Its insulated log-volume stroke is 1.5 ln[2 (10 - ln 2)/(10 + ln 2)], designed once for forward operation at 10 W/K. The separate average assumes ln 2 J/K per revolution and conductance G/4 on each side because contact lasts a quarter turn. It has no piston. The tabulated values use the last turn of a 40 s simulation.

| Direction | G (W/K) | Cylinder heat from cold bath (J) | Average heat from cold bath (J) | Cylinder work out (J) |
|---|---:|---:|---:|---:|
| Forward (+1) | 10 | -223.43 | -223.43 | 165.50 |
| Reverse (-1) | 10 | 68.85 | 194.46 | -126.78 |
| Reverse (-1) | 3 | -13.44 | 168.92 | -46.10 |

Start with direction=-1, pin G=10 and change G to 3. In the last row both baths warm. The resolved cold-side zero lies near 3.935 W/K for this geometry. The effective conductance and entropy displacement belong to the comparison, not a general mapping from piston dimensions.

**Sollab.Examples.Conversion.Drive** uses the converter with native thermal capacitances, conductors, torque source, inertia, brake and PhaseChangeBody. The left gauge is liquid fraction, the right solid fraction. The pointer follows the shaft. Positive torque parameter commands negative motor torque. Compare torque=50 and 75 N m for 60 s. Plot w, payload.H and sink.T separately. The 75 N m case exhausts the liquid at 48.541 s and continues cooling solid. At 50 N m the sink approaches 323 K and about 13.70 kJ of latent inventory remains after 300 s. At 27 N m it starts balanced, and at 20 N m the source absorbs work.

Set releaseAt=5 with torque=50 to observe reversal and melting. A positive leak adds a room-to-payload path. The brake rejects heat to the room. The signed energy input to the combined stores and flywheel is driveWork + ambientHeat. The latter already includes brake loss. The dissipation channel is for inspection only. The motor is an ideal torque source. Real electrical losses and refrigerant dynamics are outside the example.

## Qualification

The tests run native DASSL at 1e-9 and 1e-11 with event pairs retained. [cases.py](cases.py) checks pressure, both signs of shaft work, contact entropy and a matrix exponential for the periodic cylinder orbit. An independent DOP853 system checks the phase-changing drive on both sides of release. [Rotor.mo](Rotor.mo) reaches 20 W with two different brake coefficients. [Storage.mo](Storage.mo) couples two insulated finite heat stores to an inertia. The closed orbit follows Ta = Ta0 exp(-k phi/C) and Tb = Tb0 exp(k phi/C). The harness checks reversal times using the complete elliptic integral and both energy and entropy conservation. [Bench.mo](Bench.mo) exercises the steady thermal limits.

The scene suite compares seven binary animations against native results, including switch samples and the rotating marker. Separate Live Viewer checks passed on Cycle (G from 10 to 3 W/K) and Drive (torque from 50 to 75 N m). Across four runs, 336 float64 queries agreed with native MAT within the channel tolerances. Pinned comparisons, incremental scene updates, playback, rejection of negative torque and recovery passed.

### Independent controls and results

[Audit.mo](Audit.mo) and [audit.py](audit.py) were authored independently by Neon High. Their 17 moving-housing cases use separate inertias and external torques, prescribed temperatures including ramps, independent angular momentum and work integrals, both port powers, common spin shifts, small displacement and reversal. At the tight tolerance the largest normalized audit energy and entropy errors were 1.34e-11 and 3.43e-14 or less. These normalized errors are separate from absolute storage residuals.

Neon High reviewed the original 39-case implementation suite with no blockers. Four closed-storage tests and the 17 independent tests bring the combined qualification to 60 cases per tolerance, comprising 52 successful runs and eight expected initialization refusals. Each tolerance retained 231,201 native rows. A second tight run reproduced the metrics byte for byte. Excluding that repeat, the two suites and seven additional scene cases cover 499,717 rows.

The tight main suite had maximum absolute energy residual below 2.51e-6 J and entropy residual below 9.29e-9 J/K across the storage, drive, rotor and cylinder checks. Maximum reversal timing error was 2.47e-9 s. The seven scenes contributed 37,315 rows with maximum measured geometry discrepancy below 3e-8 m. See [release.json](release.json) for machine-readable metrics and 112 source digests.

### Reproduction

Qualified with OpenModelica v1.28.0-dev.2213, MSL 4.1.0, PlanarMechanics 1.7.0, Python 3.10.6, NumPy 1.26.2 and SciPy 1.11.4. Use the pinned workspace environment in tools/native_toolchain.py. Scene generation additionally needs the sibling live-pilot scene packer. Run from this directory with a fresh alphanumeric build name and Python assertions enabled.

    python -B buildrig.py fresh
    python -B cases.py fresh base 1e-9
    python -B cases.py fresh tight 1e-11
    python -B cases.py fresh repeat 1e-11
    python -B visual.py fresh packets 1e-11
    python -B replay.py fresh

Use python -B replay.py release for the archived results. Replay reads native MATs, binaries and logs without invoking OpenModelica. It checks the complete library, Controls.mo and test model source bytes, XML settings, refusals, physical invariants, metrics and repeatability. The strict baseline is tied to this checkout, Windows checkout line endings (LF for Audit.mo) and numerical environment. Changes to unrelated library sources can also trip the digest guard. The archive retains intermediate builds, including an initial cold-channel sign correction and a negative-k probe that made its test network singular. Only results/release is the qualified batch.
