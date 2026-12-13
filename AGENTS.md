
## B11 reversible conversion and resolved cycles

Use [the conversion guide](experiments/converter-b11/README.md). Connect Sollab.Thermo.ReversibleConverter between two positive-temperature HeatPorts and a rotational network with defined speed or inertia. With k in J/(K rad), entropy current is k times shaft speed relative to the housing. Positive power leaves the converter. Count reaction power for a moving support. At stall torque can persist with zero heat and power. Keep losses, contacts, storage and controls external.

Load Sollab.Examples.Conversion.Cycle for 24 s. Pin G=10 W/K and try 3 W/K in reverse. Compare changes in Qc and meanCold over the final four seconds. The resolved piston can heat the cold bath while the cycle average predicts cooling. Use Drive for 60 s with torque 50 then 75 N m. Plot w and payload.f_liq separately to distinguish approach to stall from complete freezing.
