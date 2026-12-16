
## Mechanics

Start with [contact and rolling decisions](docs/AUTHORING-COOKBOOK.md#decide-which-contact-law-to-use). For stick/slip alternatives see [PairedFriction and SharedPlank](experiments/paired-friction/README.md). Check signed motion after a transition and eligibility of retained constraints.

## B11 reversible conversion and resolved cycles

Use [the conversion guide](experiments/converter-b11/README.md). Connect Sollab.Thermo.ReversibleConverter between two positive-temperature HeatPorts and a rotational network with defined speed or inertia. With k in J/(K rad), entropy current is k times shaft speed relative to the housing. Positive power leaves the converter. Count reaction power for a moving support. At stall torque can persist with zero heat and power. Keep losses, contacts, storage and controls external.

Load Sollab.Examples.Conversion.Cycle for 24 s. Pin G=10 W/K and try 3 W/K in reverse. Compare changes in Qc and meanCold over the final four seconds. The resolved piston can heat the cold bath while the cycle average predicts cooling. Use Drive for 60 s with torque 50 then 75 N m. Plot w and payload.f_liq separately to distinguish approach to stall from complete freezing.

## Spectral radiation

Use [the B12 guide](experiments/spectrum-b12/README.md). Sollab.Thermo.planckBandFraction(T,lo,hi) returns a blackbody energy fraction for 1 to 1e6 K and ordered vacuum wavelengths from 1 pm to 1 m. Multiply by sigma T^4 for band exitance. Evaluate both bodies separately for reciprocal exchange. Use MSL BodyRadiation for grey transfer.

Load Sollab.Examples.Spectrum.Shell for 3600 s. Pin 8 to 14 micrometres and change lo and hi together to 3e-6 and 8e-6 m. Plot T[1] and T[2]. Strip lengths show relative blackbody peak wavelength. Use Spectrum.Exchange to test reciprocity.

## W1 distributed mechanics

Use [the W1 guide](experiments/line-w1/README.md). Sollab.Mechanics.WaveLine1D is a finite linear lattice with half masses at both ends. Initialize each independent endpoint once in the assembly. Match cell transit times across joins and refine the mesh for the observable of interest. Keep loads, damping and visual magnification external. Sollab.Visualizers.PolylineView draws a sequence of world points without mechanical connections.

Load Sollab.Examples.Waves.Pulse for 0.30 s. Pin the default, set load=0 and compare q at 0.245 s. In Waves.Spring change mass from 0.1 to 10 kg at tip=1 kg. Plot bob.s and line.s[7] for 6 s to compare end and midpoint motion.

## C4 shared hydrostatics

Use [the C4 guide](experiments/shared-c4/README.md) for several disjoint upright prisms in one vertical tank. Supply liquid volume excluding displacement. Call Sollab.Fluids.sharedLevel(A,V,B,H,z) for a known pose, or connect each bottom datum to a flange of SharedBuoyancy1D. Supply gravity and supports externally. The liquid responds hydrostatically, with no fluid inertia, slosh, overflow or sealed contact.

In Sollab.Examples.SharedTank.Load compare internal=0 and 1. In Motion compare k=0 and 32.7 N/m and inspect body[2].s. The second case cancels the hydrostatic coupling in partial immersion.
