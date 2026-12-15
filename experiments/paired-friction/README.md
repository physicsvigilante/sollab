# Two coupled friction interfaces

Load Sollab.Examples.SharedPlank.Motion. With a connected Live Viewer, run python -B experiments/paired-friction/live.py from this repository to replace the active model and overlay. The script pauses at 0.15 s. Set middle to 21 and then 21.01 N. The purple rider changes from sticking at 8 N to sliding at 6 N. The HUD displays native channel values in signed horizontal balances, with positive to the right. At the default 18 N two continuations are possible. The chosen rule keeps B with the plank.

For the default first arrest, call viewer_measure(action="jumps",channel="f2",start=.42,end=.43). Use its exact event time with viewer_query and eventSide pre and post. Pass the resulting rowIndex to viewer_control. A rounded 0.425 can land before both rows. B's force changes from +6 to -0.4 N at continuous velocity. A continues to slip until 1 s. The drive supplies 3.84 J, kinetic energy reaches 3 J at rest relative to the deck, and heat totals 0.39 and 0.45 J.

## Model contract

Use Sollab.Mechanics.PairedFriction for two independent translational slip coordinates with constant positive normal loads, symmetric positive definite constant mobility, initially zero slip and piecewise constant drives. Geometry here uses independent ideal horizontal guides. Widths are schematic. The model does not test rider collisions, tipping, edge departures, slack or impacts. Use other contact models for those cases.

Extend Probe and Calibrated on a shared apparatus as in SharedPlank.Open and SharedPlank.Driven. Match the relative coordinate signs and force convention. The contact port absorbs positive power when slipping. Supply stage changes at every load step. At a decision DryPair preserves resolved sliding signs, maximizes the number of sticking interfaces and then favors greater normalized static reserve. Exact ties follow enumeration order. The event speed threshold is 1e-9 m/s. Static inequalities have relative allowance 1e-12. choices counts immediate candidates at the last decision. This explicit textbook convention does not establish uniqueness.

## Qualification

Run python -B experiments/paired-friction/qualify.py PATH_TO_FRESH_OUTPUT from the repository root. This uses the local native toolchain, NumPy and SciPy. The compiler linearizes Open with friction removed. tools/paired_friction.py compares acceleration feedthrough to the velocity state response and checks five initial force probes. Recalibrate on mass or topology changes. For these masses the diagonal entries of W are 4/3 and 5/6, the cross term is +1/3, and each free acceleration is F/3. Motion fixes the verified rational values. The runtime mismatch guard detects excited discrepancies above 1e-7 m/s squared. Initial calibration and this guard cannot establish global validity for a state-dependent apparatus.
