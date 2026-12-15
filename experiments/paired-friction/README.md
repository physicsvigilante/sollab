# Two coupled friction interfaces

Load Sollab.Examples.SharedPlank.Motion. With a connected Live Viewer, run python -B experiments/paired-friction/live.py from this repository to replace the active model and overlay. The script pauses at 0.15 s. Set middle to 21 and then 21.01 N. The purple rider changes from sticking at 8 N to sliding at 6 N. The HUD displays native channel values in signed horizontal balances, with positive to the right. At the default 18 N two continuations are possible. The chosen rule keeps B with the plank.

For the default first arrest, call viewer_measure(action="jumps",channel="f2",start=.42,end=.43). Use its exact event time with viewer_query and eventSide pre and post. Pass the resulting rowIndex to viewer_control. A rounded 0.425 can land before both rows. B's force changes from +6 to -0.4 N at continuous velocity. A continues to slip until 1 s. The drive supplies 3.84 J, kinetic energy reaches 3 J at rest relative to the deck, and heat totals 0.39 and 0.45 J.

## Model contract

Use Sollab.Mechanics.PairedFriction for two independent translational slip coordinates with constant positive normal loads, symmetric positive definite constant mobility, signed initial slip and piecewise constant drives. Geometry here uses independent ideal horizontal guides. Widths are schematic. The model does not test rider collisions, tipping, edge departures, slack or impacts. Use other contact models for those cases.

Extend Probe and Calibrated on a shared apparatus as in SharedPlank.Open and SharedPlank.Driven. Match the relative coordinate signs and force convention. The contact port absorbs positive power when slipping. Supply stage changes at every load step. At a decision DryPair preserves resolved sliding signs, maximizes the number of sticking interfaces and then favors greater normalized static reserve. Scores within 1e-11 tie. The default refuses unresolved ties. The event speed threshold is 1e-9 m/s. Static inequalities have relative allowance 1e-12. choices counts immediate candidates at the last decision. This explicit textbook convention does not establish uniqueness.

## Candidate inspection and use

Use Contacts(n=1) for one port or DryPair for two. A rotational surface can drive a slip flange through IdealGearR2T with its support connected to the relative axle translation. Include R squared over inertia in the calibrated mobility. Keep all retained constraints in that calibration. With signed transmission gains k, scale free acceleration and speed by k, W entries by both gains and capacities by inverse absolute gain. Supply k to scale the speed and acceleration checks.

Call assess for instantaneous candidates without selecting a motion. The bit number is 3(i+1)+j+1 for port signs i,j in {-1,0,1}, with zero for sticking. In one-port use the second sign is zero. The optional swap changes selector order, including mask order. The output mask records local candidates at the latest decision. eligible intersects those with allowed, and leaders retains the highest policy score. An allowed value of 511 imposes no further exclusions. Check load signs and finite support separately, update allowed and stage together at load changes and stop at any intervening domain exit. A tangential mask alone cannot guarantee a viable trajectory.

prefer=0 rejects unresolved top ties. Values 1 and 2 break a top tie by retaining the named physical port. Value 3 deliberately explores a unique double sliding candidate when present. These rules are conventions. The previous choosePair signature remains available with default tie refusal. The one-port and two-port components start with signed velocity and impose zero acceleration while sticking. An initial slip below the speed resolution counts as zero. No automatic switching of ropes or supports.

## Qualification

Run python -B experiments/paired-friction/qualify.py PATH_TO_FRESH_OUTPUT from the repository root. This uses the local native toolchain, NumPy and SciPy. The compiler linearizes Open with friction removed. tools/paired_friction.py compares acceleration feedthrough to the velocity state response and checks five initial force probes. Recalibrate on mass or topology changes. For these masses the diagonal entries of W are 4/3 and 5/6, the cross term is +1/3, and each free acceleration is F/3. Motion fixes the verified rational values. The runtime mismatch guard detects excited discrepancies above 1e-7 m/s squared. Initial calibration and this guard cannot establish global validity for a state-dependent apparatus.
