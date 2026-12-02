# What changes when a pendulum string catches a peg?

Release a 1.25 kg bob from rest with its 2.4 m string tilted 0.75 rad to the left of vertical. A small fixed peg sits directly below the pivot. The string catches it as the bob crosses the bottom. **Does the bob get a kick, and how far down can you put the peg before the string goes slack on the way up?**

## Predict before running

Let $L$ be the original length, $d$ the peg depth below the pivot, and $r=L-d$ the new radius. Measure height from the common bottom of the arcs. With $g=9.81$ m/s² and release angle $\alpha=0.75$ rad, the release height is $H=L(1-\cos\alpha)=0.64395$ m. The bottom speed is $v=\sqrt{2gH}=3.55447$ m/s.

At the catch both arcs have the same rightward tangent. The bob keeps its position and velocity, so the impulse on it is zero. The peg redirects the string and changes the radial force immediately. At the bottom the weight and tension give $T-mg=mv^2/R$, where $R$ is the active radius. So

$$T^- = mg+mv^2/L, \qquad T^+ = mg+mv^2/r.$$

At $d=0.9$ m the radius drops from 2.4 to 1.5 m and the tension jumps from 18.843 to 22.791 N. The upward acceleration increases from $v^2/L$ to $v^2/r$. The angular speed changes from $v/L$ to $v/r$.

On the short arc the tension does no work. At an angle $\theta$ from the downward vertical,

$$v(\theta)^2=2g[H-r(1-\cos\theta)], \qquad T(\theta)=mg[3\cos\theta-2+2H/r].$$

Tension decreases as the bob climbs toward its first turn at $\phi$. A taut turn reaches the release height $H$, so $\cos\phi=1-H/r$ and $T_{\min}=mg\cos\phi$. For the nominal peg, the turn is at 0.96344 rad and the minimum tension is 6.998 N.

For the first turn, strictly positive tension requires $r>H$, or $d<L\cos\alpha=1.75605$ m. At equality the bob reaches horizontal with zero speed and tension. Just deeper, the tension reaches zero while the bob is still moving, at $\cos\theta=\tfrac23(1-H/r)$. Predict which side of the limit each of the two peg depths below will fall on. If you lower the peg much farther, a different motion becomes possible. The formula gives $T(\pi)=mg(2H/r-5)$, so a short enough radius with $H/r>5/2$ permits a taut loop. The experiment brackets the first loss of tension as the peg is lowered.

## Try it in OpenModelica

Load Modelica 4.1.0, the pinned PlanarMechanics library, Sollab and [PegCatch.mo](PegCatch.mo) in OMEdit. Select **Simulate with Animation** and view the scene in the x–y plane.

1. Run `PegCatch.Before` with the default release angle. Plot `theta`, `speed` and `tension`. Read the last sample at the bottom, where `caught` becomes true.
2. Run `PegCatch.After` at `pegDepth=0.9`, with `theta0=0` and `omega0` equal to the measured catch speed divided by 1.5 m. The defaults use the nominal prediction. Compare the initial short-arc sample with the final long-arc sample, then read the turning height and tension. The second animation shows the fixed span from pivot to peg and the moving span from peg to bob.
3. Try `pegDepth=1.746053285` m and `1.766053285` m in `After`. For each, set `omega0` to the same measured speed divided by `2.4 - pegDepth`. Compare which final latch is set. Read the final speed and tension together to distinguish a turn from loss of tension.

## Read the native evidence

The two assemblies are built from a fixed support, a native revolute joint, a fixed translation, and a point-mass body. `tension` projects the native connector force toward the active center. In the verifier, `phase_transfer` maps the final bob position and tangential velocity to the new angle and angular speed and reads those starts back from the next MAT file. `check_event_balance` checks mass, linear momentum, angular momentum about the peg, and kinetic energy with zero impulse and zero energy transfer. With the same position, the gravitational potential is also continuous.

On the shallower flank the bob reaches the original height with positive tension. On the deeper flank the run terminates at zero tension with speed still positive. The last sample marks the validity boundary of the taut-string model. Motion with a slack string needs a free-flight phase.

## Reproduce the sweep

From the repository root, run `python experiments/investigation-peg/verify.py` in the [native tool environment](../../docs/milestone3/QUICKSTART.md). The verifier retains the MAT files, runtime logs and both native scene exports in the printed scratch directory. It checks one long arc and three restarts, the effective overrides, the trajectory grids, and the named termination and latch in each run. The two flank runs bracket the predicted depth within 0.02 m. Injecting a 0.1 N·s upward impulse into the catch ledger must fail the linear-momentum balance. [Native verifier](verify.py)
