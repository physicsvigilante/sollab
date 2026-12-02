# How much chain has to hang before the whole chain slides?

Lay a uniform 2 m chain on a rough horizontal bench. Feed one end through a short, smooth guide that turns the chain vertically downward. With 0.64 m hanging, the chain can stay put. At 0.80 m it runs off. **Once it starts, why does it accelerate even though its total mass stays the same?**

## Predict before running

Let $x$ be the hanging length, positive downward, $L$ the full length and $\lambda$ the mass per metre. The links on the bench move toward the opening at the same speed as those moving downward. The hanging weight pulls with $\lambda g x$. The bench carries the weight of the remaining length, so $N=\lambda g(L-x)$. The smooth guide does zero work. Only the horizontal top is rough.

First ask whether rest is possible. Static friction can match the pull up to $\mu_s N$. Equality gives $x_s/L=\mu_s/(1+\mu_s)$. A release from rest strictly above $x_s$ requires sliding. With $L=2$ m, $\lambda=1.5$ kg/m, $g=10$ m/s² and $\mu_s=0.5$, the limiting overhang is $2/3$ m.

Now take $\mu_k=0.25$ on the moving branch. Each metre transferred to the hanging side adds driving weight **and** takes friction capacity off the bench. The longitudinal balance and its solution from rest at $x_0>x_s$ are

$$\lambda L\ddot{x}=\lambda g x-\mu_k\lambda g(L-x),\qquad
x(t)=x_k+(x_0-x_k)\cosh(kt),$$

where $x_k=L\mu_k/(1+\mu_k)$ and $k^2=g(1+\mu_k)/L$. Here $x_k=0.4$ m. This point is a zero of the *sliding* force law. Using it as the release threshold predicts sliding for starts the bench can hold.

Edge exit occurs when the **tail** reaches the guide, $x=L$. Substitute $L$ into the solution to get $t_e=\operatorname{acosh}[(L-x_k)/(x_0-x_k)]/k$. Independent energy predictions at any hanging length are

$$W_g=\tfrac12\lambda g(x^2-x_0^2),\quad
Q=\mu_k\lambda g[L(x-x_0)-(x^2-x_0^2)/2],\quad
\tfrac12\lambda L v^2=W_g-Q.$$

At $x_0=0.8$ m the predicted initial sliding acceleration is 2.5 m/s². At exit, the predictions are 0.825374828 s, 3.872983346 m/s, 25.2 J of gravitational work, 2.7 J of heat and 22.5 J of kinetic energy.

**Why a captive guide?** A smooth eyelet can enforce the bend from either side. A bare convex corner can only push. To see when that matters, round the corner with a vanishingly small radius. The tension at entry to the hanging leg is $T=\lambda x(g-\ddot{x})$. Turning the mass flow at speed $v$ requires an inward force per unit turning angle of $\lambda v^2$. The bare surface's outward reaction per unit angle is $T-\lambda v^2$. For the nominal continuum run it reaches zero at **1.4 m**, well before the 2 m edge exit. The run through exit therefore describes a retained guide. Detachment from an ordinary tabletop, falling-link shape, finite bend radius, edge friction and motion after the last link leaves are outside this investigation.

## Try it in OpenModelica

Load Modelica 4.1.0 and [ChainLip.mo](ChainLip.mo). Simulate the default model and plot **x**, **v**, **normal**, **top.f** and **top.lossPower** against time. The result is a path-coordinate model with a stepped bench-load signal. The native step at the last cell midpoint precedes physical tail exit by half a cell length.

1. Set **n = 80** and **x0 = 0.641666667** m. Does static friction use its full capacity? The hanging weight is 9.75 N, the support reads 20.25 N, and the unused static capacity is 0.375 N. The chain remains still for the full 2 s.
2. Change only **x0** to **0.691666667** m. Now the hanging weight is 10.5 N and the available static friction is 9.75 N. Look for breakaway, decreasing bench load and increasing speed. Each cell represents 0.025 m. The two starts bracket the continuum threshold by one cell on each side.
3. Set **x0 = 0.8** m and run at **n = 10, 20, 40, 80**. Compare both the time to exit and the heat in the calorimeter. Try **x0 = 0.813** m at 80 cells to see what changes when the initial division between bench and hanging chain cuts a cell.

## Read the native evidence

The native model divides the chain into $n$ equal material masses. Each is an MSL translational Mass on the common inextensible path coordinate. Its midpoint offset from the leading end determines its orientation. A horizontal cell loads a stationary ForceSensor through its transverse weight port. A hanging cell loads its moving flange through its tangential weight port. The measured bench load sets the normal input to one translational Brake. One brake suffices because all supported cells share the speed, surface law and direction of slip. The native brake chooses stick or slip and transfers its heat to a HeatCapacitor. The only assembly equations beyond connections, guards and diagnostics resolve the cell weights and bind the brake input. MSL supplies every mass equation and the friction law.

This is a material discretization along a prescribed path. The flange positions share a datum and represent travel along the line. They are not Cartesian bead positions. The scale measures the force transmitted by the discrete top weights. It excludes the eyelet reaction. The model does not resolve tension between individual links or solve for the chain shape.

| Cells | Native exit (s) | Exit-time error (ms) | Max position error on common time interval (mm) | Native exit speed (m/s) | Max discrete energy residual (µJ) |
|---:|---:|---:|---:|---:|---:|
| 10 | 0.834064 | 8.689 | 33.155 | 3.87298330 | 0.553 |
| 20 | 0.828755 | 3.380 | 12.986 | 3.87298326 | 1.010 |
| 40 | 0.826655 | 1.280 | 4.933 | 3.87298318 | 1.921 |
| 80 | 0.825851 | 0.476 | 1.835 | 3.87298303 | 3.623 |

Exit time and trajectory converge. Exit speed is already unusually accurate on the coarsest mesh. At the nominal start and finish, $x$ lies on cell boundaries on every mesh in the table. Midpoint quadrature then integrates the chain's piecewise-linear depth exactly at both endpoints. That makes endpoint work and heat exact in the discrete mechanics. The *time* spent covering each cell still depends on its stepped acceleration. The small upward trend in energy residual is numerical and is separate from spatial convergence. At the off-grid start the 80-cell native run gives 0.810650 s, 3.864562 m/s and 2.641547 J of heat.

The checker reconstructs each midpoint's depth and compares the gravitational work with native kinetic energy and calorimeter heat on every output row. For the continuum comparison, only the cell straddling the lip has a depth integral error. Its maximum work error is $\lambda g(L/n)^2/8$. Errors at the two endpoints have the same sign, so the same bound applies to the change. A wrong whole-chain friction load predicts **9 J** heat in the nominal run; the calorimeter records **2.7 J**.

At each interior turn the code checks the native event-side speeds with the event-balance helper. Its planar velocities are reconstructed from the incoming and outgoing path tangents. Redirecting a cell requires an impulse $dm(-v,-v)$ in right/up axes and has zero kinetic-energy jump. This is a check of the ideal guide map; no Cartesian impulse is measured by the bench scale. Tail exit itself is a terminal observation with no successor or reset. The general energy ledger currently refuses component arrays. The experiment therefore performs its own work/heat/kinetic audit against the native MAT, including both sides of load steps.

## Reproduce the sweep

Run `python experiments/investigation-chain-lip/verify.py` from the repository root in the native harness Python environment. The [verifier](verify.py) builds four structural resolutions, verifies every requested start from the MAT, checks the held horizon or named edge termination, and compares native exit times with an independent piecewise constant-acceleration solution to within 2 µs. It checks continuum work and heat along each moving run, the discrete energy residual to 30 µJ, and every mass's common motion. The printed temporary directory retains build logs, simulation logs and native results. The recorded run used OpenModelica 1.28.0-dev.2213 and MSL 4.1.0.

Existing MSL components suffice for this bounded experiment. A reusable distributed-line component would need a second route or load law that the same contract can serve. A freely detaching chain would require a different physical qualification.
