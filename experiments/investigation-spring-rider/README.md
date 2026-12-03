# How far can you pull a spring cart before its rider slips?

Pull a 4 kg cart to the right, stretch its spring, and let go from rest. A 1.5 kg rider sits on the level deck. The spring stiffness is 24 N/m, with static and kinetic friction coefficients of 0.28 and 0.18. **How much stretch can the rider tolerate, and which way will the rider move relative to the cart if you exceed it?**

## Predict before running

Take rightward as positive and write $x$ for the extension measured from the spring's natural length. If the rider and cart stick, the spring accelerates their total mass. The acceleration is $a=-kx/(M+m)$. The only horizontal force on the rider is friction, so it must supply $ma$. The normal force is $mg$ and the available static friction has magnitude $\mu_s mg$.

For a release from rest at $x=A$, the sticking motion is $x=A\cos(\omega t)$ with $\omega=\sqrt{k/(M+m)}$. The friction demand is greatest at either turning point. It fits throughout the cycle if

$$A\le A_{\mathrm{crit}}=\frac{\mu_s g(M+m)}{k}=0.629475\ \mathrm{m}.$$

Below the limit both bodies start with acceleration $-kA/(M+m)$. As $A$ approaches the limit from below, that tends to $-\mu_sg$. Above the limit the cart initially accelerates left faster than the rider, so the rider slips **to the right relative to the cart**, even though both move left in the room. Kinetic friction then acts left on the rider and right on the cart. Immediately after release,

$$a_{\mathrm{rider}}=-\mu_k g, \qquad
a_{\mathrm{cart}}=\frac{-kA+\mu_k mg}{M}.$$

These are the right-hand-in-time accelerations on the slipping branch. At $A=0.630475$ m they are −1.765800 m/s² for the rider and −3.120675 m/s² for the cart. Would changing only $\mu_k$ move the sticking threshold or change how quickly the rider slides once released?

## Try it in OpenModelica

Load Modelica 4.1.0, the pinned PlanarMechanics library, Sollab and [SpringRider.mo](SpringRider.mo) in OMEdit. Select **Simulate with Animation** and view the cart from the side. The spring is drawn at its actual endpoints. The illustrated deck represents a long horizontal support.

1. Start with `amplitude=0.60` m. The rider should stay above the same point on the deck for a complete cycle. Plot `extension`, `relativePosition`, `relativeVelocity`, and `staticReserve`. One cycle takes about 3.008 s.
2. Raise `amplitude` to 0.628475 m. Check the margins at both turning points. The reserve still stays positive and the rider stays put relative to the cart.
3. Try 0.630475 m. Zoom into the first 0.02 s and plot `cartAcceleration`, `riderAcceleration`, `riderFriction`, and `relativeVelocity`. Both speeds are zero at release. Look for the predicted unequal accelerations and positive relative speed immediately afterward.

## Read the native evidence

A native planar spring supplies the horizontal drive. A prismatic joint guides the cart, and `Sollab.Mechanics.GuideFriction` wraps the rider's relative prismatic joint and translational `Brake` with live normal projection and fail-closed lift-off refusal. Read `riderFriction` as the force on the rider, right positive. `staticReserve` is available static friction minus the friction **required if the bodies moved together**.

A mode flag can still read stuck on the initial event row at zero relative speed. On the slipping run, the recorded friction and accelerations already give the kinetic branch at release, and the first resolved motion has positive relative speed. The model measures loss of grip and sliding on the deck. It does not model a rider falling over an edge.

## Reproduce the sweep

From the repository root, run `python experiments/investigation-spring-rider/verify.py` in the [native tool environment](../../docs/milestone3/QUICKSTART.md). The verifier retains each native MAT and log plus the animation XML in the printed scratch directory. It checks effective amplitude and full-period coverage in all three runs. Both subcritical runs are compared across the entire cycle with the shared oscillator solution. At the upper flank the verifier checks the initial friction and accelerations and the analytic early-slip trajectory. The two flank amplitudes differ by 0.002 m. Requiring the full-cycle sticking force on the verified slipping run must fail. [Native verifier](verify.py)
