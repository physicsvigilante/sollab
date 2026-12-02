# How far up the ladder can the load go?

A 4.8 m uniform ladder of mass 24 kg leans against a smooth wall. Its foot rests on a rough floor, and a 16 kg point load is placed at a distance $s$ along the ladder from the foot. The ladder makes an angle $\theta=\arctan(4/3)$ with the floor. **As you move the load up, will the foot run out of friction first, or will the top lose contact with the wall?**

Treat the move as quasi-static. Each trial places the load at a new station and solves a separate equilibrium. Both bodies must remain at rest throughout each holding trial. The trials measure the support forces at successive stations. They omit the motion and work of carrying the load between stations.

## Predict before running

Take positive horizontal force to point away from the wall. The smooth wall pushes the top away from the wall with magnitude $N_w$. The floor supplies upward $N_f$ and signed horizontal friction $f$. Vertical and horizontal balance give

$$N_f=(M+m)g, \qquad f=-N_w.$$

Take moments about the foot. The wall force has vertical lever arm $L\sin\theta$. The ladder's weight and the point load have horizontal lever arms $(L/2)\cos\theta$ and $s\cos\theta$. Therefore

$$N_w L\sin\theta = g(ML/2+ms)\cos\theta, \qquad
N_w(s)=\frac{g}{\tan\theta}\left(\frac{M}{2}+\frac{ms}{L}\right).$$

With positive masses, an acute angle and $0\le s\le L$, both normals are positive. The wall force is already positive when the load is at the foot and increases as it goes up. Wall separation therefore cannot be the first failure. The friction reserve $\mu_sN_f-|f|$ decreases linearly with $s$. Setting it to zero gives

$$s_* = \frac{\mu_s(M+m)L\tan\theta - ML/2}{m}.$$

With $\mu_s=0.32$, the reserve vanishes at 1.520 m. Equality is a limiting static equilibrium. A negative $s_*$ means the foot cannot hold even with the load at zero. If $s_*\ge L$, the ladder can hold all the way to the top. The coefficient that just suffices there is $(M/2+m)/[(M+m)\tan\theta]=0.525$. At 0.56, the top still has 13.734 N of friction reserve.

## Try it in OpenModelica

Load Modelica 4.1.0, the pinned PlanarMechanics library, Sollab and [LadderLoad.mo](LadderLoad.mo) in OMEdit. Select **Simulate with Animation** and view the x–y plane. The three arrows show the floor normal, floor friction and wall normal.

1. Leave `mu_s=0.32` and try `station=0` and `1.2` m. The floor normal remains 392.4 N. The wall normal rises from 88.29 to 117.72 N, and the floor friction has equal magnitude toward the wall.
2. Try `station=1.519`, `1.520` and `1.521` m. Read `frictionReserve` and `refusal`. The native reserves are +0.024525 N, zero within roundoff, and −0.024525 N. The last trial stops at initialization with **floor friction exhausted**. Both normals are still positive.
3. Set `mu_s=0.56` and put the load at `station=4.8` m. The wall force is 206.010 N and the floor can supply 219.744 N of static friction. Why does holding at this station imply holding at every lower station?

## Read the native evidence

The model connects a PlanarMechanics ladder body and point load to a material-point pin at the foot and a pin on a vertical wall slider at the top. The foot pin solves for the forces sticking would require. Read `floorFriction=-floorPin.frame_b.fx`, `floorNormal=-floorPin.frame_b.fy`, and `wallNormal=-topPin.frame_b.fx`. The signs give the force on the ladder. The wall slider supplies zero vertical force and both pins transmit zero torque. The model tests those candidate reactions against compression and static friction and refuses an inadmissible pose; it stops before any sliding or separation motion.

The loop has an upper and a reflected lower root. Its angle and wall-height guesses select the upper root. A native assertion checks the **solved** top is above the foot. The verifier checks both endpoint positions and both body positions, velocities and accelerations at each station. Support power uses the force and velocity at each contact point. The load mount power enters the load and ladder with opposite signs, and each weight acts at its own body’s center of mass. Every power readback is zero at the arrested stations.

The independent fresh-author check found that mech_sb's planar snapshot vocabulary lacks a rough rigid point contact. The native joint reactions and the independent moment balance provide the cross-check here.

## Reproduce the sweep

From the repository root, run `python -B experiments/investigation-ladder/verify.py` in the [native tool environment](../../docs/milestone3/QUICKSTART.md). It retains the native MAT files, logs and scene XML in the printed scratch directory. The two sweeps, the exact threshold and its flanks, top equality and a smooth-floor control give 15 holding snapshots and 8 named friction refusals. Holding trials cover the full 0.2 s grid. Refusals must set the friction latch, report the intended diagnostic, and contain only the initial state. A separately compiled reflected-seed trial must fail at initialization with the pose assertion. [Native verifier](verify.py)

**Recurring authoring friction.** The first build selected the lower root even with the intended angle and height guesses on the joints. OpenModelica had retained `payload.phi` as the nonlinear iteration variable with its default start. Seeding the shared angle on both body aliases as well as the joints fixed it. The generated initialization equations showed which variable the solver actually used.
