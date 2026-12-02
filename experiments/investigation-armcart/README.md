# How hard can you drive the cart while the arm tip sticks?

Start with the cart and the hinged arm at rest. Push the cart right with 2 N and the tip can stay on the same spot on its top. Reverse the drive. The friction needed at the tip changes direction. **Does reversing the drive also change the grip available?**

![Side view of the hinged arm meeting the top of the cart. At the gold material point the forces on the arm are 2 N right and 8.5 N up. Its weight acts at the centre.](arm-cart.png)

## Predict before running

Take right and up as positive and counterclockwise moments as positive. Call the force **on the arm** at the gold tip A $(T,N)$. The cart feels $(-T,-N)$ at the same material contact. The horizontal guide can supply vertical reaction and a couple. It supplies zero horizontal force. Horizontal balance of the cart therefore gives $F-T=0$.

From the pivot P to the tip the displacement is $(0.8,-0.6)$ m. From P to the centre C it is $(0.4,-0.3)$ m. The 2 kg arm weighs 20 N. Taking moments about P eliminates the pivot force. In SI units,

$$0.8N + 0.6T - 0.4(20)=0, \qquad T=F, \qquad N=10-3F/4.$$

A positive drive makes the tip press less hard. A negative drive makes it press harder. For the two points to stick, they must remain coincident with zero relative speed, the normal force must satisfy $N\ge0$, and the required friction must satisfy $|T|\le\mu_s N$. Test both signs by forming the reserves $\mu_s N-T$ and $\mu_s N+T$. Both must be nonnegative.

| Static friction coefficient | Admissible drives in newtons |
|---|---|
| $0\le\mu_s<4/3$ | $-40\mu_s/(4-3\mu_s)\le F\le40\mu_s/(4+3\mu_s)$ |
| $\mu_s\ge4/3$ | Every finite $F\le40\mu_s/(4+3\mu_s)$ |

At the upper end the tip needs all the available rightward friction. Compression is still positive. At a finite lower end the tip needs all the available leftward friction. Equality admits a limiting static equilibrium. Just beyond either end, contact cannot furnish the requested tangential force.

Why does the lower end disappear? Write $F=-p$ with $p\ge0$. The reverse reserve becomes $10\mu_s+(3\mu_s/4-1)p$ N with $p$ in newtons. At $4/3$ it is exactly $40/3$ N for every finite reverse drive. Above $4/3$ it grows with reverse drive. This conclusion uses the ideal bilateral guide and the arrested geometry. [Independent exact derivation by mech_sb](https://github.com/physicsvigilante/mech_sb/issues/1#issuecomment-7352655416)

## Try it in OpenModelica

Load Modelica 4.1.0, the pinned PlanarMechanics library, Sollab and [ArmCart.mo](ArmCart.mo) in OMEdit. Choose **Simulate with Animation**. View the arm in the x–y plane. Change the model parameters before each run. Start with a constant drive by leaving `driveRate=0`.

1. Set `mu_s=0.5`. Predict both ends, then try `F=2`, `F=-8`, and `F=-8.01` N. At the default drive the contact stays seated. At −8 N the leftward friction is 8 N and the compression is 16 N. Moving 0.01 N farther left triggers refusal at initialization. On the positive side try drives just below and above $40/11$ N.
2. Set `F=0`, `mu_s=0.5`, and `driveRate=8` N/s. Predict the stop time. The blue drive and orange tangential forces grow while the green compression shrinks. Plot `forwardReserve` against time. The model terminates at about 0.454545 s. Set `driveRate=-16` N/s to reach the opposite end at 0.5 s.
3. Restore `driveRate=0`. Compare `F=-119` and `F=-121` N at `mu_s=1.2`. Which one can stick? The measured reverse reserves are +0.1 and −0.1 N. Repeat at `mu_s=4/3`, then try −240 N. All three reverse reserves are $40/3$ N. The runs sample the prediction. The moment balance explains why it holds for arbitrarily large finite reverse drives.

## Read the native evidence

The gold marker follows `tip.frame_b`. A native revolute joint called `pin` holds it at the same position as the cart's material point `surface.frame_b`, while allowing relative rotation and transmitting zero torque. The pivot, guide and pin close a loop with zero degrees of freedom. The hinge angle and guide displacement start guesses select the pictured assembly, with the contact at (0.8, 0) m. The joint reactions tell us which forces this sticking pose requires. The friction and compression tests decide whether the contact can supply them.

Read **T = −pin.frame_a.fx** and **N = −pin.frame_a.fy**. Frame A is connected to the arm. Its cut force acts into the pin, so reversing its sign gives the force on the arm in world coordinates. The cart receives the opposite force. The orange and green arrows display the two measured components at the tip. The blue arrow shows the applied cart drive. The weight shown in the diagram comes from the planar world's gravity.

Plot `T`, `N`, `forwardReserve`, `reverseReserve`, `slip`, `opening` and `refused`. An admissible constant-drive trial covers the full second. A negative margin beyond the absolute numerical allowance of $10^{-9}$ N sets the refusal flag and terminates the trial. The final forces on a refused trial are the loads sticking **would require**. Sliding, separation and subsequent motion need a new contact regime.

## Reproduce the sweep

Run `python experiments/investigation-armcart/verify.py` from the repository root with the native tool environment. The script builds once, prints its scratch output directory and retains each MAT result and log there. The native animation export is `ArmCart_visual.xml`.

The 41 runs check the exact finite endpoints and both flanks at ±0.0001 N (bracket width 0.0002 N), the zero-friction singleton, the critical reverse reserve, initial refusals and two ramped exits. The verifier checks the native result grid through completion or the named termination, loads and contact position throughout each trajectory, the refusal flag, and every requested parameter override. The wrong moment sign predicts only 4 N of compression at −8 N. The measured 16 N rejects it. A second check verifies that the native visual export contains the marker, cart and three force arrows. [Native verifier](verify.py) · [Independent reverse-edge controls](https://github.com/physicsvigilante/mech_sb/issues/1#issuecomment-7354417802)
