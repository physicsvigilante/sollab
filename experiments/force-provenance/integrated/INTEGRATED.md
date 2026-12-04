# Integrated configuration experiment

The base extends the qualified SpringRider and adds a clockwise fixed pulley, a vertically guided hanging mass and a point-mass pendulum. The rope infers its length from the release pose. The cart and hinge set the initial velocities and the rope sets the hanger velocity. The torsional spring connects to the revolute's axis and fixed support. The cart's orientation is fixed, so the support convention of that component matches the hinge reference here. The external WorldForce is a constant horizontal 3 N on the cart. The smooth control uses the guide's existing roughness switch and retains unilateral contact monitoring.

Pins are the phase (a) head `0569bfb9252405b373229a717c7e4d61f760444b`, its inventory baseline `d2d586e83a19677bcbc0d989442d90784886e955`, PlanarMechanics 1.7.0 at `8cfd91913caf663ee4b7918790165a266f477f95`, and MSL 4.1.0. The driver uses the existing class-listing SHA-256 pins for the rope and regime probes. OpenModelica builds are `v1.28.0-dev.2213+gc3316fef06.cmake` and `OpenModelica v1.27.1 (64-bit)`.

## Reproduce

From the repository root, with the harness Python and the existing library paths configured, run:

```powershell
& ../assessments/m3-2026-12-02/tool-env/Scripts/python.exe experiments/force-provenance/integrated/run_integrated.py "$env:TEMP/sollab-integrated-evidence"
```

Use an empty output directory for each run. Set `SOLLAB_OMHOME` to `C:/Users/samee/Documents/sim_therm/.tools/OpenModelica` to select 1.27.1. The driver runs each variant at 2 s for the attribution and symbolic probes and at 3.1 s for the regime audit, matching their existing stop-time contracts. Both use 0.5 ms output spacing and 1e-11 tolerance. It verifies all six native overrides and the six effective component bindings. Existing interpretation code is unchanged. JSON lines report outputs or exact exceptions, including the assertion site for exceptions with an empty message.

## Per-run evidence

Minima below are sampled on the 2 s trace for 1.28-dev. The native guards also ran during both simulations. The length and wrap columns are margins above the configured limits. One pulley gives no disk-pair or nonincident-span clearance cases. The guide and rope default fail-closed guards are active. Launch reserve, acceleration and tension come from the independent model below.

| Run | Modelica configuration delta from previous run | Existing analysis lines changed | Native success and minima N [N], T [N], leg [m], wrap [rad], D | Existing layer results | Independent launch: branch, static reserve [N], cart acceleration [m/s^2], tension [N] |
|---|---|---:|---|---|---|
| Base | Author Coupled on SpringRider | 0 | Pass, 14.715, 13.192, 1.047, 1.570, 1 | A1, C, S1, R, E | Stick, +3.53316, -0.097063, 14.86059 |
| Retuned | 0 Modelica lines. Override cart/rider/hanger masses to 4.6/1.8/0.7 kg, k to 44 N/m and mu_s/mu_k to 0.15/0.12 | 0 | Pass, 17.658, 5.098, 0.484, 1.570, 1 | A1, C, S1, R, E | Slip, -1.26425, -2.503572, 8.61950 |
| Sprung | 1 modifier line, `sprung=true` | 0 | Pass, 17.658, 5.090, 0.487, 1.570, 1 | A1, C, S1, R, E | Slip, -0.84653, -2.194731, 8.40331 |
| NoPendulum | 1 modifier line, `hasPendulum=false`, also removes its hinge spring | 0 | Pass, 17.658, 4.851, 0.511, 1.570, 1 | A1, C, S2, R, E | Slip, -2.30333, -3.285668, 9.16697 |
| Pushed | 1 modifier line, `pushed=true` | 0 | Pass, 17.658, 5.161, 0.632, 1.570, 1 | A2, C, S3, R, E | Slip, -1.54276, -2.719630, 8.77074 |
| Shifted | 1 modifier line, `pulleyY=-0.08`; hanger base fixed | 0 | Pass, 17.658, 5.162, 0.804, 1.635, 1 | A2, C, S3, R, E | Slip, -1.55310, -2.727742, 8.76873 |
| Smooth | 1 modifier line, `smooth=true` | 0 | Pass, 17.658, 4.683, 0.770, 1.634, 1 | A2, C, S3, R, E | Smooth, n/a, -3.127970, 9.04776 |

Each one-line delta is the changed configuration binding. The source represents it as a three-line named subclass extending the previous variant. The runtime overrides persist after Retuned. These counts distinguish the marginal edit from the shared implementation. Initial implementation of the spring took one conditional component declaration (two lines), two connections, the hinge's `useFlange` modifier and two parameter bindings. The removal toggle took one Boolean binding and conditional clauses on the three pendulum declarations and the spring. The push took one component line, one connection and two parameter bindings. The pulley move took one coordinate modifier on an existing mount. The smooth comparison reuses the inherited guide through its existing switch. Equations added by the assembly are connections only. The new experiment driver includes native orchestration and an independent physics oracle.

## Exact layer outcomes

None of the existing probes returned a completed interpretation for any of the seven variants. In particular, no source-labelled load table, extracted rope row or regime-witness report was returned. The independent calculations below quantify the mechanics without claiming extraction coverage.

- A1, `attribute.py` returns `No attribution semantics for rope.frame_start (Sollab.Ropes.PlanarRope)`.
- A2, `attribute.py` returns `No attribution semantics for push.frame_b (PlanarMechanics.Sources.WorldForce)`.
- C, `composite.pendulum` raises `AssertionError` with an empty message at `assert peer in frames`. The existing composite probe is specific to its own fixture. Its frame selection excludes the rope's indexed and named ports.
- S1, `symbolic_rope.py` returns `Ambiguous receiver for rope.frame_start: ['cart.frame_a', 'cartGuide.frame_b', 'deck.frame_a', 'hinge.frame_a', 'springMount.frame_a']`.
- S2 returns `Ambiguous receiver for rope.frame_start: ['cart.frame_a', 'cartGuide.frame_b', 'deck.frame_a', 'springMount.frame_a']`.
- S3 returns `Ambiguous receiver for rope.frame_start: ['cart.frame_a', 'cartGuide.frame_b', 'deck.frame_a', 'push.frame_b', 'springMount.frame_a']`.
- R, `regime_audit.py` raises the assertions listed below. Its isolated spring-cart balance omits rope, hinge and external cart loads when present. The inherited SpringRider `staticReserve` and `energy` outputs likewise retain their original isolated-cart meaning.
- E, `native_symbolic` returns `Event indicators, time events, external objects or inputs`. Coulomb switching and the guard-bearing assembly are outside its admission envelope. Smooth removes friction force, but the rope wrap events and the guide's contact guard remain. There is no rope-free, guard-free case in this sequence.

Both OMC versions produced these exact regime assertions and identical refusal messages across layers. The displayed margin precision is the same on both versions.

```text
('Base', 'cart horizontal force balance', 18.666154563437132)
('Retuned', 'cart horizontal force balance', 12.764606784843236)
('Sprung', 'cart horizontal force balance', 14.185275625040019)
('NoPendulum', 'cart horizontal force balance', 9.16696754716981)
('Pushed', 'cart horizontal force balance', 11.770741132075472)
('Shifted', 'cart horizontal force balance', 11.733428329173035)
('Smooth', 'cart horizontal force balance', 12.011336978608231)
```

## Independent mechanics

**Normal coupling.** The cart has a horizontal ground-fixed translation and zero angular acceleration. The rider's allowed relative motion is horizontal and its only vertical loads are N and weight. If the unilateral normal constraint were released instantaneously, the local normal acceleration would be `a_n = N/m_r - g` for either slip direction because friction is horizontal and the deck's vertical acceleration is zero. Thus the cookbook's normalized indicator `D = m_r * partial(a_n)/partial(N)` is identically 1. On contact, `N = m_r*g` exactly in the sampled output. Pendulum inertia and the possibly oblique rope force affect the cart balance and its ground reaction. Neither feeds friction back into the rider's N. A separate dynamic D guard would test a constant.

**Polar geometry.** With x the rightward cart coordinate, y the downward hanger coordinate, P the pulley height, R = 0.25 m and d = (2.5 - x, P), define `alpha = atan2(d_y,d_x) + asin(R/|d|)`. The outgoing tangent is vertical down. On the branch used here,
`L(x,y) = sqrt(d.d - R^2) + R*(pi/2 + alpha) + P + 1.6 + y`,
`J = [-cos(alpha), 1]`, and the acceleration bias is `-d(cos(alpha))/dx * xdot^2`.
For P = -R, `J = [-1, 1]` and the bias vanishes. Moving the pulley to -0.08 m gives `J = [-0.99597394, 1]` at release and a peak absolute bias of 0.0024775 m/s^2 (0.0030945 m/s^2 with smooth contact). Evaluating these rows along the trajectories used no native rope force or tangent output. The largest absolute length discrepancy was 1.53e-11 m on 1.28-dev. The driver checks the length, velocity and acceleration rows to absolute tolerances of 1e-8 m, 1e-8 m/s and 1e-7 m/s^2 respectively.

**Launch solve.** At release from rest, eliminating the hanger adds effective cart mass `m_h*c^2` and rightward drive `m_h*g*c`, where `c = cos(alpha)`. Eliminating bob acceleration adds `m_b - B^2/I` to the cart mass and `-B*tau/I` to the cart drive. Here `B = m_b*l*cos(phi)`, `I = m_b*l^2`, and `tau = -m_b*g*l*sin(phi) - k_h*phi` when sprung. With the cart spring and push included, call the effective mass M and net drive F. Sticking requires force `m_r*F/(M+m_r)` inside the static friction interval. On slipping release the rider friction is `sign(F)*mu_k*m_r*g`. From the resulting acceleration a, `T = m_h*(g-c*a)`. The driver compares acceleration, friction and tension after making the branch prediction independently of native mode and force channels. It also checks hinge acceleration where present, the torsional spring sign and stiffness in Sprung, and horizontal free rider motion in Smooth. The maximum launch discrepancy among the cart/rider accelerations, friction and tension was 1.78e-15 in their respective units on 1.28-dev.

## Reading

The native assembly supports small recurring authoring edits and physically significant changes, with no extraction edits. The retune causes breakaway, the hinge spring and pendulum removal change the launch dynamics, the external force shifts the static reserve, and moving the pulley changes the constraint from affine to nonlinear. The existing interpretation layers cover zero integrated variants. The owner objective is met for native composition and independently checked mechanics in this bounded experiment. Recurring automatic interpretation of these combined models remains unsupported by the existing probes.
