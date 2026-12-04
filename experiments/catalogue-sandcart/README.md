# Cart that collects and leaks sand (variable mass) - catalogue trial 4

`SandCart.mo` is built on `Sollab.Mechanics.OpenMass1D` (net mass rate q = qin - qout, stream speed = cart speed) plus an MSL
`Sources.Force` flange force carrying the remaining stream momentum flux, qin*(vIn - v) - qout*vOutRel, and the agent force.
Defaults (own values: M0 = 3 kg, mu = qLeak = 0.6 kg/s, F = 5 N): fill from a stationary hopper for 0..3 s, leak at the cart's speed for 1.5..3 s, force off at 3 s.

Closed forms (verified): v = F t/(M0 + mu t) while only filling; constant mass M0 + mu*t0 afterwards while fill = leak;
held speed v gives agent power mu v^2, dK/dt = mu v^2/2 and Q_mix = mu v^2/2 per second (half the power is dissipated);
a passive leak (leaving at the cart's speed) needs no force beyond mu*v.

Explorable: M0, mu, qLeak, F, tFillEnd, tLeakStart, tLeakEnd, tForceEnd, tHold (agent holds constant speed from then on),
v0, vIn (hopper speed), vOutRel (leak speed relative to the cart; non-zero means an energy source pushes it out: Q_mix goes negative).

`oracle.py` (closed forms + SciPy ODE) and `verify.py` (13 checks, all pass). Run with the pinned tool-env Python.
Audits in the model: `P_check` (momentum) and `E_closure` (energy), both < 1e-7.

Validity: sand sticks to the cart without bouncing, flows are continuous, 1-D motion, smooth track, hopper does not move relative to the ground
unless vIn is set, vertical momentum of the falling sand is carried by the track. Mass floor 1e-3 kg is asserted.
