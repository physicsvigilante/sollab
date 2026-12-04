# Projectile captured by a pendulum on a free trolley (catalogue trial 3)

Two native phases (cookbook §14 "sticking capture and ballistic pendulum"):

* `ShellFlight.mo` - free flight of the shell to the apex (PlanarMechanics `Body`).
* `TrolleyCaptureSwing.mo` - captured pair (m_s+m_b) on a thread/rod from a trolley free to roll. Start velocities are the
  post-impact values (horizontal momentum is conserved because the vertical thread carries no horizontal impulse).
  `thread=true` ends the run when T_thread <= 0; `thread=false` keeps a rigid link.

Explorable parameters: `u0`, `alpha`, `m_s`, `m_b`, `M`, `L`, `g`, `thread`.

Closed forms: v_common = m_s u0 cos(alpha)/(m_s+m_b); impact loss = KE_before - KE_after;
1 - cos(theta_max) = M v_common^2 / (2 g L (M + m_s + m_b)) (rigid link, post-impact energy and momentum conserved).

`oracle.py` (independent Lagrange ODE in SciPy) and `verify.py` (17 checks, all pass). Run with the pinned tool-env Python.

Findings (own parameter values: m_s = 0.8 kg, m_b = 1.2 kg, M = 15 kg, u0 = 22 m/s, alpha = 55 deg, L = 1.1 m, g = 9.81 m/s^2):
with a rigid link the post-capture swing peaks at 92.38 deg (cos(theta_max) = -0.0416), i.e. beyond the horizontal. With a thread the
tension vanishes first, at 91.59 deg (t = 0.559 s), so the rigid-link maximum is not reached and the bob leaves the circular path.
If the pivot hangs from the underside of the trolley, any angle above 90 deg also brings the thread against the trolley itself.
The closed form 1 - cos(theta_max) > 1 is therefore a signal to check thread tension and the pivot geometry, not a physical swing angle.
