# Exploration 02 — Stick-slip friction and frictional heating

A 1 kg block on a stationary horizontal surface is pulled by a 4 N/m spring; its driven end moves as V*t, starting with zero extension. Constant sliding friction is 2 N. Static friction may hold up to peak*2 N. Baseline V=0.25 m/s, peak=1.5; faster variant V=0.5 m/s; matched control peak=1. The native MSL SupportFriction component handles mode transitions. Its heat port is connected to an insulated 5 J/K heat capacity initially at 293.15 K, for transparent energy accounting. This is an ideal lumped calorimeter, not a prediction of actual contact surface temperature.

Independent exact solution: initial sticking lasts t0=Fs/(kV). At release let tau=time-t0, omega=sqrt(k/m), delta=(Fs-Fk)/k. During forward slip, relative to position at release x0,

x=x0+V*tau+delta*(1-cos(omega*tau))-(V/omega)*sin(omega*tau).
v=V*(1-cos(omega*tau))+delta*omega*sin(omega*tau).

The first positive zero of v after release is at ts=(2*pi-2*atan(delta*omega/V))/omega. For positive delta the spring force then equals 2*Fk-Fs; the next stick lasts 2*delta/V. The cycle repeats, advancing V*(ts+2*delta/V) per cycle. With delta=0 the block reaches zero velocity at isolated tangencies, with no finite-duration sticking after initial release. The analytical heat deposited is Fk*x (positive-only motion). Input work equals spring plus kinetic plus accumulated heat energy.

Three native simulations are compared against the independent piecewise closed form. Event timing, actual friction force and mode outside event neighborhoods, and energy/heat accounting are checked. Tolerances are case-specific, fixed before execution: 5e-5 absolute SI for x,v,T, 1e-5 J for energy/heat, 3e-4 N for force away from switches, no mode mismatches there. Event timing within one 0.01 s output interval. No continuous-extremum or general error guarantee. The control permits a few isolated stuck samples at tangencies. A failure is evidence to inspect, not permission to relax the criteria without justification.

Run from this directory with results/ created, omc run.mos and python analyze.py, or via the GitHub Actions request. No custom friction law or engine.
