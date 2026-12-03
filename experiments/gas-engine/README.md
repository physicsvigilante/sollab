# Gas-Driven Slider-Crank Heat Engine (`GasEngine`)

Multi-domain thermodynamic-to-mechanical heat engine composing a `PlanarMechanics` slider-crank with flywheel (`Inertia`) and viscous shaft load (`Damper`), driven by `Sollab.Thermo.IdealGasCylinder` alternately coupled to hot (`T_h = 600 K`) and cold (`T_c = 300 K`) `FixedTemperature` baths through two crank-angle-gated MSL `Convection` components.

Run the suite:

```bash
python experiments/gas-engine/verify.py
```

| Check | Result / Relation |
|---|---|
| Slider-crank kinematics & branch | Matches closed-form open branch $x(\theta) = r\cos\theta + \sqrt{l^2 - r^2\sin^2\theta}$ and $\dot{x}(\theta,\omega)$ to `< 1e-12 m` / `< 1e-10 m/s`; seeded via explicit open-branch `start` values and asserted `rail.s > r_crank * cos(crank.phi)` |
| Top-level `(theta0, omega0)` seeding hook | Plain parameters `theta0`, `omega0` accept warm `-override` seeds across all four quadrants without recompilation |
| Periodic steady-state cycle | Self-sustains continuous rotation; per-cycle $W_{\text{load}}$, $\oint p\,dV$, and $Q_{\text{in}} - Q_{\text{out}}$ agree to `< 1e-3` rel; efficiency obeys $0 < \eta < \eta_{\text{ideal}} < \eta_{\text{Carnot}} = 1 - T_c/T_h$, where $\eta_{\text{ideal}} = (1 - T_c/T_h) / \big(1 + (1 - T_c/T_h)/((\gamma-1)\ln r_V)\big)$ is the unregenerated isothermal–isochoric Stirling estimate |
| Multi-domain `energy_ledger` & 2nd law | `energy_ledger` closes mechanical kinetic + gas $(U + p_{\text{amb}} V)$ + shaft load heat − bath work to `< 1e-6` rel with only the two `Convection.Gc` gate equations and branch assertion audited; local continuous & per-cycle entropy checks ($S_{\text{gen,cycle}} = Q_{\text{out}}/T_c - Q_{\text{in}}/T_h > 0$) pass, and a swapped-bath negative control violates Clausius |
