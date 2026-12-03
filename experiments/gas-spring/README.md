# Rüchardt Thermal–Mechanical Oscillator (`GasSpring`)

Thermal–mechanical spectral and time-domain investigation composing a `PlanarMechanics` piston (`M = 2 kg` under gravity) on `Sollab.Thermo.IdealGasCylinder` with a `ThermalConductor(G)` heat leak to a `FixedTemperature(T0)` bath.

Run the suite:

```bash
python experiments/gas-spring/verify.py
```

| Check | Result / Relation |
|---|---|
| Linearized cubic polynomial | $\lambda^3 + \frac{1}{\tau}\lambda^2 + \omega_{\text{ad}}^2\lambda + \frac{\omega_{\text{iso}}^2}{\tau} = 0$ ($\omega_{\text{ad}}^2 = \gamma p_0 A^2/(M V_0)$, $\omega_{\text{iso}}^2 = p_0 A^2/(M V_0)$, $\tau = n C_v / G$); matches native `spectral_point` across 7 values of $G$ to `< 1e-8` rel |
| Adiabatic & isothermal limits | $G \to 0 \Rightarrow \omega \to \omega_{\text{ad}}$, $G \to \infty \Rightarrow \omega \to \omega_{\text{iso}}$; Rüchardt ratio $(\omega_{\text{ad}}/\omega_{\text{iso}})^2$ recovers $\gamma = 5/3$ and $7/5$ to `< 1e-8` rel |
| Thermal-relaxation damping peak | Closed form $G^* = n C_v \omega_{\text{iso}} \gamma^{3/4}$, $\zeta_{\max} = (\sqrt{\gamma}-1)/2$, $\omega_n \tau = \gamma^{-1/2} \sim O(1)$; independently located by `native_run.locate` on finite-difference $d\zeta/dG$ of `spectral_point` to `< 1e-4 W/K` |
| Time-domain closure & 2nd law | `energy_ledger` closes kinetic + gravity + gas $(U + p_{\text{amb}} V)$ − bath work with 0 audited equations; local Second-Law check $S_{\text{gen}} = \Delta S_{\text{gas}} - Q_{\text{bath}}/T_0 \ge 0$ passes, and a sign-flipped heat-path control violates it |
