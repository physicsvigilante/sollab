# Multi-Domain Regression Fixtures

Compact native MSL 4.1.0 + `PlanarMechanics` multi-domain regression fixtures verifying `tools/sollab_analysis.py`'s role-based `energy_ledger` (`ENERGY_ROLES`), `operating_point` / `spectrum`, and `tools/native_run.py` across mechanical, electrical, and thermal domains.

Run the suite (all six fixtures plus positive and negative ledger controls):

```bash
python experiments/multidomain/verify.py
```

| Case | What it qualifies | Key numbers |
|---|---|---|
| [`RodResistor.mo`](RodResistor.mo) | `TranslationalEMF` transducer, `Resistor(useHeatPort=true)` + `HeatCapacitor` store (zero double-counting), warm `R`/`B`/`v0` override sweep | $\tau = mR/(BL)^2 = 2.777778\text{ s}$, $\lambda = -0.36\text{ s}^{-1}$, $\max\lvert v-v_{\text{ana}}\rvert < 10^{-8}\text{ m/s}$, $Q_{\text{th}} \to 4.0\text{ J}$, ledger closure $< 10^{-7}\text{ J}$ |
| [`RodCapacitor.mo`](RodCapacitor.mo), [`RodCapacitorNoR.mo`](RodCapacitorNoR.mo) | `Capacitor` store, electromechanical momentum invariant $mv + BLCv_C = mv_0$, singular $R\to 0$ sweep (`0.5` to `5e-4 Ω`), literal $R=0$ & resistor-free inconsistent-init refusals | $v_f = 2.325581\text{ m/s}$, $E_C = 0.97350\text{ J}$, $Q = 1.67442\text{ J}$ ($E_C/Q = m/(m+B^2L^2C)$), $\max\lvert p_{\text{em}} - mv_0\rvert < 10^{-9}\text{ N}\cdot\text{s}$, ledger closure $< 10^{-6}\text{ J}$ |
| [`SwitchedRL.mo`](SwitchedRL.mo) | `Inductor` store, `ConstantVoltage` source (`-v*i`), `IdealTwoWaySwitch` topology change (`Ron=Goff=0` vs defaults `1e-5`), event-side continuity | $I(t_1) = 4.661219\text{ A}$ continuous across $t_1=0.3\text{ s}$, $v_L$ jumps $+2.67756 \to -3.72898\text{ V}$, $Q_{\text{sw}} = 0$ (ideal) vs $6.03\times 10^{-3}\text{ J}$ (defaults), ledger closure $< 10^{-4}\text{ J}$ |
| [`CompositeWall.mo`](CompositeWall.mo) | Pure thermal chain (`FixedTemperature` sources via `-port.Q_flow`, `ThermalConductor` passive conduits, `HeatCapacitor` store, `HeatFlowSensor`), `SI.Temperature` scaling | $\tau = 100\text{ s}$, $T_{\text{ss}} = 340\text{ K}$, $Q_{\text{ss}} = 40\text{ W}$, $\Delta U_{\text{th}} = 20{,}000\text{ J}$, ledger closure $4.35\times 10^{-4}\text{ J}$ ($2.2\times 10^{-8}$ rel) at `dt = 0.05 s, tol = 1e-12` |
| [`CoupledEMOscillator.mo`](CoupledEMOscillator.mo) | 4-store electromechanical resonator (`Mass` + `Spring` + `Inductor` + `Capacitor`), normal-mode splitting $\omega_+ - \omega_- = B\ell/\sqrt{mL_c}$, beating, resonant/detuned damping-sum invariant | 5-point $B$-sweep matches quartic roots ($<10^{-8}$), $>99\%$ beat transfer at $T_{\text{beat}}/2 = 2\pi\text{ s}$, $\sigma_- + \sigma_+ = R/(2L_c) = 0.4\text{ s}^{-1}$, ledger closure $< 10^{-6}\text{ J}$ |
| [`DCMotorInclineHoist.mo`](DCMotorInclineHoist.mo) | 4-domain assembly (`ConstantVoltage` + `Resistor` + `Inductor` + `RotationalEMF` + `Inertia` + `IdealGear` + `IdealGearR2T` + `PlanarMechanics` incline `Body`), stall eigenvalues, `native_run.bracket` | $m_{\text{stall}} = 81.549439\text{ kg}$ bracketed to $\pm 10^{-3}\text{ kg}$, 5-load speed/current sweep ($<10^{-7}$), 4-domain ledger closure $9.96\times 10^{-5}\text{ J}$ on $W_{\text{elec}} = 744.84\text{ J}$ |
