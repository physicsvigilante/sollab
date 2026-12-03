# Waves & Thermodynamics Regression Fixtures

Native Modelica regression fixtures qualifying `Sollab.Thermo.IdealGasCylinder`, `Sollab.Thermo.PhaseChangeBody`, array-aware `energy_ledger` support (`dims`, `for`-loop connects, `each` modifiers), and 1-D lumped continuum chains with an external `sim_waves` SymPy oracle cross-check.

Run the suite:

```bash
python experiments/waves-thermo/verify.py
```

| Case | What it qualifies | Key numbers |
|---|---|---|
| [`GasProcesses.mo`](GasProcesses.mo) | `Sollab.Thermo.IdealGasCylinder` (reused from `physlab`) across isochoric, isobaric, adiabatic, and isothermal boundaries; monatomic ($\gamma=5/3$) & diatomic ($\gamma=7/5$); ambient-work ledger store $U + p_{\text{amb}}V$ + negative control omitting $p_{\text{amb}}V$ | Isochoric $\max\lvert T-T_{\text{ana}}\rvert < 10^{-8}\text{ K}$; adiabatic $pV^\gamma$ conserved to $10^{-8}$ rel; isothermal $pV=nRT_0$ to $10^{-9}$ rel; omitting $p_{\text{amb}}V$ fails closure by exact $p_{\text{amb}}\Delta V \approx 107.1\text{ J}$ |
| [`PhaseChangeWall.mo`](PhaseChangeWall.mo) | `Sollab.Thermo.PhaseChangeBody` (reused from `physlab` + event-free `f_liq` saturation fix), enthalpy store $H$, coupled two-bath wall cross-checked against `sim_heat/docs/JEE_PHASE_WALL.md` in both depletion regimes | Single melt plateau at `273.15 K` (`10.5–177.5 s`, zero `LOG_ASSERT`); two-bath nominal `120 W` until `750 s`, `114.107 kJ` & `-57.126 W` at `1000 s`; perturbed `0.20 kg` ice gives `321.718 K` / `301.543 K` & `102.575 kJ` (ledger $< 10^{-5}\text{ J}$) |
| [`LumpedString.mo`](LumpedString.mo) | Array-aware `energy_ledger` (`Mass[N]`/`Spring`, `Resistor[2]`/`HeatCapacitor[2]` + unlisted-array & missing-element negative controls), half-mass free end, matched damper $Z_0=\sqrt{T\mu}$, $O(1/N^2)$ convergence, `TwoSegmentString` vs external `sim_waves` SymPy engine | Exact discrete modes ($<10^{-7}\text{ rad/s}$), $4.0\times$ $O(1/N^2)$ error drop, $>99\%$ pulse absorption at $Z_0 = 1.0\text{ N}\cdot\text{s/m}$, junction-node mode converges to `sim_waves` exact `100.0 Hz` with $\lvert u_J\rvert/\max\lvert u\rvert < 10^{-10}$ |

The `sim_waves` cross-check is optional. `verify.py` looks for a local clone of `physicsvigilante/sim_waves` beside this repository (`../sim_waves/engine`) or at `SOLLAB_SIM_WAVES_ENGINE`; without one it prints `[SKIP]` and checks the junction-node mode against the closed form f = c/(2L) instead.
