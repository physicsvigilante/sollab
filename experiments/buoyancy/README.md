# Buoyancy & Hydrostatics Qualification (`Sollab.Fluids.SubmergedBody1D`)

Qualifies `Sollab.Fluids.SubmergedBody1D` on standard MSL translational flanges (`bottom`, `top`) with clamped immersion $[0, h]$, fail-closed floor/emergence guards, accelerating-frame effective gravity $\mathbf{e} = (-a_x, -g - a_z)$, and a $C^1$ buoyant potential role in `energy_ledger`.

Run the suite:

```bash
python experiments/buoyancy/verify.py
```

| Case | What it qualifies | Key numbers |
|---|---|---|
| `FreeHeave` (wide reservoir, `A_tank = 0`) | Flotation equilibrium, harmonic heave $\omega^2 = \rho_f g A / m$, `operating_point`/`spectrum`, ledger closure | $d_{\text{eq}} = 3/20 = 0.15\text{ m}$, $z_{\text{eq}} = 0.35\text{ m}$, $\omega = \sqrt{200/3}\text{ rad/s}$, ledger $< 10^{-7}\text{ J}$ |
| `FreeHeave` (finite tank, `sim_fl` System 2A) | Finite-tank free-surface rise $\lambda = 1 - A/A_{\text{tank}} = 4/5$, exact rational benchmark | $z_{\text{eq}} = 19/50 = 0.38\text{ m}$, $z_{\text{surf}} = 0.53\text{ m}$, $\omega = \sqrt{500/6}\text{ rad/s}$, matches $0.38 + 0.04\cos(\omega t)$ to $< 10^{-7}\text{ m}$ |
| `ClampedCrossing` (`guardEmergence = false`) | Clamped immersion $[0, h]$ across emerged ($d=0$), floating, and fully submerged ($d=h$) regimes | Smooth $C^1$ potential closure across all 3 regimes, ledger $< 10^{-6}\text{ J}$ |
| `FreeHeave` (`a_z = 2.5`) & `TetheredSubmerged` (`a_x = 7.5`) | Effective field $\mathbf{e} = (-a_x, -g - a_z)$ (`sim_fl` `PlanarTether` contract) | Vertical elevator shifts $\omega^2 = 500/6$ with invariant $d_{\text{eq}}=0.15\text{ m}$; 3-4-5 oblique tether gives $g_{\text{eff}} = 12.5$, $\tan\alpha = 3/4$, $T = 100.0\text{ N}$ exact |
| `SpringCoupledHeave` | Acausal MSL flange composition (`body.top` + `Spring`) | $\omega = 10.0\text{ rad/s}$, 0 audited equations, ledger $< 10^{-7}\text{ J}$ |
| Negative controls | Floor guard, emergence guard, omitted buoyancy potential | Floor hit & emergence refused fail-closed; zeroed `body.draft` fails ledger closure |
