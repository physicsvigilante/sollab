# Cross-Domain Discrete Chains, Dispersion, Band Gaps & Acoustic Columns

Cross-domain modal and time-domain verification showing that Sollab's native `spectral_point`, `native_run.locate`, and array-aware `energy_ledger` treat mechanical (`Mass`/`Spring`), electrical (`Inductor`/`Capacitor`), and lumped acoustic air-column chains as the same mathematical operators, and recover periodic-medium band structure.

Run the suite:

```bash
python experiments/chains-dispersion/verify.py
```

### Force–Voltage Analogue Mapping

| Mechanical (`Translational`) | Electrical (`Analog`) | Acoustic Air Column (slab $\Delta x = L/N$) |
|---|---|---|
| Displacement $x_i$ | Charge $q_i = \int I_i\,dt$ | Slab displacement $u_i$ |
| Velocity $v_i = \dot{x}_i$ | Current $I_i$ | Particle velocity $\dot{u}_i$ |
| Spring force $F_j$ | Node voltage $V_j$ | Gauge pressure force $A\Delta p_j$ |
| Mass $m$ | Inductance $L$ | Slab mass $\rho A\Delta x$ |
| Compliance $1/k$ | Capacitance $C$ | Adiabatic compliance $\Delta x / (\gamma p_0 A)$ |
| Fixed wall ($v = 0$) | **Open circuit** ($I = 0$) at terminal capacitor | **Closed pipe cap** ($u = 0$) |
| Free end ($F = 0$) | **Short circuit to Ground** ($V = 0$) at terminal inductor | **Open pipe mouth** ($\Delta p = 0$, half-mass end slab) |
| Matched damper $Z_0 = \sqrt{mk}$ | Matched resistor $Z_0 = \sqrt{L/C}$ | Specific impedance $\rho c A$ |

### Checks Included

1. **Exact mechanical ↔ electrical analogues (`Chains.mo`):** Fixed–fixed mechanical ↔ open–open LC (plus the single neutral conserved-charge DC mode on the isolated capacitive island) and fixed–free mechanical ↔ open–shorted LC match to `< 1e-12` relative.
2. **Monatomic ring dispersion (`Chains.MonatomicRing`):** All $N - 1$ nonzero modes match $\omega(q_j) = 2\sqrt{k/m}|\sin(q_j a/2)|$ to `< 1e-12`, hitting exact cutoff $2\sqrt{k/m}$ at $q = \pi/a$ and converging as $O(1/N^2)$ to $c_s = a\sqrt{k/m}$ in the long-wave limit ($N = 8, 16, 32$).
3. **Diatomic ring band gap (`Chains.DiatomicRing`):** Recovers acoustic and optical branches with zero native modes inside $(\sqrt{2k/m_2}, \sqrt{2k/m_1})$, demonstrates the one-sided unsigned-gap boundary caveat around $m_2/m_1 = 1$, and uses `native_run.locate` both on the one-sided threshold `gap <= eps` and on the eigenvector-tagged signed sublattice splitting $\omega_{\text{sub1}} - \omega_{\text{sub2}}$ to bracket $m_2/m_1 = 1$.
4. **Acoustic air columns (`AcousticColumn.mo`):** Recipe fixture recovering closed–closed, open–open ($f_n = nc/2L$), and closed–open ($f_n = (2n-1)c/4L$) harmonics plus $c(T) = \sqrt{\gamma R T / M_{\text{mol}}}$ scaling via warm `T` sweeps.
5. **Matched LC ladder pulse (`Chains.LCLadderPulse`):** Time-domain pulse absorbed (`>99%`, continuum impedance approximation on a dispersive lattice) at $R = Z_0 = \sqrt{L/C}$ across `N_cells = 32` full symmetric T-sections while closing `energy_ledger` across `Inductor[33]` and `Capacitor[32]` arrays to `< 1e-6 J`.
