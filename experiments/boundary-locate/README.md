# Domain-Agnostic Boundary Location (`native_run.locate`)

Demonstrates scalar boundary bisection (`native_run.locate`) and spectral stability classification (`native_run.spectral_point`, `is_stable`, `is_unstable`) across three physical domains, plus multi-point closed-form formula conformance.

Run the suite:

```bash
python experiments/boundary-locate/verify.py
```

| Domain / Case | Criterion | Analytic boundary | Conformance check |
|---|---|---|---|
| Mechanics — [`ArmCart.mo`](../investigation-armcart/ArmCart.mo) | Simulation stop reason (`Sticking refused...` vs hold) | $F_{\min}(\mu_s) = -\frac{40\mu_s}{4 - 3\mu_s}$ | 5 values $\mu_s \in \{0.2, 0.4, 0.6, 0.8, 1.0\}$ located to $\le 10^{-4}\text{ N}$ |
| 4-domain electromechanical hoist — [`DCMotorInclineHoist.mo`](../multidomain/DCMotorInclineHoist.mo) | Simulation steady velocity sign (`rail.v[-1] > 0` vs `< 0`) | $m_{\text{stall}} = \frac{k_e (V_a / R_a)(N_{\text{gear}}/r_{\text{drum}})}{g\sin\theta} = 81.549439\text{ kg}$ | Located from $[20, 140]\text{ kg}$ to $\le 10^{-3}\text{ kg}$ |
| Coupled EM oscillator — [`CoupledEMOscillator.mo`](../multidomain/CoupledEMOscillator.mo) ($c_m = 2\text{ N}\cdot\text{s/m}$) | Spectral stability (`max Re λ > 0` vs `< 0`, zero time simulation) | Hopf onset $R^*(B) = -\frac{L_c\kappa}{\gamma_m} = -\frac{(B\ell)^2}{c_m}$ for $\kappa < \gamma_m^2$, crossing at $\pm i\omega$ | 5 values $B \in \{0.2, 0.4, 0.6, 0.8, 0.9\}\text{ T}$ located to $\le 10^{-6}\;\Omega$ |
