# Exploration 01 — Electromechanical composition and native linearization

Question: Can an LLM construct a reusable physical plant from unmodified MSL components, extract its equations, reuse it in a hierarchical experiment, and obtain trustworthy dynamic analysis from OMC?

The plant uses a 2 ohm resistor, 0.5 H inductor, ideal translational EMF (3 N/A), 1 kg mass, 20 N/m spring and 1.2 N s/m damper. All initial states are zero. A separate test model drives it with 4 V. Its native energy accumulators demonstrate ordinary Modelica equations alongside component connections.

Independent equations (x=position, v=velocity, i=current, u=voltage):
- dx/dt = v
- m dv/dt = k i - c x - d v
- L di/dt = u - R i - k v

These follow from Newton and Kirchhoff laws, not from the generated equations. The energy identity is dE/dt = u i - R i^2 - d v^2, E = (m v^2 + c x^2 + L i^2)/2. The constant-drive equilibrium is i=2 A, x=0.3 m, v=0.

The script uses native instantiateModel, simulate and linearize at the zero-input, zero-state equilibrium. Independent SciPy DOP853 verifies the transient. The energy balance is checked against independently reconstructed stored energy. The native linearized state-space matrices are checked by comparing poles and complex transfer responses at specified frequencies to the hand-derived system. A sampled peak is only a sample statistic, not a certified continuous extremum.

Predeclared tolerances: 2e-6 absolute for each SI trajectory; 1e-5 J for energy residual; 1e-5 /s for pole error; 2e-5 relative for frequency response. These are numerical smoke criteria, not a universal error bound. The model is ideal and linear; no saturation, friction nonlinearity, or spatial effects are represented. We are testing capability, not qualifying all of OMC.

Run on GitHub via request.txt or locally in this directory with results/ created, omc run.mos, then python analyze.py. Outputs are saved in results/. No engine changes.
