# B1 | Fixed-inlet liquid columns

Qualified against the Milestone A baseline 04e0787.

## Physics and scope

[LiquidColumn](../../Sollab/Fluids/LiquidColumn.mo) promotes the one-flange storage law of local research B65. At a fixed inlet in a uniform tube, h is the occupied length, v its signed rate, A the constant flow section, ell the entrance inertance length and k a nonnegative exchange coefficient. Force is positive into the component.

    F = rho A [(h+ell) dv/dt + v^2/2 + k v |v|/2]
    K = rho A (h+ell) v^2/2
    F v = dK/dt + rho A k |v|^3/2

The half-square term follows by differentiation of K. At k=1 and negative v the quadratic force terms cancel while kinetic energy is still lost. Attach native MSL load elements at the flange. Gravity, viscosity, wetting and external loading are separate contributions. The wrapper [CapillaryColumn](../../Sollab/Fluids/CapillaryColumn.mo) retains its documented parameters, limits, equilibrium, outputs and flange. Internal state ownership moved to the plug. Use h0 for initialization. Direct legacy state modifiers and private component names are outside this compatibility check.

Supply a positive area and either positive entrance length or a positive seed. No extrapolation beyond dry-out, overflow, changing bore, moving inlet or contact-angle transitions. Negative wetted length triggers a refusal, not an exact contact timestamp. The wall law assumes quasi-steady fully developed flow. Numerical agreement does not validate entrance or wall models experimentally.

Native alternatives considered were MSL Translational Mass, Spring and Sources, [DynamicPipe](https://build.openmodelica.org/Documentation/Modelica.Fluid.Pipes.DynamicPipe.html) for a distributed pipe and [ThermofluidStream](https://build.openmodelica.org/Documentation/ThermofluidStream.Processes.StaticHead.html) for network head. These abstractions remain useful in their own domains. No inspected substitute directly supplied this moving plug energy law with the required flange. No external package was installed.

## Tests and interpretation

[Checks](Checks.mo) uses native forces and a gravity spring. The 19 [checks](metrics.json) comprise 16 positive cases and 3 deliberate refusals. Horizontal uptake with k=1, ell=0 and zero initial speed reduces to z''+b z'=2C for z=h^2, b=8 mu/(rho r^2), C=2 sigma/(rho r). At 0.1 Pa s the additional 10 to 40 mm travel time is 14.9655 times the initial interval. It tends to 3 without wall viscosity. At 30 degrees from horizontal the equilibrium is twice the vertical value. Loaded, free, receding, reversal and inviscid peak tests exercise sign conventions. The sealed tube's 9 s endpoint was still 0.332 Pa off balance in the first case. At 18 s all three residuals are below 0.000015 Pa. Matched peaks hide a 0.977 mm first trough gap.

[AnnularCapillary](AnnularCapillary.mo) adapts the workspace Irodov 2.169 experiment using the new flange and the same MSL spring, force sources and passive section drawing. The two wet strips represent one column. For outer radius 1 mm, gap d, equal wetting and sigma=0.073 N/m, H=2 sigma/(rho g d). The smaller gap supplies stronger suction but also stronger damping. For entrance length d and pickup 1, the narrower gap leads at 5 ms, trails at 100 ms and leads at 500 ms. Both columns rise. [Crossing evidence](crossings.json) uses two DASSL output intervals and independent Radau integration with annular mobility obtained by velocity-profile quadrature. The early crossover moves from 17.69 to 20.01 ms when ell/d varies from 0.5 to 2. Only gaps of 0.25 and 0.35 mm were qualified. The direct annular resistance formula loses precision near closure.

Independent reviews covered energy accounting, limiting cases, saved MAT checks, replay races and crossing interpretation. A parameter function now checks initial inertia before solver division. The original negative-pickup diagnostic is preserved. Milestone A's 29 cases plus three refusals passed in experiments/thermal-a/results/B1/regression. The isolated 0.6 browser accepted all seven Rise controls with no generation change, giving 75, 37.5 and 62.5 mm at 60 s.

## Reproduction

From this directory in the original workspace run the following with a new build name. The existing toolchain uses the sibling sollab-tools installation and m1-native PlanarMechanics path. The two additional experiment models are bundled in [fixtures](fixtures). Generated results and local source manifests remain in the ignored results directory.

    python -B build_b1.py repeat
    python -B verify_b1.py repeat pass1
    python -B crossings.py repeat reversal

See [comparison replay](../replay/README.md) for the annular, piston and fog experiments.
