# B12 spectral radiation

[planckBandFraction](../../Sollab/Thermo/planckBandFraction.mo) measures the fraction of total blackbody radiant exitance between two finite vacuum wavelengths. Use T in [1, 1e6] K and 1e-12 m <= lo < hi <= 1 m. The bounds limit numerical inputs. They do not assert that real surfaces are black. Multiply by Modelica.Constants.sigma*T^4 for W/m2. For a grey body also multiply by its emissivity. Apply temporal, detector or material weighting separately. For grey heat transfer use MSL BodyRadiation directly.

The integration variable hc/(lambda k T) decreases with wavelength. The implementation calculates the width directly, evaluates at most 28 eight-point panels, and splits the exponential in the Wien tail. Do not rely on relative accuracy at underflow or when subtracting nearly equal powers. At 300 K a temperature difference of 1e-12 K gives about 0.6% relative error on a 2.7e-14 W exchange. A peak per unit frequency maps to a different wavelength than the peak per unit wavelength.

## Experiments

Load [Sollab.Examples.Spectrum.Shell](../../Sollab/Examples/Spectrum.mo) for 3600 s. Pin lo=8e-6 and hi=14e-6 m. Change both together to 3e-6 and 8e-6 m. Plot T[1] and T[2], then loss[1] and loss[2]. Equal heaters raise the grey body to 326.33 K and the selective one to 355.60 K or 363.30 K. Each strip length shows 300 K/T times one metre, the relative peak wavelength of the underlying blackbody. Colour saturates at 600 K. Selective emission may peak at a band edge.

In the numerical example Spectrum.Exchange, compare P with shortcut. A reciprocal window transmits a fraction pass in the band and reflects everything else. It stores no heat. The black boundaries have unit view factor. Reversing the 600 and 300 K temperatures reverses initial power from +17.647 to -17.647 W. Using the fraction at side A alone spuriously changes its magnitude. Swap both heat capacities as well to reverse the entire trajectory. S measures total entropy gained by both bodies. The private window is an illustrative coupling, with no absorbing shield, participating medium or multiple-reflection solver.

## Native qualification

Use the workspace toolchain with OpenModelica v1.28.0-dev.2213, MSL 4.1.0, PlanarMechanics 1.7.0, Python 3.10, NumPy, SciPy, mpmath and the sibling live-pilot scene packer. Keep Python assertions enabled. Use a fresh alphanumeric build name. Run from this directory.

    python -B buildrig.py fresh
    python -B runs.py fresh base 1e-9
    python -B runs.py fresh tight 1e-11
    python -B runs.py fresh repeat 1e-11
    python -B runs.py fresh bounds 1e-11
    python -B runs.py fresh auditCold 1e-9
    python -B runs.py fresh auditTight 1e-11
    python -B limits.py fresh limits 1e-11
    python -B conventions.py fresh anchors 1e-11
    python -B conditioning.py fresh close 1e-11
    python -B visual.py fresh packets 1e-11
    python -B replay.py fresh

The original local build label is release. Ignored native artifacts are archived separately. Replay checks source bytes, effective overrides, error logs, float64 histories, independent reference integrations, and float32 scene geometry. Exact metrics in verified.json are for the pinned environment. Use verify.py fresh --record only with no baseline present. The physical suite at each tolerance has 20 accepted histories and 13 expected refusals. Tight maximum temperature error was 6.06e-8 K and energy residual 1.26e-11 J. The independent audit adds separate tests. Two packed scenes reproduce strip lengths within 3e-8 m.
