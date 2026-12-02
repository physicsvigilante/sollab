# Investigate a Mechanics II model

Start in the worktree root. The tested Windows environment uses OpenModelica 1.28.0-dev-2213, MSL 4.1.0, PlanarMechanics 1.7.0 (revision `8cfd91913caf663ee4b7918790165a266f477f95`), Python 3.10, OMPython 4.1.0, NumPy 2.2.6 and SciPy 1.15.3. The compiler, isolated library profile, PlanarMechanics checkout and Python executable have machine-specific locations. Check [native_toolchain.py](../../tools/native_toolchain.py) before running on another computer.

[Copy and edit the template](investigate.py). From a fresh PowerShell in the M3 worktree, run:

```powershell
& ../assessments/m3-2026-12-02/tool-env/Scripts/python.exe docs/milestone3/investigate.py ../assessments/m3-2026-12-02/finish/quickstart
```

1. Author the joints, bodies, spring, rope path, fixed length and physical guards. In a static variant release the independent position and impose zero acceleration at zero velocity. The worked [RopeRest model](../../experiments/m3-native-analysis/RopeRest.mo) has one independent motion.
2. Build the static variant once. At each hanging mass, call `operating_point`, check velocity, acceleration and taut-rope margins, then use `spectrum` and `mode_shape` on the selected eigenpair. For multiple equilibrium branches, sweep the pose seed as well as the parameter and verify each solved pose.
3. Run the dynamic apparatus from a displaced pose. Here the template generates a release variant by replacing the one static initialization equation with a specified initial height. It integrates for one second and audits that initial condition for the mechanical ledger.
4. Inspect `flat.mo` for the governing equations and each build's `*_info.json` for transformations. The MAT and equation inventory remain alongside the release model.
5. Check the solution independently. Static force balance gives tension `m_B g` and height `1 + (m_B − 2)g/16`. The rope fixes the sum of heights at 2 m and the length at `4 + π/4` m. The common speed gives effective mass `2 + m_B`, hence `ω² = 16/(2 + m_B)`. The script tests all five quantities.

[Cookbook §§7–10](../AUTHORING-COOKBOOK.md) cover contact and animation controls, branch and mode analysis, native equation inspection, and the mechanical ledger’s supported domain.
