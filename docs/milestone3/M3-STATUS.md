# Milestone 3 — Native scientific and equation investigation: status

Branch `lab/m3-native-analysis` (builds on Phase 2B, `lab/m2-phase2b`). Coordinator: Opus 5.5.
Implementation and investigation: Astra GPT-6.2. The work proceeded native first, then
existing tools, then the smallest missing layer.

## Capabilities delivered

| Area | Route | Author effort per investigation | Evidence |
|---|---|---|---|
| Governing equations | Native: `instantiateModel`, `dumpXMLDAE` (+MathML), `-d=infoXmlOperations` / `*_info.json`, OMEdit transformations browser | 1 call or flag | Cookbook §9; batch 1 |
| Symbolic analysis | Small systems: native residual → plain SymPy. Supported families: mech_sb as an independent derivation tool. Otherwise: energy method by hand | 1 script, or an independent derivation | §9; batches 1 and 3; mech_sb study |
| Equilibrium | Native initialization: one `der(v)=0` per independent DOF, positions released, rope length prescribed | A few Modelica lines | §8 Recipe A; T1/T2/T3, bistable lift, hinged rod |
| Normal modes and stability | `--generateSymbolicLinearization` via OMPython; full-A eigenanalysis; zero-mode interpretation | `tools/sollab_analysis.py`: `operating_point`, `spectrum`, `mode_shape` | §8; frequencies verified against independent derivations to ≤ 5e-8 rad/s |
| Parameter dependence | One compiled model with `setParameters`; seed tables for branches; re-initialized two-sided branch derivatives (IDA sensitivities only for trajectories) | §8 Recipe B | Bistable branch derivative O(h²); pendulum bifurcation |
| Energy, power and heat | `energy_ledger` on native results plus the model instance; fails closed on unsupported classes | 0 ledger equations in the model; 1 call | §10; CS1a, CS2, wedge closure ≤ 1.8e-7 J |

The helper `tools/sollab_analysis.py` is about 260 lines over OMPython, NumPy and SciPy: no new
solver, parser or eigensolver. Effort reductions measured: bistable investigation 97 → 56 lines;
wedge 50 → 26; energy bookkeeping 5 ledger equations plus a calorimeter → 0.

## Decisions taken
- No integration layer between mech_sb and Sollab, no importer of OMC-exported equations, and
  no Modelica emitter. mech_sb is an independent oracle for supported families.
- Two-engine comparisons check pose, rope length, tensions and reactions, not only
  frequencies.
- Automatic symbolic reduced M/K for rigid-body + rope assemblies is an **accepted gap**.
  Numbers come from native tools; teaching formulas come from an energy derivation.

## Known limits
- Linearization is unsafe near guards (derivative samples can cross them) and across
  friction/contact modes. Use nonlinear simulation there.
- Native IDA sensitivities do not give equilibrium-branch derivatives.
- `energy_ledger` cannot see custom top-level equations that do work. MSL `Brake` is not yet
  allow-listed. Heat accuracy depends on the output grid.
- `Modelica_LinearSystems2` (LAPACK resolution), CasADi import, OMSens (not shipped; needs
  Python ≥ 3.12) and PyFMI (no Windows wheel) were not usable on this toolchain. Their
  functions are covered by the routes above.

## Suggested next steps
1. Exercise the cookbook and helper end-to-end on real Mechanics II problems. This measures
   practical authorability and the remaining LLM effort.
2. Small hygiene items when convenient:
   - allow-list `Brake` in the ledger;
   - add `noEvent` to `SpringView`;
   - retire hand-written ledgers and calorimeters from new examples.
3. Milestone 4 candidate with demonstrated need: an inertial-pulley / wound-drum rope
   (per-segment tension), which is the established `PlanarRope` limitation.
4. Merge `lab/m3-native-analysis` into `main` after Phase 2B is merged, optionally after a
   focused Pro review of cookbook §8–10 and the helper.
