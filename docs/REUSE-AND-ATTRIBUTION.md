# Licensing, Reuse, and Third-Party Attribution

## Sollab License

Sollab is licensed under the **BSD 3-Clause License** (see [`../LICENSE`](../LICENSE)).

All Sollab Modelica packages and models are designed to be ordinary, independently usable Modelica code compatible with the Modelica Standard Library (MSL 4.1.0) and OpenModelica.

## Reuse from `mech_sb`

The owner of both `physicsvigilante/sollab` and `physicsvigilante/mech_sb` approved (2026-12-01) reusing relevant mathematical formulations and benchmark specifications from `mech_sb` (pinned reference commit `6a677d8bfd2b0785b39efb36ad414145045e949d`) in Sollab, subject to respecting all third-party rights.

- **What is reused:** Planar tangent invariants (`local_geometry.py`), smooth wrap-angle and tangency-cancellation/virtual-work identities (`_planar_string_producer.py`, `planar_string_routes.py`), rolling contact admissibility diagnostics (`planar_rolling_contacts.py`), and independent analytical benchmark specifications (`tests/`).
- **What is not embedded:** no `mech_sb` solver, symbolic reducer, automatic route-search engine, JSON snapshot DSL or web display stack is part of the native Sollab runtime. OpenModelica and `PlanarMechanics` provide the simulation, composition and visualization foundation.
- **Optional direct use (outside the runtime):** an author's phase driver may call the pinned `mech_sb` numeric kernel `physics_sandbox.solve_constraint_activation_impulse` (commit `8ba3886`) to compute an instantaneous constrained velocity jump at a phase boundary, or run a matching `mech_sb` scene as an independent oracle (cookbook §12). This is an optional analysis dependency, not a Modelica library dependency, and the same kernel must not serve as both runtime jump and sole oracle.
- **Provenance rule:** Express transferred mathematics cleanly in native Modelica and cite the source `mech_sb` module and benchmark specification in comments or test documentation.

## Sibling Projects

None of the five owner sibling repositories (`physicsvigilante/{physlab, sim_fl, sim_heat, new_therm, sim_waves}`) carry a `LICENSE` file. On **2026-12-03**, the repository owner (as sole copyright holder of all five repositories and Sollab) granted explicit permission to reuse code, components, and scientific methods from both public and private sibling repositories in public Sollab under Sollab's **BSD 3-Clause License**, excluding all private textbook content, problem corpora, and sensitive data.

| Item in Sollab | Source Repository | Source Path & Commit | Reuse Form & Notes |
|---|---|---|---|
| [`Sollab/Thermo/IdealGasCylinder.mo`](../Sollab/Thermo/IdealGasCylinder.mo) | `physicsvigilante/physlab` (public) | `physlab/pack/PhysLab/Pack/IdealGasCylinder.mo` (`991c4d0eb2d5a28ac0d806ed586ebd84b787c534`) | Copied with attribution; namespace changed to `Sollab.Thermo`. Owner BSD-3 grant (2026-12-03). |
| [`Sollab/Thermo/PhaseChangeBody.mo`](../Sollab/Thermo/PhaseChangeBody.mo) | `physicsvigilante/physlab` (public) | `physlab/pack/PhysLab/Pack/PhaseChangeBody.mo` (`991c4d0eb2d5a28ac0d806ed586ebd84b787c534`) | Copied with attribution; namespace changed to `Sollab.Thermo` and applied event-free `f_liq` saturation in `[0, 1]` per `physlab` `docs/m_next_3/phase2/zu_proto/PROTO_ZU_REPORT.md`. Owner BSD-3 grant (2026-12-03). |
| Array expansion, subscripted connections & event-split quadrature in [`tools/sollab_analysis.py`](../tools/sollab_analysis.py) | `physicsvigilante/physlab` (public) | `physlab/ledger.py` (`_instances`, `_groups`, `stieltjes_split`, `991c4d0eb2d5a28ac0d806ed586ebd84b787c534`) | Adapted patterns for OMC component arrays, `for`-loop connections, and event-split Stieltjes quadrature. Owner BSD-3 grant (2026-12-03). |
| Verified MSL 4.1.0 fluid/thermal runtime traps in [`docs/AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md) §17 | `physicsvigilante/physlab` (public) | `docs/r1a_runtime_findings.md` (`991c4d0eb2d5a28ac0d806ed586ebd84b787c534`) | Distilled empirical MSL 4.1.0 findings (`final tapT=1`, `hTank`/`lambda`/`nu`, `SimpleAir.setState_psX` bug), scrubbed of host paths and private identifiers. Owner BSD-3 grant (2026-12-03). |
| Two-bath phase-change wall oracle in [`experiments/waves-thermo/verify.py`](../experiments/waves-thermo/verify.py) | `physicsvigilante/sim_heat` (public) | `docs/JEE_PHASE_WALL.md` (`ac5f643cbda87e53e0e675d2ff7c392b73c62659`) | Independent analytical benchmark specification (nominal & perturbed two-bath depletion). |
| External continuum wave oracle in [`experiments/waves-thermo/verify.py`](../experiments/waves-thermo/verify.py) | `physicsvigilante/sim_waves` (public) | `engine/simwaves/` (`7244bb6fa984c441d9fbcdcbf2954e99c44b5efb`) | Invoked externally from local clone for two-segment junction-node verification; not vendored in Sollab. |
| [`Sollab/Fluids/SubmergedBody1D.mo`](../Sollab/Fluids/SubmergedBody1D.mo) & [`experiments/buoyancy/verify.py`](../experiments/buoyancy/verify.py) | `physicsvigilante/sim_fl` (private; owner reuse approved) | `experiments/simfl_core/SimFL.mo` (`DynamicSubmergedPrism`, L239–270), `experiments/quantity_buoyancy/{PlanarTether.mo, AcceleratingHydrostatics.mo}`, and `experiments/simfl_core/tests/test_g2a_native.py` (`b07f4768eb56194b086c213ea1940ff851c485d0`) | Fresh MSL-flange implementation built on `DynamicSubmergedPrism`'s flange contract and `PlanarTether`'s effective-field contract $\mathbf{e}=(-a_x,-g-a_z)$, with clamped immersion $[0,h]$, fail-closed guards, and `sim_fl` exact rational benchmarks as oracle. Owner BSD-3 grant (2026-12-03). |

## Third-Party Libraries and References

| Project | License | Role in Sollab | Attribution / Pin |
|---|---|---|---|
| **Modelica Standard Library (MSL) 4.1.0** | BSD-3-Clause | Core 1D/3D mechanics, electrical, thermal, fluid, and visualizer components | Modelica Association (`modelica/ModelicaStandardLibrary`, `4.1.0+maint.om`) |
| **PlanarMechanics 1.7.0** | BSD-3-Clause | Primary 2D multibody framework (`PlanarWorld`, `Frame`, `Body`, joints, springs, sensors, visualizers) | DLR Institute of System Dynamics and Control / Dirk Zimmer (`dzimmer/PlanarMechanics`, commit `8cfd91913caf663ee4b7918790165a266f477f95`) |
| **Roll2RollDynamics 1.1.0** | BSD-3-Clause | Reference only (not a runtime dependency); selectively consulted for visual chord-sagitta sheave clearance and `Evaluate=true` Pantelides structural-branch idioms | `nouseng/Roll2RollDynamics` (commit `fd41f94cc89e2e4a493fb01384bd3eb6ced82773`) |
| **OpenModelica (OMC / OMEdit)** | OSMC-PL 1.2 | Compiler, DAE solver, native 3D Qt Quick 3D viewer, and MCP server (external toolchain, not redistributed in this repo) | Open Source Modelica Consortium (`OpenModelica/OpenModelica`) |

No commercial libraries (e.g., DLR Cables, LTX Belts, MapleSim, SimulationX) or unverified legacy MSL 3.2 packages are adopted as dependencies.
