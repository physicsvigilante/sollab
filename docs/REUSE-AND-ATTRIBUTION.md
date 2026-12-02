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

## Third-Party Libraries and References

| Project | License | Role in Sollab | Attribution / Pin |
|---|---|---|---|
| **Modelica Standard Library (MSL) 4.1.0** | BSD-3-Clause | Core 1D/3D mechanics, electrical, thermal, fluid, and visualizer components | Modelica Association (`modelica/ModelicaStandardLibrary`, `4.1.0+maint.om`) |
| **PlanarMechanics 1.7.0** | BSD-3-Clause | Primary 2D multibody framework (`PlanarWorld`, `Frame`, `Body`, joints, springs, sensors, visualizers) | DLR Institute of System Dynamics and Control / Dirk Zimmer (`dzimmer/PlanarMechanics`, commit `8cfd91913caf663ee4b7918790165a266f477f95`) |
| **Roll2RollDynamics 1.1.0** | BSD-3-Clause | Reference only (not a runtime dependency); selectively consulted for visual chord-sagitta sheave clearance and `Evaluate=true` Pantelides structural-branch idioms | `nouseng/Roll2RollDynamics` (commit `fd41f94cc89e2e4a493fb01384bd3eb6ced82773`) |
| **OpenModelica (OMC / OMEdit)** | OSMC-PL 1.2 | Compiler, DAE solver, native 3D Qt Quick 3D viewer, and MCP server (external toolchain, not redistributed in this repo) | Open Source Modelica Consortium (`OpenModelica/OpenModelica`) |

No commercial libraries (e.g., DLR Cables, LTX Belts, MapleSim, SimulationX) or unverified legacy MSL 3.2 packages are adopted as dependencies.
