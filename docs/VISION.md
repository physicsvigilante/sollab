# Sollab — Approved Vision & Development Direction

Owner-approved direction (initial vision 2026-12-01, PR #1 `3ed114d`; consolidated three-reviewer roadmap approved 2026-12-01).

The [capability inventory](CAPABILITIES.md) records implemented regimes, evidence and limits.

> Sollab is an open-source (BSD-3-Clause) enhancement ecosystem for Modelica and OpenModelica, designed to enable scientifically reliable, composable, interactive and LLM-authorable physics investigations, initially focused on JEE-level physics. It maximizes reuse of existing libraries and native OpenModelica capabilities while minimizing custom infrastructure and recurring LLM work.

JEE physics is the initial proving ground, not a ceiling on physics or the Modelica language.

## Core Principles

- **Reuse before building:** Default to MSL 4.1.0 and `PlanarMechanics 1.7.0`. Introduce custom Modelica components only for demonstrated, recurring gaps (such as ideal planar routed ropes).
- **Extend rather than replace:** Native Modelica equations, connectors, compilation, DAE index reduction, solvers, and analysis tools (`instantiateModel`, `linearize`, OMEdit transformation browser) remain the foundation. No new solver, compiler, mandatory JSON authoring grammar, or custom frontend.
- **Native desktop presentation:** Use native **OMEdit** (manual first **Simulate with Animation**, manual camera/playback, fast camera-preserving MCP `resimulate` for parameter sweeps). Track A desktop UI automation and alternative web viewers (`06`–`08`, `jsxgraph-omc-*`, `native-preview`) are preserved as archived exploratory evidence, not active defaults.
- **Minimize recurring LLM work:** Author ordinary `.mo` source directly (2-call MCP path: `createClass` + `setSourceCode`), reuse shared Modelica components and visualizers, and follow [`AUTHORING-COOKBOOK.md`](AUTHORING-COOKBOOK.md).
- **Scientific correctness first:** Fail-closed on violated assumptions (`assert(false)` by default, with optional explicit `terminate()` boundary-stop mode). Distinguish compilation, numerical residual, geometric validity, and visual rendering.
- **Standard Modelica portability:** Every Sollab component and example must remain ordinary Modelica usable outside Sollab and without MCP tooling.

## Active Runtime Matrix

| Environment | OpenModelica Version | Libraries | Primary Role |
|---|---|---|---|
| **Active Desktop Runtime (Windows)** | Isolated `v1.28.0-dev.2213+gc3316fef06.cmake` (port `3001`, Qt Quick 3D) | MSL `4.1.0+maint.om`, `PlanarMechanics 1.7.0` (`8cfd9191`) | Interactive OMEdit authoring, native 3D animation, camera-preserving MCP `resimulate`, model development |
| **Headless CI Runtime (Linux Docker)** | Official `1.27.1` image (digest-pinned) | MSL `4.1.0` | Reproducible headless offline regression experiments (`experiments/01`–`05`, `smoke`) |

## Approved Roadmap & Package Layout

Planned standard Modelica package layout (`Sollab/`): `Sollab.Geometry`, `Sollab.Ropes`, `Sollab.Visualizers`, `Sollab.Examples`.

1. **Milestone 0 — Baseline Cleanup & Governance:** BSD-3-Clause `LICENSE`, `mech_sb` attribution policy, fix verified example defects (`SollabCylinderPlank` finite-plank exit, `WeightView`/`mass1Box` gaps), consolidate docs + `AUTHORING-COOKBOOK.md`, archive exploratory UIA/web paths, file minimal upstream OMC `der(atan2)` bug report ([OpenModelica#18553](https://github.com/OpenModelica/OpenModelica/issues/18553)).
2. **Milestone 1 — Minimal `Sollab` Package (`PlanarRope` + `Visualizers`):** Build and qualify massless, taut, ideal, explicitly routed `Sollab.Ropes.PlanarRope` (`Frame_a` ports, algebraic tangent kernel, continuous angle lift + independent geometric boundary guard, dual-mode `L0(fixed=false)` initialization) and deduplicated `Sollab.Visualizers` against `mech_sb` and analytical benchmarks.
3. **Milestone 2 — Desktop Qualification & Broader JEE Mechanics (`M01`–`M12`):** Qualify native OMEdit playback across mechanisms/arrows/springs and cover rolling/slip-to-roll (with $N>0$, $\mu_s N \ge |f|$, edge exit), impacts/resets, falling rods, rotating sliders, and unwinding inertias.
4. **Milestone 3 — Native Scientific & Equation Investigation:** Reproducible parameter sweeps, `instantiateModel`, `linearize`, OMEdit transformation browser, and multi-domain energy/power/heat teaching workflows.
5. **Milestone 4 — Demand-Driven Extensions:** Separate inertial sibling `Sollab.Ropes.PlanarNoSlipRope` (`Rotational.Interfaces.Flange_a` + angle-free velocity no-slip coupling), optional helpers only where measured need warrants, and deferred upstream OMEdit MCP polish if warranted by desktop measurements.
