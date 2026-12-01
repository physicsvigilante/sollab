# SolLab — approved project vision

Owner-approved direction, 2026-12-01.

> Sollab is an open-source enhancement ecosystem for Modelica and OpenModelica, designed to enable scientifically reliable, composable, interactive and LLM-authorable physics investigations, initially focused on JEE-level physics. It maximizes reuse of existing libraries and native OpenModelica capabilities while minimizing custom infrastructure and recurring LLM work.

This extends the existing computational laboratory mission. JEE is the initial application and proving ground, not a ceiling on physics or the Modelica language.

## Principles

- Reuse before building: investigate standard and existing third-party Modelica packages, OMC and OMEdit capabilities.
- Extend rather than replace: native Modelica equations, connectors, compilation, numerical/symbolic processing and standard library components remain the foundation. No new solver, compiler or general authoring language by default.
- Native first: favor reusable self-visualizing Modelica components; use existing OMC APIs and visualization artifacts. Keep ordinary Modelica models usable independently of SolLab.
- Minimize recurring LLM work: compose and investigate models, not hand-author repetitive geometry, equations or animation code.
- Scientific correctness and transparent assumptions outrank visual attractiveness. Distinguish geometry validation, numerical correctness, rendering behavior and successful compilation.
- Enhance only for demonstrated needs. A frontend or reusable helper may be valuable, but must earn its complexity. Prefer upstream contributions to a maintained OMC fork if changes to OpenModelica itself are necessary.
- Preserve independent experimental branches and clear provenance. Avoid changing or merging other agents' experiments without agreement.

## Immediate investigation

1. Reuse and consolidate existing native export, pulley, editing and frontend experiments.
2. Exercise the actual Windows OMEdit desktop animation, schematic animation and interaction features.
3. Survey existing Modelica libraries and run targeted reuse probes.
4. Based on the evidence, select the smallest enhancement for genuinely composable pulley/string systems or another useful gap.

See [capability inventory](CAPABILITIES.md), [native desktop protocol](NATIVE-OMEDIT-TEST.md), and [library discovery](LIBRARY-DISCOVERY.md).

The vision is approved; specific architectures, production libraries, additional dependencies and upstream modifications are not pre-approved by this vision. The native and external approaches remain experiments until compared. Do not duplicate an existing probe merely to centralize it.
