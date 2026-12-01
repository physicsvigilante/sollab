# M1 — library discovery (initial source survey)

Date: 2026-12-01. Candidates only; no third-party packages installed or executed by this survey. Prefer version-pinned source, verify licenses and dependencies, and check actual target OMC compatibility. Avoid writing a replacement for something that already exists.

| Candidate | Reuse hypothesis | Evidence / next action |
|---|---|---|
| [Modelica Standard Library](https://github.com/modelica/ModelicaStandardLibrary), 4.1.0 | MultiBody bodies/joints/forces/visualizers; 1D rotational and translational elements, ideal transmissions; thermal/fluid/electrical components | Existing experiments already reuse these. Inspect exact installed classes; use MSL first. Ideal gear/transmission alone does not solve arbitrary spatial routing. |
| [PlanarMechanics](https://github.com/dzimmer/PlanarMechanics), [generated documentation](https://build.openmodelica.org/Documentation/PlanarMechanics.html) | Simplify planar masses, joints, springs, mechanisms and visualization; possible alternative to heavy 3D MultiBody authoring | Version 1.7.0 documentation says MSL 4.1.0, BSD-3-Clause. Upstream reports OMC compatibility; this is not SolLab testing. Inspect classes and visualizers; run untouched examples and compare a planar pendulum/incline with MSL. Establish whether ideal rope/routing components exist; do not assume they do. |
| [Modelica_DeviceDrivers](https://github.com/modelica-3rdparty/Modelica_DeviceDrivers) | Live input to instrumented Modelica models for native real-time animation | Upstream reports partial OMC support, including keyboard. Inspect release/dependencies/license, try one documented keyboard example; do not assume mouse support or generic physical dragging. |
| [DLR Cables](https://scil.dlr.de/simulationsbibliotheken/kommerziell-verfuegbar/cables/) | Existing design for flexible ropes, winches and interconnected pulleys | Commercial library; useful as a capability reference, not an approved dependency or proof of ideal JEE routing. Its discretized rope physics differs from massless inextensible strings. |
| [Modelica Association library catalog](https://modelica.org/libraries/) / [OM library docs](https://build.openmodelica.org/Documentation) | Discover other free rope/belt, contact, impact, friction and visualization libraries | Search current index and maintained repositories. Record candidate/version/license, exact classes, maintenance, installation and compilation status. No suitable general-purpose free ideal routed-rope library has yet been established by this initial survey; absence is not proven. |

## Targeted reuse experiments

1. MSL vs PlanarMechanics: same small planar pendulum and rolling/constraint example; compare component authoring, native visualization, correct results, initialization and turnaround. Do not install into or upgrade another project's environment.
2. Locate and inspect existing rope/belt components or examples (including package indices and source), distinguish ideal tension/constraint models from elastic or discrete cables. License and OMC compatibility matter.
3. Test one supported DeviceDrivers input model only after basic native GUI and FMU baseline; compare actual state change to expected response.
4. If no suitable free ideal-rope capability is found, start a **small isolated experiment**, not a new general-purpose engine: explicit ordered routing/side choices, unequal pulley radii, moving centres, exact tangent and wrap lengths, Modelica length constraint and consistent tension forces, and native shape bindings. Separate exact physical arc from tessellated display. Check branch ambiguity, tangency, clearances, infeasibility, slack boundaries and independently verified dynamics; document assumptions. Use existing SolLab primitives where justified.

The target is reducing per-problem LLM work. No automatic layout framework, dynamic topology engine or external library dependency is approved simply by appearing in this inventory.
