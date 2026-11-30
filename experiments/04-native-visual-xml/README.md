# Exploration 04 — Native OpenModelica visual export

Question: can a native MultiBody model carry sufficient visual metadata to animate it without reauthoring the scene?

Use the standard MSL 4.1.0 DoublePendulum example with noncoplanar revolute axes and nonzero initial joint angles. No visual-only components, separate scene description, renderer-specific coordinates, or custom physics. Disable the world's decorative axes and gravity arrow to isolate body/joint geometry. Simulate again with global animation disabled as a negative control.

Compile both with +d=visxml, export MAT and collect the actual visual XML. Inventory every native visual object and expression type. Resolve constant literals and direct references only; fail on any unsupported expression or missing channel. Initial CSV attempt exported four objects but lacked 24 parameter aliases; use MAT for actual evaluated parameters, not start values from init XML. Read binTrans dataInfo signed aliases, and use the OMEdit collinear direction fallback for joint geometry. Check rotations for orthogonality and determinant +1. Verify the physical endpoints independently using joint-angle rotation matrices, and compare the exported box starts/ends to these kinematics. Test whether animation enablement changes selected physical trajectories (1e-6 absolute) and confirm a nonplanar excursion. This is a kinematic fidelity test conditional on computed joint angles, not independent validation of the dynamics.

The resolved presentation file contains the original dimensions, colours and world transforms derived from compiler metadata. It is a case-specific proof, not a replacement for OMEdit or a general visual schema. Other visual shapes, external CAD, vectors, surfaces, and nonliteral XML expressions require future capability tests. See ModelicaStandardLibrary v4.1.0 MultiBody.Examples.Elementary.DoublePendulum and Visualizers.Advanced.Shape, and OpenModelica v1.27.1 VisualXMLTpl.tpl and OMEdit Visualization.cpp for definitions and coordinate conventions.

Run locally with results/ created, omc run.mos, then python analyze.py; or through SolLab Actions. No modifications to the shared engine/runtime.
