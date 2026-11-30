# Native OMC model-editing and discovery probe

Goal: eliminate custom Modelica source generation and manually maintained component metadata where native APIs suffice. This is a research probe, not an editor.

Starting from a blank model, use OMC's native addComponent, setElementModifierValue, addConnection, deleteConnection, deleteComponent, saveModel, getConnectionList and getModelInstance. Simulate the same model after edits: one spring, two parallel springs, two series springs, then delete the second spring and change the first stiffness. No custom physical component or physics solver. The 2 kg mass starts at 0.1 m, at rest; spring rest lengths default to zero; no gravity in this horizontal experiment. Effective stiffnesses are 10, 40, 7.5, 20 N/m. Python independently checks the trajectories and energy; it does not drive simulation.

For discovery, archive raw native JSON from getModelInstance and getModelInstanceAnnotation for Fixed, Mass, Spring, Damper. Inspect parameters, inherited ports and icons; a nonempty JSON object alone does not establish sufficient metadata. The OMC log also includes native parameter, connector count and icon queries. This probe intentionally does not introduce a registry, new model language, GUI, cache or renderer. Native visual XML and JSXGraph mapping are separate investigations.

Run via existing Sollab workflow or locally: create results/, run omc run.mos, then python analyze.py. Requires OMC 1.27.x and MSL 4.1.0. The branch is isolated from other experiments. Initial run pending; API syntax and behavior require actual runtime verification.
