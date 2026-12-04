"""Headless native exports for the small component-laws probe."""
from followup_native import REPO, HERE, COMPONENT_SOURCES, export, output_directory, setup

if __name__ == "__main__":
    cases = ("Original", "Modified", "DamperMoved")
    controls = {"MovingWedgeGF": "ForceProvenance.MovingWedgeGF", "RopeRest": "RopeRest"}
    commands = setup([HERE / "component-laws/ComponentLaws.mo", HERE / "ForceProvenance.mo",
                      REPO / "experiments/m3-native-analysis/RopeRest.mo"], COMPONENT_SOURCES)
    for name in cases:
        cls="ComponentLaws."+name
        commands.extend((f'writeFile("{name}.instance.json",getModelInstance({cls}));',
                         f'writeFile("{name}.flat.mo",instantiateModel({cls}));',
                         f'for i in 1:getEquationCount({cls}) loop print(getNthEquation({cls},i)+"\n"); end for;'))
        for stage in ("flat","backEnd","stateSpace"):
            commands.extend((f'dumpXMLDAE({cls},"{stage}",addMathMLCode=true,fileNamePrefix="{name}-{stage}");',
                             'getErrorString();'))
        commands.extend((f'simulate({cls},stopTime=1,numberOfIntervals=200,tolerance=1e-10,fileNamePrefix="{name}");',
                         'getErrorString();'))
    for name, cls in controls.items():
        commands.extend((f'simulate({cls},stopTime=0.01,numberOfIntervals=1,fileNamePrefix="{name}");',
                         'getErrorString();'))
    export(output_directory(), commands, COMPONENT_SOURCES, [*cases, *controls])
