"""Export two existing Sollab bindings and one rename using headless OMC."""
from followup_native import HERE, ROPE_SOURCES, export, output_directory, setup

if __name__ == "__main__":
    cases = {"RedirectedPulleySpring": (5, 500), "TwoPulleyOblique": (2, 200),
             "TwoPulleyShifted": (2, 200), "ThreeMovablePulley": (.25, 100)}
    commands = setup([HERE / "symbolic-rope/SymbolicRopeCases.mo"], ROPE_SOURCES)
    for name,(stop,count) in cases.items():
        cls="SymbolicRopeCases."+name
        commands.extend((f'writeFile("{name}.instance.json",getModelInstance({cls}));',
                         f'writeFile("{name}.flat.mo",instantiateModel({cls}));',
                         f'for i in 1:getEquationCount({cls}) loop print(getNthEquation({cls},i)); end for;',
                         f'dumpXMLDAE({cls},"flat",addMathMLCode=true,fileNamePrefix="{name}_mathml");',
                         'getErrorString();',
                         f'simulate({cls},stopTime={stop},numberOfIntervals={count},tolerance=1e-10,fileNamePrefix="{name}");',
                         'getErrorString();'))
    export(output_directory(), commands, ROPE_SOURCES, cases)
