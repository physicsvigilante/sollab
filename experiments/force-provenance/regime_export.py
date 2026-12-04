"""Headless copies/variants of the qualified SpringRider and lift indicator."""
from followup_native import REPO, HERE, REGIME_SOURCES, export, output_directory, setup

if __name__ == "__main__":
    cases = ("Stock", "NearStick", "Breakaway", "Retuned", "Pushed", "Smooth", "LiftOffIndicatorGF")
    commands = setup([REPO / "experiments/investigation-spring-rider/SpringRider.mo",
                      REPO / "experiments/guide-friction/GuideFrictionSuite.mo",
                      HERE / "regimes/RiderRegimes.mo"], REGIME_SOURCES)
    for name in cases:
        c=f"RiderRegimes.{name}"
        stop=0.6 if name=="LiftOffIndicatorGF" else 3.1
        commands.extend((f'writeFile("{name}.instance.json",getModelInstance({c}));',
                         f'writeFile("{name}.flat.mo",instantiateModel({c}));',
                         f'simulate({c},stopTime={stop},numberOfIntervals={int(round(stop*2000))},tolerance=1e-11,fileNamePrefix="{name}");',
                         'getErrorString();'))
    export(output_directory(), commands, REGIME_SOURCES, cases)
