model WedgeRest
  extends Sollab.Examples.WedgeMultiPulleySprings(
    animate=false, animateKinematicSpin=false,
    rope(useInitialLength=false,L_fixed=10.48873665530161),
    floorRail(s(fixed=false)), inclineRail(s(fixed=false)),
    railB(s(fixed=false)), railC(s(fixed=false)));
initial equation
  der(floorRail.v)=0;
  der(railB.v)=0;
  der(railC.v)=0;
end WedgeRest;
