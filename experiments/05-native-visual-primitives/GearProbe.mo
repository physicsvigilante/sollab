model GearProbe
  "Free native rotational inertia carrying a visual gear, not a gear mesh model"
  Modelica.Mechanics.Rotational.Components.Inertia shaft(
    J=0.1,phi(start=0.2,fixed=true),w(start=2,fixed=true));
  Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape gear(
    shapeType="gearwheel",r={0,0,-0.04},lengthDirection={0,0,1},
    widthDirection={1,0,0},length=0.08,width=0.8,height=0.8,extra=12,
    R=Modelica.Mechanics.MultiBody.Frames.planarRotation({0,0,1},shaft.phi,shaft.w),
    color={65,125,210});
  output Real phi(unit="rad")=shaft.phi;
  output Real omega(unit="rad/s")=shaft.w;
end GearProbe;
