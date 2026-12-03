model PistonTangent "Small-signal piston with a spring representing gas stiffness"
  Modelica.Mechanics.Translational.Components.Fixed wall;
  Modelica.Mechanics.Translational.Components.Spring spring(c=10000);
  Modelica.Mechanics.Translational.Components.Mass piston(
    m=1.7, s(start=0.001, fixed=true), v(start=0, fixed=true));
equation
  connect(wall.flange, spring.flange_a);
  connect(spring.flange_b, piston.flange_a);
end PistonTangent;
