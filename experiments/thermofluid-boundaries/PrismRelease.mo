model PrismRelease "A partially immersed prism released near a tank floor"
  parameter Modelica.Units.SI.Area tankArea=0.1;
  parameter Boolean guardFloor=true annotation(Evaluate=true);
  Sollab.Fluids.SubmergedBody1D body(
    A=0.04, h=0.6, m=10, rho_f=970, A_tank=tankArea,
    floorZ=0.54, surfaceZ0=1, guardFloor=guardFloor,
    z(start=0.99, fixed=true), v(start=0, fixed=true));
end PrismRelease;
