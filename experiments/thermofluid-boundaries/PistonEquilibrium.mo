model PistonEquilibrium "The same insulated piston started from a supplied rest state, for native linearization"
  parameter Modelica.Units.SI.Position s_start = -0.025 "Initial piston position";
  parameter Modelica.Units.SI.Temperature T_start = 300 "Initial gas temperature";
  extends AdiabaticPiston(piston(s(start=s_start)), gas(T(start=T_start)));
end PistonEquilibrium;
