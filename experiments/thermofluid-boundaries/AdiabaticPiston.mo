model AdiabaticPiston "Free insulated piston released from compression"
  Sollab.Thermo.IdealGasCylinder gas(
    n=0.12, C_v=20.8, R=8.314, A=0.018, V_0=0.003, s_0=0,
    e=1, p_amb=100000, T(start=300, fixed=true));
  Modelica.Mechanics.Translational.Components.Fixed wall;
  Modelica.Mechanics.Translational.Components.Mass piston(
    m=1.7, s(start=-0.025, fixed=true), v(start=0, fixed=true));
equation
  connect(wall.flange, gas.flange_a);
  connect(gas.flange_b, piston.flange_a);
end AdiabaticPiston;
