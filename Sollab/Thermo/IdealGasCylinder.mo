// Reused from physicsvigilante/physlab, physlab/pack/PhysLab/Pack/IdealGasCylinder.mo
// Commit: 991c4d0eb2d5a28ac0d806ed586ebd84b787c534
// Source repository has no LICENSE file; reused under Sollab's BSD-3-Clause license
// with the copyright holder's permission (2026-12-03). See docs/REUSE-AND-ATTRIBUTION.md.
// Adaptation: package namespace changed to Sollab.Thermo; u and V nominals scaled from V_0 and A.
within Sollab.Thermo;
model IdealGasCylinder "Sealed ideal gas with two moving translational boundaries"
  Modelica.Mechanics.Translational.Interfaces.Flange_a flange_a;
  Modelica.Mechanics.Translational.Interfaces.Flange_b flange_b;
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a heatPort;

  parameter Modelica.Units.SI.AmountOfSubstance n;
  parameter Modelica.Units.SI.MolarHeatCapacity C_v;
  parameter Modelica.Units.SI.MolarHeatCapacity R;
  parameter Modelica.Units.SI.Area A;
  parameter Modelica.Units.SI.Volume V_0;
  parameter Modelica.Units.SI.Position s_0;
  parameter Integer e "Positive when increasing separation expands the gas";
  parameter Modelica.Units.SI.AbsolutePressure p_amb;
  parameter Modelica.Units.SI.Volume V_min = 1e-9;
  parameter Modelica.Units.SI.Volume V_max = 1e6;
  parameter Modelica.Units.SI.Temperature T_min = 1.0;
  parameter Modelica.Units.SI.Temperature T_max = 1e4;

  Modelica.Units.SI.Position u(nominal = V_0 / A) "Piston travel; nominal scaled to the cylinder";
  Modelica.Units.SI.Volume V(nominal = V_0) "Gas volume; nominal scaled to the cylinder";
  Modelica.Units.SI.AbsolutePressure p;
  Modelica.Units.SI.Temperature T;
  Modelica.Units.SI.Force F "Force exerted by the gas on the piston";
equation
  u = e * (flange_b.s - flange_a.s - s_0);
  V = V_0 + A * u;
  p * V = n * R * T;
  F = e * A * (p - p_amb);
  flange_a.f = F;
  flange_b.f = -F;
  heatPort.T = T;
  n * C_v * der(T) = heatPort.Q_flow - p * der(V);

  assert(n > 0 and C_v > 0 and R > 0 and A > 0 and V_0 > 0 and p_amb >= 0
    and (e == 1 or e == -1) and V_min > 0 and V_min < V_0 and V_0 < V_max
    and T_min > 0 and T_min < T_max, "Invalid IdealGasCylinder parameters");
  assert(V > V_min and V < V_max, "IdealGasCylinder volume out of declared range");
  assert(T >= T_min and T <= T_max, "IdealGasCylinder temperature out of declared range");
end IdealGasCylinder;
