// Reused from physicsvigilante/physlab, physlab/pack/PhysLab/Pack/PhaseChangeBody.mo
// Commit: 991c4d0eb2d5a28ac0d806ed586ebd84b787c534
// Source repository has no LICENSE file; reused under Sollab's BSD-3-Clause license
// with the copyright holder's permission (2026-12-03). See docs/REUSE-AND-ATTRIBUTION.md.
// Adaptation: package namespace changed to Sollab.Thermo; added event-free saturation
// on reported f_liq in [0, 1] per physlab PROTO_ZU_REPORT.md while preserving H and T events.
within Sollab.Thermo;
model PhaseChangeBody
  "Lumped solid-liquid store of fixed mass; sole state H is enthalpy relative to pure solid at T_m"
  parameter Modelica.Units.SI.Mass m "Fixed mass (no mass exchange, no phase-volume work)";
  parameter Modelica.Units.SI.SpecificEnthalpy L "Specific latent heat of fusion";
  parameter Modelica.Units.SI.SpecificHeatCapacity c_s "Solid specific heat capacity";
  parameter Modelica.Units.SI.SpecificHeatCapacity c_l "Liquid specific heat capacity";
  parameter Modelica.Units.SI.Temperature T_m "Transition temperature";
  parameter Modelica.Units.SI.Temperature T_min = 1.0 "Lowest admissible temperature";
  parameter Modelica.Units.SI.Temperature T_max = 1e4 "Highest admissible temperature";
  final parameter Modelica.Units.SI.HeatCapacity C_s = m*c_s "Solid heat capacity";
  final parameter Modelica.Units.SI.HeatCapacity C_l = m*c_l "Liquid heat capacity";
  final parameter Modelica.Units.SI.Energy J = m*L "Latent inventory of the plateau";
  Modelica.Units.SI.Energy H(stateSelect=StateSelect.always)
    "Enthalpy relative to pure solid at T_m; initialized by the author";
  Modelica.Units.SI.Temperature T "Body temperature T(H)";
  Real f_liq(unit="1", min=0, max=1) "Liquid mass fraction";
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a port "Heat flow into the body is positive";
equation
  assert(m > 0 and L > 0 and c_s > 0 and c_l > 0 and T_min > 0 and T_min < T_m and T_m < T_max,
    "Invalid PhaseChangeBody parameters");
  der(H) = port.Q_flow;
  T = if H < 0 then T_m + H/C_s else if H <= J then T_m else T_m + (H - J)/C_l;
  f_liq = if H < 0 then 0 else if H <= J then noEvent(min(1.0, max(0.0, H/J))) else 1;
  port.T = T;
  assert(T >= T_min and T <= T_max, "PhaseChangeBody temperature out of declared range");
  annotation(Documentation(info="<html><p>Exact piecewise-linear T(H): solid for H &lt; 0,
isothermal plateau T = T_m for 0 &le; H &le; J = m L, liquid for H &gt; J. Both thresholds are
located as state events; no smoothing, hysteresis or reset. Initialize exactly one of H directly
(H(start=..., fixed=true)); a plateau temperature alone is underdetermined.</p></html>"));
end PhaseChangeBody;
