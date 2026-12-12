within Sollab.Thermo;
model OpenPhaseChangeStore "Well-mixed solid and liquid at constant pressure with prescribed material transport"
  import SI = Modelica.Units.SI;
  parameter SI.Mass M0 "Initial condensed mass";
  parameter SI.Energy H0 "Initial enthalpy, zero for all solid at T_m";
  parameter SI.SpecificEnthalpy L "Heat of fusion";
  parameter SI.SpecificHeatCapacity c_s "Solid specific heat";
  parameter SI.SpecificHeatCapacity c_l "Liquid specific heat";
  parameter SI.Temperature T_m "Equilibrium melting temperature";
  parameter SI.Temperature T_min "Lower validity limit";
  parameter SI.Temperature T_max "Upper validity limit below boiling at operating pressure";
  parameter SI.Mass m_min=1e-8 "Strict lower limit on remaining inventory";
  input SI.MassFlowRate net "Sum of incoming minus outgoing mass rates";
  input SI.Power advected "Sum of signed stream enthalpy rates, excluding heat transfer";
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a port "Heat flow positive into store";
  SI.Mass M(start=M0,fixed=true);
  SI.Energy H(start=H0,fixed=true);
  SI.Temperature T;
  SI.Mass liquid "Liquid mass";
  SI.Mass solid "Solid mass";
  Real f_liq(unit="1",min=0,max=1) "Liquid mass fraction";
protected
  SI.Mass divisor "Guard solver trial points outside the valid domain";
equation
  assert(m_min>0 and M0>m_min and L>0 and c_s>0 and c_l>0,
    "Positive fusion heat, capacities and mass floor required with M0 above floor");
  assert(T_min>0 and T_min<T_m and T_m<T_max,"Invalid temperature limits");
  der(M)=net;
  der(H)=advected+port.Q_flow;
  assert(M>m_min,"Condensed mass reached lower limit");
  divisor=noEvent(max(M,if m_min>0 then m_min else 1));
  T=if H<0 then T_m+H/(divisor*(if c_s>0 then c_s else 1))
    else if H>M*L then T_m+(H-M*L)/(divisor*(if c_l>0 then c_l else 1))
    else T_m;
  liquid=noEvent(min(max(0,M),max(0,H/(if L>0 then L else 1))));
  solid=M-liquid;
  f_liq=liquid/divisor;
  port.T=T;
  assert(T>=T_min and T<=T_max,"Outside condensed temperature range");
  annotation(Documentation(info="<html>
<p>One isobaric equilibrium inventory with constant heat capacities. Set both initial mass and total enthalpy. Pure solid at T_m has zero specific enthalpy. Liquid at T_m has specific enthalpy L. A plateau temperature alone leaves the phase split unknown.</p>
<p>Supply net and advected separately. With equal inflow and outflow q, net is zero while advected is q times the difference of stream specific enthalpies. Shifting any stream datum requires conversion to the common reference. The caller selects which phases leave, stops unavailable streams and accounts for any vapor removed or fully condensed.</p>
<p>Connect standard thermal components to port. For direct contact with a heat capacitor leave its initial temperature free. Set material limits for the pressure and stop above m_min. No vapor inventory, hydraulics, finite mixing rate, pressure changes, kinetic or potential energy, or mechanical work beyond ambient displacement. Use PhaseChangeBody for fixed mass. See Sollab.Examples.Wash.</p></html>"));
end OpenPhaseChangeStore;
