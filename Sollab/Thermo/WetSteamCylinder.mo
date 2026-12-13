within Sollab.Thermo;
model WetSteamCylinder
  "Sealed equilibrium water with an inertial piston load and both phases present"
  import SI = Modelica.Units.SI;
  import W = Modelica.Media.Water.StandardWater;

  parameter SI.Volume V0=0.01 "Initial volume at flange.s = 0";
  parameter SI.Area A=0.01 "Effective piston area";
  parameter SI.Temperature T0=393.15 "Initial saturation temperature, 350 to 622 K";
  parameter Real x0(unit="1")=0.5 "Initial vapour mass fraction";
  parameter SI.AbsolutePressure exterior "Constant pressure outside the piston";
  final parameter SI.AbsolutePressure p0=W.saturationPressure(startT);
  final parameter SI.Mass M=volume0/((1-quality0)/W.bubbleDensity(initialSat)
    + quality0/W.dewDensity(initialSat)) "Fixed total water inventory";

  Modelica.Mechanics.Translational.Interfaces.Flange_b flange
    "Positive displacement expands the cylinder";
  Modelica.Thermal.HeatTransfer.Interfaces.HeatPort_a port "Heat positive into water";
  SI.Volume V(nominal=0.01) "Current volume";
  SI.AbsolutePressure p(start=p0,nominal=1e6) "Internal pressure";
  SI.Temperature T "Saturation temperature";
  SI.Energy U(start=U0,fixed=true,nominal=1e6,stateSelect=StateSelect.always)
    "Total internal energy";
  Real x(unit="1") "Vapour mass fraction";
  SI.Volume liquidVolume "Volume occupied by liquid";
  SI.Volume vapourVolume "Volume occupied by vapour";
protected
  // Keep the start-position check active after initialization.
  final parameter SI.Position initialStroke(fixed=false);
  // Evaluate IF97 at initialization even for a final literal T0.
  final parameter SI.Temperature startT(fixed=false);
  // Keep the initialization calculations defined until invalid inputs are refused.
  final parameter SI.Volume volume0=if V0>0 then V0 else 0.01;
  final parameter Real quality0=min(0.999,max(0.001,x0));
  final parameter W.SaturationProperties initialSat=W.setSat_p(p0);
  final parameter SI.Energy U0=M*((1-quality0)*W.bubbleEnthalpy(initialSat)
    + quality0*W.dewEnthalpy(initialSat))-p0*volume0;
  // Trial points outside the property domain must never become accepted states.
  W.SaturationProperties sat(Tsat(start=288.15,nominal=300))=
    W.setSat_p(noEvent(min(16.52e6,max(30000,p))));
  SI.SpecificVolume vf=1/W.bubbleDensity(sat);
  SI.SpecificVolume vg=1/W.dewDensity(sat);
initial equation
  initialStroke=flange.s;
  startT=min(622,max(350,T0));
equation
  assert(T0>=350 and T0<=622 and x0>0.001 and x0<0.999 and A>0 and V0>0 and exterior>0,
    "Invalid wet cylinder parameters");

  assert(abs(A*initialStroke)<=1e-10*volume0,"Start wet cylinder at zero displacement");

  assert(p>30000 and p<16.52e6 and T>=350-1e-8 and T<=622+1e-8 and V>0
    and x>0.001 and x<0.999,"Outside wet cylinder range");
  V=volume0+A*flange.s;
  T=sat.Tsat;
  x=(V/M-vf)/(vg-vf);
  liquidVolume=M*(1-x)*vf;
  vapourVolume=M*x*vg;
  U=M*((1-x)*W.bubbleEnthalpy(sat)+x*W.dewEnthalpy(sat))-p*V;
  der(U)=port.Q_flow-p*A*der(flange.s);
  flange.f=-A*(p-exterior);
  port.T=T;
  annotation(Documentation(info="<html>
<p>Connect a translational mass initialized at s = 0. The load supplies inertia, springs and damping.
The flange transmits gauge force. The energy balance uses absolute pressure. Include exterior pressure
times volume change in the combined energy ledger. Connect heat through a finite thermal conductance or a heat flow source.</p>
<p>The initial saturation state and volume determine the sealed mass. The lever rule uses forward
StandardWater saturation values. Both phases must remain present with 0.001 &lt; x &lt; 0.999 and
350 to 622 K (1e-8 K numerical allowance for the saturation inversion). Stop before phase exit.
No fluid ports, phase kinetics, moving liquid inertia, massless pressure control or near-critical operation.
See Sollab.Examples.WetPiston.</p></html>"));
end WetSteamCylinder;
