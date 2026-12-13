within ;
model Audit "Independent native regression harness for Sollab.Thermo.ReversibleConverter"
  import SI = Modelica.Units.SI;
  import R = Modelica.Mechanics.Rotational;
  import H = Modelica.Thermal.HeatTransfer;

  parameter Real k(unit = "J/(K.rad)") = 0.05 "Reversible entropy-angle coupling";
  parameter SI.Inertia Js = 0.8 "Shaft moment of inertia";
  parameter SI.Inertia Jh = 2.4 "Housing moment of inertia";
  parameter SI.Angle phiS0 = 0.0 "Initial shaft angle";
  parameter SI.Angle phiH0 = 0.0 "Initial housing angle";
  parameter SI.AngularVelocity wS0 = 0.0 "Initial shaft angular velocity";
  parameter SI.AngularVelocity wH0 = 0.0 "Initial housing angular velocity";
  parameter SI.Temperature Ta = 450.0 "Initial temperature at thermal port a";
  parameter SI.Temperature Tb = 300.0 "Initial temperature at thermal port b";
  parameter Real rA(unit = "K/s") = 0.0 "Temperature rate at thermal port a";
  parameter Real rB(unit = "K/s") = 0.0 "Temperature rate at thermal port b";
  parameter SI.Torque tauS = 0.0 "External torque on shaft (positive accelerates +phi)";
  parameter SI.Torque tauH = 0.0 "External torque on housing (positive accelerates +phi)";

  Sollab.Thermo.ReversibleConverter conv(k = k, useSupport = true);
  R.Components.Inertia shaft(
    J = Js,
    phi(start = phiS0, fixed = true),
    w(start = wS0, fixed = true));
  R.Components.Inertia housing(
    J = Jh,
    phi(start = phiH0, fixed = true),
    w(start = wH0, fixed = true));
  R.Sources.ConstantTorque loadS(tau_constant = tauS);
  R.Sources.ConstantTorque loadH(tau_constant = tauH);
  H.Sources.PrescribedTemperature bathA;
  H.Sources.PrescribedTemperature bathB;

  SI.Energy Qa(start = 0.0, fixed = true) "Cumulative heat entering conv.a";
  SI.Energy Qb(start = 0.0, fixed = true) "Cumulative heat entering conv.b";
  SI.Energy Ws(start = 0.0, fixed = true) "Cumulative converter work delivered to shaft";
  SI.Energy Wh(start = 0.0, fixed = true) "Cumulative converter work delivered to housing";
  SI.Energy WextS(start = 0.0, fixed = true) "Cumulative external work delivered to shaft";
  SI.Energy WextH(start = 0.0, fixed = true) "Cumulative external work delivered to housing";
  SI.Entropy Sa(start = 0.0, fixed = true) "Cumulative entropy entering conv.a";
  SI.Entropy Sb(start = 0.0, fixed = true) "Cumulative entropy entering conv.b";

equation
  connect(conv.flange, shaft.flange_a);
  connect(shaft.flange_b, loadS.flange);
  connect(conv.support, housing.flange_a);
  connect(housing.flange_b, loadH.flange);
  connect(bathA.port, conv.a);
  connect(bathB.port, conv.b);

  bathA.T = Ta + rA * time;
  bathB.T = Tb + rB * time;

  der(Qa) = conv.a.Q_flow;
  der(Qb) = conv.b.Q_flow;
  der(Ws) = -conv.flange.tau * shaft.w;
  der(Wh) = -conv.support.tau * housing.w;
  der(WextS) = shaft.flange_b.tau * shaft.w;
  der(WextH) = housing.flange_b.tau * housing.w;
  der(Sa) = conv.a.Q_flow / conv.a.T;
  der(Sb) = conv.b.Q_flow / conv.b.T;
end Audit;
