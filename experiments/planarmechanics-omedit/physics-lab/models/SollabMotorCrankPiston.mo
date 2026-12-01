model SollabMotorCrankPiston
  parameter Modelica.Units.SI.Voltage V_supply = 24.0 "DC motor supply voltage";
  parameter Modelica.Units.SI.Resistance R_arm = 1.2 "Armature resistance";
  parameter Modelica.Units.SI.Inductance L_arm = 0.02 "Armature inductance";
  parameter Real k_emf(unit = "N.m/A") = 1.2 "Motor torque / back-EMF constant";
  parameter Modelica.Units.SI.Length L_crank = 0.5 "Crank radius";
  parameter Modelica.Units.SI.Length L_rod = 1.5 "Connecting rod length (> L_crank)";
  parameter Modelica.Units.SI.Mass m_piston = 2.0 "Piston mass";
  parameter Modelica.Units.SI.TranslationalDampingConstant d_load = 6.0 "Piston viscous load damping";

  inner PlanarMechanics.PlanarWorld planarWorld(animateWorld = true, animateGravity = false);
  PlanarMechanics.Parts.Fixed pivot(r = {0, 0});

  // Electrical DC motor
  Modelica.Electrical.Analog.Sources.ConstantVoltage voltage(V = V_supply);
  Modelica.Electrical.Analog.Basic.Ground ground;
  Modelica.Electrical.Analog.Basic.Resistor resistor(R = R_arm);
  Modelica.Electrical.Analog.Basic.Inductor inductor(L = L_arm);
  Modelica.Electrical.Analog.Basic.RotationalEMF emf(k = k_emf);
  Modelica.Mechanics.Rotational.Components.Inertia rotorInertia(J = 0.05);

  // Planar crank-slider mechanism
  PlanarMechanics.Joints.Revolute crankJoint(useFlange = true, phi.start = 0, phi.fixed = true, w.start = 0, w.fixed = true, stateSelect = StateSelect.always, extraLine = true);
  PlanarMechanics.Parts.FixedTranslation crank(r = {L_crank, 0}, width = 0.06, color = {220, 90, 50});
  PlanarMechanics.Joints.Revolute crankPin(phi.start = 0);
  PlanarMechanics.Parts.FixedTranslation conRod(r = {L_rod, 0}, width = 0.05, color = {70, 130, 180});
  PlanarMechanics.Joints.Revolute wristPin(phi.start = 0);

  // Piston on horizontal rail + viscous load
  PlanarMechanics.Joints.Prismatic pistonRail(useFlange = true, r = {1, 0}, s.start = L_crank + L_rod, boxWidth = 0.05);
  PlanarMechanics.Parts.Body pistonBody(m = m_piston, I = 0, sphereDiameter = 0.24, sphereColor = {50, 160, 110});
  Modelica.Mechanics.Translational.Components.Damper pistonDamper(d = d_load);

equation
  // Electrical loop -> motor flange
  connect(voltage.p, resistor.p);
  connect(resistor.n, inductor.p);
  connect(inductor.n, emf.p);
  connect(emf.n, voltage.n);
  connect(voltage.n, ground.p);
  connect(emf.flange, rotorInertia.flange_a);
  connect(rotorInertia.flange_b, crankJoint.flange_a);

  // Closed crank-slider loop
  connect(pivot.frame, crankJoint.frame_a);
  connect(crankJoint.frame_b, crank.frame_a);
  connect(crank.frame_b, crankPin.frame_a);
  connect(crankPin.frame_b, conRod.frame_a);
  connect(conRod.frame_b, wristPin.frame_a);
  connect(wristPin.frame_b, pistonRail.frame_b);
  connect(pivot.frame, pistonRail.frame_a);

  // Piston mass and damper load
  connect(pistonRail.frame_b, pistonBody.frame_a);
  connect(pistonRail.support, pistonDamper.flange_a);
  connect(pistonRail.flange_a, pistonDamper.flange_b);

  annotation(
    uses(PlanarMechanics(version = "1.7.0"), Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 6, Interval = 0.01, Tolerance = 1e-08));
end SollabMotorCrankPiston;
