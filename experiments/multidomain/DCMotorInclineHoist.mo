model DCMotorInclineHoist "DC motor hoisting a PlanarMechanics body up an incline via RotationalEMF, gearbox, and drum"
  import SI = Modelica.Units.SI;

  parameter SI.Voltage Va = 24.0 "Armature supply voltage";
  parameter SI.Resistance Ra = 1.2 "Armature resistance";
  parameter SI.Inductance La = 0.02 "Armature inductance";
  parameter SI.ElectricalTorqueConstant k_e = 0.4 "Motor torque / back-EMF constant";
  parameter SI.Inertia J_rot = 0.005 "Rotor + shaft inertia";
  parameter Real N_gear = 5.0 "Gearbox reduction ratio (w_motor / w_drum)";
  parameter SI.Radius r_drum = 0.1 "Hoist drum radius";
  parameter SI.Mass m_load = 40.0 "Payload mass on incline";
  parameter SI.Angle theta = Modelica.Constants.pi / 6.0 "Incline angle";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.Velocity v0 = 0.0 "Initial payload speed up incline";
  parameter SI.Current i0 = 0.0 "Initial armature current";
  parameter SI.HeatCapacity C_cal = 1.0 "Armature calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Initial calorimeter temperature";

  inner PlanarMechanics.PlanarWorld planarWorld(
    constantGravity = {0.0, -g},
    enableAnimation = false);
  PlanarMechanics.Parts.Fixed inclineBase(r = {0.0, 0.0}, phi = theta);
  PlanarMechanics.Joints.Prismatic rail(
    r = {1.0, 0.0},
    useFlange = true,
    animate = false,
    s(start = 0.0, fixed = true),
    v(start = v0, fixed = true),
    stateSelect = StateSelect.always);
  PlanarMechanics.Parts.Body load(m = m_load, I = 1e-3, animate = false);

  Modelica.Electrical.Analog.Sources.ConstantVoltage vs(V = Va);
  Modelica.Electrical.Analog.Basic.Resistor ra(R = Ra, useHeatPort = true);
  Modelica.Electrical.Analog.Basic.Inductor la(L = La, i(start = i0, fixed = true));
  Modelica.Electrical.Analog.Basic.RotationalEMF emf(k = k_e);
  Modelica.Electrical.Analog.Basic.Ground gnd;
  Modelica.Thermal.HeatTransfer.Components.HeatCapacitor cal(
    C = C_cal,
    T(start = T0, fixed = true));

  Modelica.Mechanics.Rotational.Components.Inertia rotor(J = J_rot);
  Modelica.Mechanics.Rotational.Components.IdealGear gear(ratio = N_gear);
  Modelica.Mechanics.Rotational.Components.IdealGearR2T drum(ratio = 1.0 / r_drum);

equation
  // Electrical armature loop
  connect(vs.p, ra.p);
  connect(ra.n, la.p);
  connect(la.n, emf.p);
  connect(emf.n, vs.n);
  connect(emf.n, gnd.p);
  connect(ra.heatPort, cal.port);

  // Rotational-to-translational hoist drivetrain
  connect(emf.flange, rotor.flange_a);
  connect(rotor.flange_b, gear.flange_a);
  connect(gear.flange_b, drum.flangeR);
  connect(drum.flangeT, rail.flange_a);

  // PlanarMechanics inclined plane
  connect(inclineBase.frame, rail.frame_a);
  connect(rail.frame_b, load.frame_a);
end DCMotorInclineHoist;
