model CoaxialDiskClutch
  "Two coaxial inertial disks synchronized by dry friction (Clutch vs BearingFriction energy-ledger probe)"
  import SI = Modelica.Units.SI;
  import PM = PlanarMechanics;
  import Rot = Modelica.Mechanics.Rotational.Components;
  import Heat = Modelica.Thermal.HeatTransfer.Components;

  parameter SI.Inertia I_1 = 3.5 "Moment of inertia of lower/first disk";
  parameter SI.Inertia I_2 = 1.5 "Moment of inertia of upper/second disk";
  parameter SI.AngularVelocity w1_0 = 8.0 "Initial angular velocity of disk 1 (rad/s)";
  parameter SI.AngularVelocity w2_0 = 0.0 "Initial angular velocity of disk 2 (rad/s)";
  parameter SI.Force F_clutch = 4.0 "Engaged clutch normal force (with cgeo = 1.0 m and mu = 1.0, gives torque = F_clutch N*m)";
  parameter SI.Time t_engage = 0.20 "Engagement instant (s)";
  parameter SI.Length R_1 = 0.45 "Visual radius of disk 1";
  parameter SI.Length R_2 = 0.34 "Visual radius of disk 2";
  parameter SI.HeatCapacity C_th = 1.0 "Calorimeter heat capacity";
  parameter SI.Temperature T0 = 300.0 "Calorimeter initial temperature";
  parameter Boolean animate = true annotation(Evaluate = true);

  inner PM.PlanarWorld planarWorld(
    constantGravity = {0.0, 0.0},
    enableAnimation = animate,
    animateWorld = false,
    animateGravity = false);

  // Pure-component 1-D rotational clutch assembly
  Rot.Inertia disk1(J = I_1, phi(start = 0.0, fixed = true), w(start = w1_0, fixed = true));
  Rot.Inertia disk2(J = I_2, phi(start = 0.0, fixed = true), w(start = w2_0, fixed = true));
  Rot.Clutch clutch(
    mu_pos = [0.0, 1.0; 1.0, 1.0],
    peak = 1.0,
    cgeo = 1.0,
    fn_max = F_clutch,
    useHeatPort = true);
  Heat.HeatCapacitor calorimeter(C = C_th, T(start = T0, fixed = true));

  // Coaxial side-by-side DiskViews (offset in x for clear orthographic front visibility)
  Sollab.Visualizers.DiskView disk1Vis(
    radius = R_1,
    thickness = 0.10,
    color = {58, 120, 184},
    spokeColor = {245, 240, 225},
    showSpoke = true,
    x = -0.55,
    y = 0.0,
    phi = disk1.phi) if animate;
  Sollab.Visualizers.DiskView disk2Vis(
    radius = R_2,
    thickness = 0.10,
    color = {206, 92, 52},
    spokeColor = {245, 240, 225},
    showSpoke = true,
    x = 0.55,
    y = 0.0,
    phi = disk2.phi) if animate;
  Sollab.Visualizers.RodView shaftVis(
    radius = 0.025,
    color = {96, 108, 120},
    A = {-0.55, 0.0, -0.08},
    B = {0.55, 0.0, -0.08}) if animate;

  // Diagnostic observables
  SI.AngularVelocity w1 = disk1.w "Angular velocity of disk 1";
  SI.AngularVelocity w2 = disk2.w "Angular velocity of disk 2";
  SI.AngularVelocity w_rel = clutch.w_rel "Relative slip angular velocity (w2 - w1)";
  SI.AngularMomentum L_total = I_1 * disk1.w + I_2 * disk2.w "Total axial angular momentum";
  SI.Energy K_total = 0.5 * I_1 * disk1.w * disk1.w + 0.5 * I_2 * disk2.w * disk2.w "Total rotational kinetic energy";
  SI.Energy Q_heat = C_th * (calorimeter.T - T0) "Cumulative friction heat";
  SI.Power P_loss = clutch.lossPower "Instantaneous clutch dissipation rate";
  Integer clutchMode = clutch.mode "Clutch friction mode (3=free, 0=locked, +/-1=slipping)";
  discrete SI.Time t_lock(start = -1.0, fixed = true) "Time when disks lock at common angular velocity";

initial algorithm
  assert(I_1 > 0.0 and I_2 > 0.0 and F_clutch > 0.0, "Inertias and clutch force must be positive");
  assert(t_engage >= 0.0, "Engagement time must be non-negative");

equation
  connect(disk1.flange_b, clutch.flange_a);
  connect(clutch.flange_b, disk2.flange_a);
  connect(clutch.heatPort, calorimeter.port);

equation
  clutch.f_normalized = if time >= t_engage then 1.0 else 0.0;

  when clutch.mode == 0 and time >= t_engage then
    t_lock = if pre(t_lock) < 0.0 then time else pre(t_lock);
  end when;

  annotation(
    uses(
      Sollab(version = "0.1.0"),
      PlanarMechanics(version = "1.7.0"),
      Modelica(version = "4.1.0")),
    experiment(StartTime = 0, StopTime = 3.5, Interval = 0.001, Tolerance = 1e-10));
end CoaxialDiskClutch;
