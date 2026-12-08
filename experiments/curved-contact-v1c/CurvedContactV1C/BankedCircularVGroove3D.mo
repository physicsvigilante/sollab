within CurvedContactV1C;
model BankedCircularVGroove3D
  "Two 3-D rolling spheres colliding inside a seamless periodic banked circular V-groove with live affine-scaled CircularVGrooveView"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import T = Modelica.Mechanics.Translational;
  import SM = Sollab.Mechanics;
  import V = Sollab.Visualizers;

  parameter SI.Radius Rc(min = 0.6, max = 1.8) = 1.0 "Groove centreline radius (reshapes physics & 3-D ring live)";
  parameter SI.Angle alpha(min = 0.35, max = 1.0) = 0.6 "Flank banking angle from horizontal (reshapes physics & 3-D ring live)";
  parameter SI.Velocity v1Launch(min = 0.5, max = 3.0) = 2.1 "Initial CCW tangential speed of sphere 1";
  parameter SI.Velocity v2Launch(min = -2.5, max = 1.5) = -1.1 "Initial CCW tangential speed of sphere 2";
  parameter Real mu(min = 0.0, max = 0.6) = 0.2 "Isotropic 2-D flank Coulomb friction coefficient";
  parameter SI.Radius R = 0.08 "Sphere radius [m]";
  parameter Boolean animate = true "= true: draw live-scaled CircularVGrooveView and two rolling SphereViews" annotation(Evaluate = true);

  inner MB.World world(g = 9.81, n = {0, 0, -1}, enableAnimation = false);
  MB.Parts.Fixed fixed(r = {0, 0, 0});

  // Launch sphere 1 just before the periodic u = +-pi seam and sphere 2 opposite it so they cross the seam and collide!
  final parameter SI.Angle u1Start = Modelica.Constants.pi - 0.12;
  final parameter SI.Angle u2Start = -Modelica.Constants.pi + 0.55;
  final parameter SI.Length zSeat = R/cos(alpha);

  MB.Parts.Body sphere1(
    m = 1.0, I_11 = 0.4*R^2, I_22 = 0.4*R^2, I_33 = 0.4*R^2,
    r_0(start = {Rc*cos(u1Start), Rc*sin(u1Start), zSeat + 0.001}, each fixed = true),
    v_0(start = {-v1Launch*sin(u1Start), v1Launch*cos(u1Start), 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);
  MB.Parts.Body sphere2(
    m = 1.0, I_11 = 0.4*R^2, I_22 = 0.4*R^2, I_33 = 0.4*R^2,
    r_0(start = {Rc*cos(u2Start), Rc*sin(u2Start), zSeat + 0.001}, each fixed = true),
    v_0(start = {-v2Launch*sin(u2Start), v2Launch*cos(u2Start), 0.0}, each fixed = true),
    angles_fixed = true, w_0_fixed = true, enforceStates = true, animation = false);

  // Composable two-flank 3-D circular V-groove ports (share Rc, alpha with CircularVGrooveView; explicit fn wire)
  SM.CircularVGroovePort3D g1(Rc = Rc, alpha = alpha, R = R, mu = mu, vReg = 1e-3, useFnInput = true);
  SM.CircularVGroovePort3D g2(Rc = Rc, alpha = alpha, R = R, mu = mu, vReg = 1e-3, useFnInput = true);
  SM.CompliantStop1D s1Out(c = 8e4, d = 120.0, useAvailable = true);
  SM.CompliantStop1D s1In(c = 8e4, d = 120.0, useAvailable = true);
  SM.CompliantStop1D s2Out(c = 8e4, d = 120.0, useAvailable = true);
  SM.CompliantStop1D s2In(c = 8e4, d = 120.0, useAvailable = true);

  // 100% native MSL 3-D sphere-to-sphere compliant collision (zero custom equations!)
  MB.Forces.LineForceWithMass pairLink(m = 0.0, animateLine = false, animateMass = false);
  T.Components.ElastoGap pairGap(c = 8e4, d = 35.0, s_rel0 = 2*R, n = 1, useHeatPort = false);

  // Live affine-scaled 3-D V-groove ring + rolling spheres
  V.CircularVGrooveView grooveView(Rc = Rc, alpha = alpha) if animate;
  V.SphereView view1(R = R, color = {65, 120, 195}) if animate;
  V.SphereView view2(R = R, color = {215, 95, 65}) if animate;

  // Conservation & diagnostic observables
  SI.Energy pairHeat(start = 0.0, fixed = true) "Sphere-sphere collision damping heat";
  SI.Energy pairStored = 0.5*pairGap.c*max(0.0, pairGap.s_rel0 - pairGap.s_rel)^2;
  SI.Energy E_mech = 0.5*sphere1.m*(sphere1.v_0*sphere1.v_0) + 0.5*(0.4*R^2)*(sphere1.w_a*sphere1.w_a) + sphere1.m*9.81*sphere1.r_0[3]
                   + 0.5*sphere2.m*(sphere2.v_0*sphere2.v_0) + 0.5*(0.4*R^2)*(sphere2.w_a*sphere2.w_a) + sphere2.m*9.81*sphere2.r_0[3];
  SI.Energy E_tot = E_mech
                  + s1Out.storedEnergy + s1In.storedEnergy + s2Out.storedEnergy + s2In.storedEnergy + pairStored
                  + s1Out.heat + s1In.heat + s2Out.heat + s2In.heat + g1.heat + g2.heat + pairHeat
                  + s1Out.exitEnergyLost + s1In.exitEnergyLost + s2Out.exitEnergyLost + s2In.exitEnergyLost;
equation
  der(pairHeat) = pairGap.lossPower;

  connect(fixed.frame_b, g1.surface); connect(sphere1.frame_a, g1.sphere);
  connect(g1.outerNormal, s1Out.flange); connect(g1.outerAvailable, s1Out.available); connect(s1Out.fn, g1.outerFn);
  connect(g1.innerNormal, s1In.flange); connect(g1.innerAvailable, s1In.available); connect(s1In.fn, g1.innerFn);

  connect(fixed.frame_b, g2.surface); connect(sphere2.frame_a, g2.sphere);
  connect(g2.outerNormal, s2Out.flange); connect(g2.outerAvailable, s2Out.available); connect(s2Out.fn, g2.outerFn);
  connect(g2.innerNormal, s2In.flange); connect(g2.innerAvailable, s2In.available); connect(s2In.fn, g2.innerFn);

  connect(sphere1.frame_a, pairLink.frame_a); connect(sphere2.frame_a, pairLink.frame_b);
  connect(pairLink.flange_a, pairGap.flange_a); connect(pairLink.flange_b, pairGap.flange_b);

  connect(fixed.frame_b, grooveView.frame_a);
  connect(sphere1.frame_a, view1.frame_a);
  connect(sphere2.frame_a, view2.frame_a);

  annotation(
    experiment(StartTime = 0, StopTime = 1.6, Tolerance = 1e-8, Interval = 0.004),
    __OpenModelica_commandLineOptions = "-d=visxml");
end BankedCircularVGroove3D;
