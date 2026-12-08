within Sollab.Mechanics;
model CircularVGroovePort3D
  "Composable two-flank 3-D circular-arc V-groove contact port pairing outer and inner CircularArcFlank3D SphereSurfacePorts"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import T = Modelica.Mechanics.Translational;
  import G = Sollab.Mechanics.Geometry;

  parameter SI.Radius Rc(min = 1e-6) = 1.0 "Groove centreline radius [m]";
  parameter SI.Angle alpha(min = 1e-4, max = 1.56) = 0.6 "Flank inclination angle from horizontal [rad]";
  parameter SI.Angle uMin = -Modelica.Constants.pi "Start azimuth [rad]";
  parameter SI.Angle uMax = Modelica.Constants.pi "End azimuth [rad]";
  parameter SI.Length vMin = 0.0 "Lower flank generator coordinate [m]";
  parameter SI.Length vMax = 0.25*Rc/cos(alpha) "Upper flank generator coordinate [m] (default matches CircularVGrooveView full ring)";
  parameter Boolean periodicU = true "True when uMax - uMin == 2*pi (closed seamless ring groove)";
  parameter SI.Radius R(min = 0) = 0.08 "Sphere radius [m]";
  parameter Real mu(min = 0) = 0.0 "Isotropic Coulomb friction coefficient on both flanks";
  parameter SI.Velocity vReg(min = 1e-12) = 1e-3 "Regularisation speed for 2-D tangent-plane friction";
  parameter Boolean useFnInput = false "= true: drive flank friction from external outerFn/innerFn inputs (connect stop.fn)" annotation(Evaluate = true);
  parameter SI.Length loadMargin(min = 0) = 0.01 "Acquisition margin added to R for ambiguity guards";
  parameter Boolean failOnAmbiguous = true "Retained diagnostic flag (loaded singular/ambiguous and any UNRESOLVED query always fail closed)";
  final parameter SI.Length zSeat = R/cos(alpha) "Exact centreline seating height above the groove trough (rho = Rc)";

  MB.Interfaces.Frame_a surface "Groove carrier frame (stationary, rotating, or freely moving in 3-D)";
  MB.Interfaces.Frame_b sphere "Sphere centre frame";
  T.Interfaces.Flange_b outerNormal "Outer flank normal flange (connect CompliantStop1D or UnilateralStop1D)";
  T.Interfaces.Flange_b innerNormal "Inner flank normal flange (connect CompliantStop1D or UnilateralStop1D)";
  Modelica.Blocks.Interfaces.BooleanOutput outerAvailable "Outer flank QUALIFIED status (connect to outer stop.available)";
  Modelica.Blocks.Interfaces.BooleanOutput innerAvailable "Inner flank QUALIFIED status (connect to inner stop.available)";
  Modelica.Blocks.Interfaces.RealInput outerFn(unit = "N") if useFnInput "External outer-flank friction load from outer stop.fn";
  Modelica.Blocks.Interfaces.RealInput innerFn(unit = "N") if useFnInput "External inner-flank friction load from inner stop.fn";

  SI.Power lossPower = outerFlank.lossPower + innerFlank.lossPower "Combined tangent friction dissipation rate [W]";
  SI.Energy heat = outerFlank.heat + innerFlank.heat "Combined tangent friction heat [J]";

  SphereSurfacePort outerFlank(
    redeclare package Geom = G.CircularArcFlank3D,
    spec = G.CircularArcFlank3D.Spec(
      Rc = Rc, radialSign = 1.0, alpha = alpha,
      uMin = uMin, uMax = uMax, vMin = vMin, vMax = vMax,
      side = -1.0, periodicU = periodicU),
    R = R, loadMargin = loadMargin, mu = mu, vReg = vReg, useFnInput = useFnInput, failOnAmbiguous = failOnAmbiguous);
  SphereSurfacePort innerFlank(
    redeclare package Geom = G.CircularArcFlank3D,
    spec = G.CircularArcFlank3D.Spec(
      Rc = Rc, radialSign = -1.0, alpha = alpha,
      uMin = uMin, uMax = uMax, vMin = vMin, vMax = vMax,
      side = 1.0, periodicU = periodicU),
    R = R, loadMargin = loadMargin, mu = mu, vReg = vReg, useFnInput = useFnInput, failOnAmbiguous = failOnAmbiguous);
equation
  connect(surface, outerFlank.surface);
  connect(surface, innerFlank.surface);
  connect(sphere, outerFlank.sphere);
  connect(sphere, innerFlank.sphere);
  connect(outerFlank.normal, outerNormal);
  connect(innerFlank.normal, innerNormal);
  connect(outerFlank.available, outerAvailable);
  connect(innerFlank.available, innerAvailable);
  if useFnInput then
    connect(outerFn, outerFlank.fn);
    connect(innerFn, innerFlank.fn);
  end if;

  annotation(
    Documentation(info = "<html>
<p>Pure-composition 3-D circular-arc V-groove contact port pairing an outer flank
(<code>radialSign = +1, side = -1</code>) and an inner flank
(<code>radialSign = -1, side = +1</code>) on a shared carrier frame. Connect
<code>outerNormal</code>/<code>innerNormal</code> and
<code>outerAvailable</code>/<code>innerAvailable</code> to two <code>CompliantStop1D</code> (or
<code>UnilateralStop1D</code>) laws, and set <code>useFnInput = true</code> with
<code>outerFn</code>/<code>innerFn</code> wired from <code>stop.fn</code> for consistent impact-friction
gating. Pair with <code>Sollab.Visualizers.CircularVGrooveView</code> bound to the same
<code>(Rc, alpha)</code> when using the default full-ring bounds
(<code>periodicU = true, uMin = -pi, uMax = pi, vMin = 0, vMax = 0.25*Rc/cos(alpha)</code>).</p>
</html>"));
end CircularVGroovePort3D;
