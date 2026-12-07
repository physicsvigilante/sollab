within Sollab.Visualizers;
model ParaboloidView
  "Zero-load exact elliptic paraboloid visualizer z = a*x^2 + b*y^2 up to rimHeight; live warm-override consistent with Paraboloid3D"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter Real a(unit = "1/m", min = 1e-9) = 0.5 "x^2 curvature coefficient (bind to same knob as Paraboloid3D.Spec.a)";
  parameter Real b(unit = "1/m", min = 1e-9) = 0.5 "y^2 curvature coefficient (bind to same knob as Paraboloid3D.Spec.b)";
  parameter SI.Length rimHeight(min = 1e-6) = 0.5 "Bowl rim height H (draws exact z = a*x^2 + b*y^2 for z <= H)";
  parameter Real color[3] = {150, 165, 185} "Bowl RGB colour in [0, 255]";
  parameter Real markerColor[3] = {225, 120, 60} "Rim spin-marker RGB colour in [0, 255]";
  parameter Real specularCoefficient = 0.5;
  parameter Boolean showSpinMarkers = true "= true: draw opposing +x/-x rim markers so carrier spin is visually unmistakable" annotation(Evaluate = true);

  MB.Interfaces.Frame_a frame_a "Carrier frame (stationary, spinning, or freely 6-DOF tumbling)";
protected
  final parameter SI.Length rx = sqrt(rimHeight/a);
  final parameter SI.Length ry = sqrt(rimHeight/b);
  final parameter SI.Length markerDia = max(0.025, 0.05*min(rx, ry));
  Real ex[3] = Frames.resolve1(frame_a.R, {1.0, 0.0, 0.0});
  Real ey[3] = Frames.resolve1(frame_a.R, {0.0, 1.0, 0.0});
  Real ez[3] = Frames.resolve1(frame_a.R, {0.0, 0.0, 1.0});
  Shape bowl(
    shapeType = "modelica://Sollab/Resources/Meshes/tracks/unit_paraboloid_bowl.stl",
    r = frame_a.r_0,
    lengthDirection = ex,
    widthDirection = ey,
    length = rx,
    width = ry,
    height = rimHeight,
    extra = 1,
    color = color,
    specularCoefficient = specularCoefficient);
  Shape markPos(
    shapeType = "sphere",
    r = frame_a.r_0 + rx*ex + rimHeight*ez,
    lengthDirection = ex,
    widthDirection = ey,
    length = markerDia,
    width = markerDia,
    height = markerDia,
    color = markerColor,
    specularCoefficient = 0.4) if showSpinMarkers;
  Shape markNeg(
    shapeType = "sphere",
    r = frame_a.r_0 - rx*ex + rimHeight*ez,
    lengthDirection = ex,
    widthDirection = ey,
    length = markerDia,
    width = markerDia,
    height = markerDia,
    color = {60, 170, 140},
    specularCoefficient = 0.4) if showSpinMarkers;
equation
  frame_a.f = zeros(3);
  frame_a.t = zeros(3);
  annotation(
    Documentation(info = "<html>
<p>Exact zero-load 3-D visualizer for an elliptic paraboloid bowl
<code>z = a*x^2 + b*y^2</code> up to rim height <code>rimHeight</code>, using the shipped
canonical watertight mesh <code>unit_paraboloid_bowl.stl</code> affine-scaled by
<code>(sqrt(rimHeight/a), sqrt(rimHeight/b), rimHeight)</code>. Because the scaling is an exact
algebraic identity, sweeping <code>a</code>, <code>b</code>, or <code>rimHeight</code> via warm
<code>-override</code> or <code>tools/param_panel.py</code> updates both physics and 3-D geometry
in exact lockstep with zero rebuild.</p>
</html>"));
end ParaboloidView;
