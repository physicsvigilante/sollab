within Sollab.Visualizers;
model ParaboloidView
  "Zero-load rectangular-domain elliptic paraboloid visualizer matching Paraboloid3D.Spec on [-sqrt(H/a), sqrt(H/a)] x [-sqrt(H/b), sqrt(H/b)]"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter Real a(unit = "1/m", min = 1e-9) = 0.5 "x^2 curvature coefficient (bind to same knob as Paraboloid3D.Spec.a; a > 0)";
  parameter Real b(unit = "1/m", min = 1e-9) = 0.5 "y^2 curvature coefficient (bind to same knob as Paraboloid3D.Spec.b; b > 0)";
  parameter SI.Length heightScale(min = 1e-6) = 0.5 "Axis-edge midpoint height H: rectangle spans [-sqrt(H/a), sqrt(H/a)] x [-sqrt(H/b), sqrt(H/b)]; corners reach 2*H";
  parameter Real color[3] = {150, 165, 185} "Surface RGB colour in [0, 255]";
  parameter Real markerColor[3] = {225, 120, 60} "Axis-edge spin-marker RGB colour in [0, 255]";
  parameter Real specularCoefficient = 0.5;
  parameter Boolean showSpinMarkers = true "= true: draw opposing +x/-x axis-edge midpoint markers at z = heightScale so carrier spin is visually unmistakable" annotation(Evaluate = true);

  final parameter SI.Length uMaxMatch = sqrt(heightScale/a) "Matching Paraboloid3D.Spec uMax = -uMin";
  final parameter SI.Length vMaxMatch = sqrt(heightScale/b) "Matching Paraboloid3D.Spec vMax = -vMin";

  MB.Interfaces.Frame_a frame_a "Carrier frame (stationary, spinning, or freely 6-DOF tumbling)";
protected
  final parameter SI.Length markerDia = max(0.025, 0.05*min(uMaxMatch, vMaxMatch));
  Real ex[3] = Frames.resolve1(frame_a.R, {1.0, 0.0, 0.0});
  Real ey[3] = Frames.resolve1(frame_a.R, {0.0, 1.0, 0.0});
  Real ez[3] = Frames.resolve1(frame_a.R, {0.0, 0.0, 1.0});
  Shape bowl(
    shapeType = "modelica://Sollab/Resources/Meshes/tracks/unit_paraboloid_rect.stl",
    r = frame_a.r_0,
    lengthDirection = ex,
    widthDirection = ey,
    length = uMaxMatch,
    width = vMaxMatch,
    height = heightScale,
    extra = 1,
    color = color,
    specularCoefficient = specularCoefficient);
  // Advanced.Shape("sphere") spans [0, markerDia] along +lengthDirection (ex), so subtract 0.5*markerDia*ex
  // to center each marker exactly on the +-uMaxMatch axis-edge midpoints at z = heightScale.
  Shape markPos(
    shapeType = "sphere",
    r = frame_a.r_0 + (uMaxMatch - 0.5*markerDia)*ex + heightScale*ez,
    lengthDirection = ex,
    widthDirection = ey,
    length = markerDia,
    width = markerDia,
    height = markerDia,
    color = markerColor,
    specularCoefficient = 0.4) if showSpinMarkers;
  Shape markNeg(
    shapeType = "sphere",
    r = frame_a.r_0 - (uMaxMatch + 0.5*markerDia)*ex + heightScale*ez,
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
<p>Zero-load 3-D visualizer for a centered positive-curvature rectangular-domain elliptic paraboloid
<code>z = a*x^2 + b*y^2</code> on <code>[-sqrt(H/a), sqrt(H/a)] x [-sqrt(H/b), sqrt(H/b)]</code>
where <code>H = heightScale</code> is the height at the four axis-edge midpoints (the four corners
reach <code>2*H</code>). Uses the shipped watertight canonical mesh
<code>unit_paraboloid_rect.stl</code> affine-scaled by
<code>(sqrt(H/a), sqrt(H/b), H)</code>, so the physical and rendered finite rectangular domains
coincide with zero ghost corners under warm <code>-override</code> or <code>tools/param_panel.py</code>
(displayed shell thickness is visual only; triangle interiors retain finite-facet discretization error
scaling with <code>max(uMaxMatch, vMaxMatch, heightScale)</code>).</p>
</html>"));
end ParaboloidView;
