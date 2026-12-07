within Sollab.Mechanics;
model PointCirclePort "Contact geometry between a point and a circle carried by a frame (outside or inside the circle): normal gap flange and tangential slip flange"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  parameter SI.Radius R = 1 "Circle radius about circle frame origin";
  parameter Boolean inside = false "= true: point moves inside the circle (loop track, hoop); false: outside (sphere, peg)";
  parameter SI.Length rMin = 1e-9 "Guard against the point reaching the centre";
  parameter Boolean animate = true "Draw the circle as a ring (outside the circle when inside, within it otherwise; visual only)" annotation(Evaluate = true);
  parameter SI.Length drawRing = 0.05 "Drawn ring width";
  parameter SI.Length drawDepth = 0.4 "Drawn depth out of the plane";
  parameter Real color[3] = {155, 155, 155} "Colour";
  PlanarMechanics.Interfaces.Frame_a circle "Circle centre; the circle turns with this frame";
  PlanarMechanics.Interfaces.Frame_b point "Use FixedTranslation to locate an eccentric tip";
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on point = +normal.f along the normal into free space";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "der(s) = slip of the point relative to the circle's material at the contact point, along t = n_radial rotated +90 deg; force on point = +tangent.f along t. Leave unconnected for frictionless contact. s is a history (quadrature) state starting at 0, not a configuration coordinate";
  SI.Position gap "Positive on free side";
  SI.Velocity normalSpeed = der(gap);
  SI.Position slip(start = 0, fixed = true) "Accumulated tangential slip";
protected
  Real sigma = if inside then -1 else 1;
  // Coordinate differences written out, not as intermediate dx, dy: with those, OMC's default backend reports contact graphs
  // with two or more independent loops as structurally singular (Pantelides; multi-ball contact, 2026-12-07).
  SI.Length r = sqrt((point.x - circle.x)^2 + (point.y - circle.y)^2);
  Real ex = (point.x - circle.x)/r "Radial unit vector";
  Real ey = (point.y - circle.y)/r;
  // One literal shapeType: an if-expression on the non-evaluated inside would be dropped from the visual export
  Shape disc(shapeType = "pipecylinder", r = {circle.x, circle.y, -drawDepth/2},
    lengthDirection = {0, 0, 1}, widthDirection = {1, 0, 0}, length = drawDepth,
    width = if inside then 2*(R + drawRing) else 2*R, height = if inside then 2*(R + drawRing) else 2*R,
    extra = if inside then R/(R + drawRing) else max(0, R - drawRing)/R, color = color) if animate;
initial equation
  assert(gap >= -1e-10, "PointCirclePort starts penetrating: check pose, R and inside");
equation
  assert(r > rMin, "PointCirclePort: point reached the circle centre");
  gap = sigma*(r - R);
  normal.s = gap;
  // Slip of the point relative to the circle-fixed material point it coincides with (at radius r), so the
  // tangential pair acts at one point and leaves no couple off the rim; on the rim r = R
  der(slip) = -ey*(der(point.x) - der(circle.x)) + ex*(der(point.y) - der(circle.y)) - r*der(circle.phi);
  tangent.s = slip;
  // Force on the point: normal.f along sigma*e (into free space) plus tangent.f along t = (-ey, ex)
  point.fx = -(normal.f*sigma*ex - tangent.f*ey);
  point.fy = -(normal.f*sigma*ey + tangent.f*ex);
  point.t = 0;
  // Reaction on the circle at the point (radius r): the radial part has no moment; the tangential part gives -r*tangent.f
  circle.fx = -point.fx;
  circle.fy = -point.fy;
  circle.t = r*tangent.f;
  annotation (Icon(graphics = {
    Ellipse(extent = {{-60, 60}, {60, -60}}, lineColor = {0, 0, 0}),
    Ellipse(extent = {{50, 70}, {70, 50}}, fillColor = {0, 0, 0}, fillPattern = FillPattern.Solid),
    Text(extent = {{-150, 110}, {150, 75}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Geometry only: connect <code>normal</code> (and, for friction, <code>tangent</code>) to a 1-D contact law such as
<code>Sollab.Mechanics.UnilateralStop1D</code> or MSL <code>ElastoGap</code>. Sign convention shared by all Sollab contact ports:
gap &gt; 0 means separation; a connected law sees the compressive normal force N = -flange.f and the tangential force on the point
F<sub>t</sub> = -flange.f.</p>
<p><code>inside</code> and <code>R</code> can be changed without rebuilding.</p>
<p>A frictionless disk of radius Rb on a circle of radius Ra is exactly this port with <code>R = Ra + Rb</code> (outside) or
<code>Ra - Rb</code> (inside). With friction or rolling use <code>CircleCirclePort</code>: this port applies no torque to the point body.</p>
<p>The ports start-check for no penetration, so a compliant law (ElastoGap) cannot start precompressed. The tangential pair
acts at the point itself (radius r; r = R in contact), with slip measured against the circle-fixed material point there, so the
port does no work of its own.</p>
<p>With <code>inside = true</code>, a free particle passing exactly through the circle centre stops the run (the radial direction is undefined there).</p>
</html>"));
end PointCirclePort;
