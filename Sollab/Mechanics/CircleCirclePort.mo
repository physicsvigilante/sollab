within Sollab.Mechanics;
model CircleCirclePort "Contact geometry between a circle (or circular arc) carried by a frame and a disk outside or inside it: normal gap flange and rolling-slip flange"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  parameter SI.Radius Ra = 1 "Radius of the circle carried by frame circle";
  parameter SI.Radius Rb = 0.1 "Disk radius (0: a point, as PointCirclePort)";
  parameter Boolean inside = false "= true: disk inside the circle (bowl, recess, hoop, loop); false: outside (dome, cylinder, another disk)";
  parameter SI.Angle thetaMid = 0 "Arc centre direction in the circle frame (e.g. -pi/2: the lower half)";
  parameter SI.Angle halfSpan = Modelica.Constants.pi "Arc half-width (pi: full circle); contact only while the disk is over the arc";
  parameter SI.Length rMin = 1e-9 "Guard against coincident centres";
  parameter SI.Angle spanTol = 1e-9 "Numerical tolerance of the arc ends (a pose exactly at an end counts as on the arc; not a geometric extension)";
  parameter Boolean animate = true "Draw the circle (or arc) and the disk with a spoke (visual only)" annotation(Evaluate = true);
  parameter Boolean drawSurface = true "Draw the circle or arc" annotation(Evaluate = true);
  parameter Boolean drawDisk = true "Draw the disk (false on all but one port when a disk touches several surfaces)" annotation(Evaluate = true);
  parameter SI.Length drawRing = 0.03 "Drawn thickness of a full circle";
  parameter Real drawArcThickness = 0.06 "Drawn thickness of a finite arc as a fraction of Ra (nearest of 0.005, 0.02, 0.06, 0.15)" annotation(Evaluate = true);
  parameter SI.Length drawDepth = 0.4 "Drawn depth of the disk out of the plane";
  parameter Real color[3] = {155, 155, 155} "Circle colour";
  parameter Real diskColor[3] = {70, 110, 170} "Disk colour";
  PlanarMechanics.Interfaces.Frame_a circle "Circle centre; the circle moves and turns with this frame";
  PlanarMechanics.Interfaces.Frame_b disk "Disk centre";
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on disk = +normal.f along the normal into free space";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "der(s) = slip of the disk's material contact point relative to the circle's, along t = e rotated +90 deg (e from circle centre to disk centre); force on disk = +tangent.f along t, at the contact point. Leave unconnected for frictionless contact. s is a history (quadrature) state starting at 0: do not connect a spring or Fixed";
  SI.Position gap "Positive on free side (clearance between the circle and the disk)";
  SI.Velocity normalSpeed = der(gap);
  SI.Position slip(start = 0, fixed = true) "Accumulated slip";
  Modelica.Blocks.Interfaces.BooleanOutput onSurface = halfSpan >= Modelica.Constants.pi - 1e-12 or
    abs(atan2(ey*cos(circle.phi + thetaMid) - ex*sin(circle.phi + thetaMid), ex*cos(circle.phi + thetaMid) + ey*sin(circle.phi + thetaMid)))
    <= halfSpan + spanTol "Disk lies over the arc (angle from the arc centre direction, exact at every span): connect to the law's available input";
protected
  Real sigma = if inside then -1 else 1;
  SI.Length Reff = Ra + sigma*Rb "Centre distance at contact";
  // Coordinate differences written out, not as intermediate dx, dy: with those, OMC's default backend reports contact graphs
  // with two or more independent loops as structurally singular (Pantelides; multi-ball contact, 2026-12-07).
  SI.Length r = sqrt((disk.x - circle.x)^2 + (disk.y - circle.y)^2);
  Real ex = (disk.x - circle.x)/r "Unit vector from circle centre to disk centre";
  Real ey = (disk.y - circle.y)/r;
  SI.Length ra = Ra*r/Reff "Lever arm of the contact point from the circle centre (Ra at contact)";
  SI.Length rb = Rb*r/Reff "Lever arm from the disk centre (Rb at contact); ra + sigma*rb = r, so both bodies share one contact point";
  // Full circle: one native ring. A finite arc: a smooth band from shipped meshes (ArcSurfaceView), exact at Ra. One literal
  // shapeType each: an if-expression on the non-evaluated inside would be dropped from the visual export. Switching between
  // full circle and arc, or changing halfSpan, needs a rebuild when drawn.
  Shape ring(shapeType = "pipecylinder", r = {circle.x, circle.y, -drawDepth/2}, lengthDirection = {0, 0, 1}, widthDirection = {1, 0, 0},
    length = drawDepth, width = if inside then 2*(Ra + drawRing) else 2*Ra, height = if inside then 2*(Ra + drawRing) else 2*Ra,
    extra = if inside then Ra/(Ra + drawRing) else max(0, Ra - drawRing)/Ra, color = color)
    if animate and drawSurface and halfSpan >= Modelica.Constants.pi - 1e-12;
  Sollab.Visualizers.ArcSurfaceView surface(R = Ra, inside = inside, span = 2*halfSpan, thickness = drawArcThickness, depth = drawDepth,
    color = color, center = {circle.x, circle.y}, startAngle = circle.phi + thetaMid - halfSpan)
    if animate and drawSurface and halfSpan < Modelica.Constants.pi - 1e-12;
  Shape wheel(shapeType = "cylinder", r = {disk.x, disk.y, -drawDepth/2}, lengthDirection = {0, 0, 1}, widthDirection = {1, 0, 0},
    length = drawDepth, width = 2*Rb, height = 2*Rb, color = diskColor) if animate and drawDisk;
  Shape spoke(shapeType = "box", r = {disk.x, disk.y, drawDepth/2}, lengthDirection = {cos(disk.phi), sin(disk.phi), 0},
    widthDirection = {-sin(disk.phi), cos(disk.phi), 0}, length = Rb, width = Rb/8, height = 0.01, color = {240, 240, 240}) if animate and drawDisk;
initial equation
  assert(Ra > 0 and Rb >= 0 and Reff > rMin, "CircleCirclePort: needs Ra > 0, Rb >= 0 and, when inside, Rb < Ra");
  assert(gap >= -1e-10 or not onSurface, "CircleCirclePort starts penetrating (over the arc): check pose, Ra, Rb and inside");
equation
  assert(r > rMin, "CircleCirclePort: the disk centre reached the circle centre");
  gap = sigma*(r - Reff);
  normal.s = gap;
  // Slip of the disk's material point relative to the circle's at the shared contact point C_circle + ra*e
  der(slip) = -ey*(der(disk.x) - der(circle.x)) + ex*(der(disk.y) - der(circle.y)) - ra*der(circle.phi) - sigma*rb*der(disk.phi);
  tangent.s = slip;
  // Force on the disk: normal.f along sigma*e (into free space) plus tangent.f along t = (-ey, ex), at the contact point
  disk.fx = -(normal.f*sigma*ex - tangent.f*ey);
  disk.fy = -(normal.f*sigma*ey + tangent.f*ex);
  disk.t = sigma*rb*tangent.f;
  // Equal and opposite force on the circle at the same point
  circle.fx = -disk.fx;
  circle.fy = -disk.fy;
  circle.t = ra*tangent.f;
  annotation (Icon(graphics = {
    Ellipse(extent = {{-70, 70}, {70, -70}}, lineColor = {0, 0, 0}),
    Ellipse(extent = {{20, 50}, {60, 10}}, lineColor = {0, 0, 0}, fillColor = {70, 110, 170}, fillPattern = FillPattern.Solid),
    Text(extent = {{-150, 120}, {150, 80}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Geometry only. Connect <code>normal</code> to <code>UnilateralStop1D</code> (impact, sustained contact, separation) and, for
friction or rolling, <code>tangent</code> to MSL <code>Brake</code> driven by the law's <code>fn</code>, exactly as for
<code>CircleLinePort</code>. Stick of the brake is rolling without slip; both bodies may move and turn.
<code>inside</code>, <code>Ra</code> and <code>Rb</code> can be changed without rebuilding.</p>
<p>Both bodies are loaded at one shared point, at lever arms scaled with the centre distance (<code>Ra</code>, <code>Rb</code> at contact),
so the port does no work of its own and conserves angular momentum exactly, also during a finite impact pulse.
<code>Rb = 0</code> reproduces <code>PointCirclePort</code>.</p>
<p><b>Finite arcs</b> (bowl, recess, dome): <code>thetaMid</code>/<code>halfSpan</code> and
<code>connect(port.onSurface, law.available)</code> with <code>useAvailable = true</code>; the disk is released when its centre passes an
arc end (point-of-release idealisation: no pivot about the rim). Put the ends at the real edges (e.g. <code>halfSpan = pi/2</code> for a recess with vertical rims): a pose exactly at an end is on the arc within <code>spanTol</code>; never extend the arc past a vertical edge, which tilts the release. The surface is one-sided (see <code>UnilateralStop1D</code>). <code>halfSpan</code> is structural (a rebuild to change it).</p>
<p><b>Ideal rolling against Coulomb friction:</b> a textbook &quot;rolls without slipping&quot; is modelled with a large
<code>Brake.cgeo</code> (e.g. 1e4) driven by <code>law.fn</code>; check that the brake's heat is near zero. Do not lock the brake with a
constant input: it would keep gripping after separation. Where the normal force starts at zero (a disk released against a vertical
wall), any finite friction coefficient slips at first; this is physics, not a numerical error.</p>
<p>Scope as for the other ports: no statically indeterminate seats (e.g. two pinned axles at exactly Ra + Rb: load one through a
Prismatic with a force), no overlapping impacts on one body, Painlev&eacute; checked per mechanism.</p>
</html>"));
end CircleCirclePort;
