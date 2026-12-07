within Sollab.Mechanics;
model PointLinePort "Contact geometry between a point and a line carried by a frame (optionally a finite surface): normal gap flange and tangential slip flange"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  parameter SI.Length sMin = -Modelica.Constants.inf "Surface start along the line's local x (finite surface: contact only where sMin <= s <= sMax)";
  parameter SI.Length sMax = Modelica.Constants.inf "Surface end along the line's local x";
  parameter SI.Length sTol = 1e-9 "Numerical tolerance of the surface ends (a pose exactly at an end counts as over the surface; not a geometric extension)";
  parameter Boolean animate = true "Draw the surface (visual only)" annotation(Evaluate = true);
  parameter SI.Length drawLength = 2 "Drawn length where the surface is unbounded";
  parameter SI.Length drawThickness = 0.02 "Drawn thickness below the surface";
  parameter SI.Length drawDepth = 0.4 "Drawn depth out of the plane";
  parameter Real color[3] = {155, 155, 155} "Surface colour";
  PlanarMechanics.Interfaces.Frame_a line "Local x follows line, +y points into free space";
  PlanarMechanics.Interfaces.Frame_b point "Use FixedTranslation to locate an eccentric tip";
  Modelica.Mechanics.Translational.Interfaces.Flange_a datum;
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on point = +normal.f along the outward normal";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "s = position of the point along the line's local x; force on point = +tangent.f along it. Leave unconnected for frictionless contact";
  SI.Position gap "Positive on free side (signed distance from the line)";
  SI.Velocity normalSpeed = der(gap);
  Modelica.Blocks.Interfaces.BooleanOutput onSurface = tangent.s >= sMin - sTol and tangent.s <= sMax + sTol "Point lies over the finite surface: connect to the law's available input";
protected
  // Coordinate differences written out, not as intermediate dx, dy: with those, OMC's default backend reports contact graphs
  // with two or more independent loops as structurally singular (Pantelides; multi-ball contact, 2026-12-07).
  Real nx = -sin(line.phi);
  Real ny = cos(line.phi);
  parameter SI.Length s0 = if sMin > -Modelica.Constants.inf then sMin elseif sMax < Modelica.Constants.inf then sMax - drawLength else -drawLength/2;
  parameter SI.Length s1 = if sMax < Modelica.Constants.inf then sMax else s0 + drawLength;
  Shape surface(shapeType = "box", r = {line.x + s0*ny - drawThickness/2*nx, line.y - s0*nx - drawThickness/2*ny, 0},
    lengthDirection = {ny, -nx, 0}, widthDirection = {nx, ny, 0}, length = s1 - s0, width = drawThickness,
    height = drawDepth, color = color) if animate;
initial equation
  assert(gap >= -1e-10 or not onSurface, "PointLinePort starts behind line (over its span): check pose and outward normal");
equation
  gap = nx*(point.x - line.x) + ny*(point.y - line.y);
  datum.s = 0;
  normal.s = gap;
  tangent.s = ny*(point.x - line.x) - nx*(point.y - line.y);
  point.fx = -(normal.f*nx + tangent.f*ny);
  point.fy = -(normal.f*ny - tangent.f*nx);
  point.t = 0;
  line.fx = -point.fx;
  line.fy = -point.fy;
  line.t = (point.x - line.x)*line.fy - (point.y - line.y)*line.fx;
  annotation (Icon(graphics = {
    Line(points = {{-90, -40}, {90, -40}}, thickness = 1),
    Ellipse(extent = {{-10, -20}, {10, -40}}, fillColor = {0, 0, 0}, fillPattern = FillPattern.Solid),
    Text(extent = {{-150, 60}, {150, 20}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Geometry only: connect <code>normal</code> to a contact law (<code>UnilateralStop1D</code>, MSL <code>ElastoGap</code>) and,
for friction, <code>tangent</code> to MSL <code>Brake</code>. With finite <code>sMin</code>/<code>sMax</code> the surface ends there:
connect <code>onSurface</code> to the law's <code>available</code> input (<code>useAvailable = true</code>); a point in contact that
passes an end is then released and flies free, and a point arriving over the surface from above makes contact. Arrival across an end from below the surface level is an edge contact, which is not modelled.
<code>animate</code> draws the surface (finite part, or <code>drawLength</code> of an unbounded line) in OMEdit's 3-D view.</p>
</html>"));
end PointLinePort;
