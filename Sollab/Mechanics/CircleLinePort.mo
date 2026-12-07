within Sollab.Mechanics;
model CircleLinePort "Contact geometry between a circle (disk, wheel) and a line carried by a frame (optionally a finite surface): normal gap flange and rolling-slip flange"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  parameter SI.Radius R = 0.5 "Circle radius about the disk frame origin";
  parameter SI.Length sMin = -Modelica.Constants.inf "Surface start along the line's local x (finite surface: contact only while the centre is over sMin <= s <= sMax)";
  parameter SI.Length sMax = Modelica.Constants.inf "Surface end along the line's local x";
  parameter SI.Length sTol = 1e-9 "Numerical tolerance of the surface ends (a pose exactly at an end counts as over the surface; not a geometric extension)";
  parameter Boolean animate = true "Draw the surface and the disk with a spoke (visual only)" annotation(Evaluate = true);
  parameter Boolean drawSurface = true "Draw the surface (e.g. false where a separate view already draws it)" annotation(Evaluate = true);
  parameter Boolean drawDisk = true "Draw the disk (false on all but one port when a disk touches several surfaces)" annotation(Evaluate = true);
  parameter SI.Length drawLength = 2 "Drawn length where the surface is unbounded";
  parameter SI.Length drawThickness = 0.02 "Drawn thickness below the surface";
  parameter SI.Length drawDepth = 0.4 "Drawn depth out of the plane";
  parameter Real color[3] = {155, 155, 155} "Surface colour";
  parameter Real diskColor[3] = {70, 110, 170} "Disk colour";
  PlanarMechanics.Interfaces.Frame_a line "Local x follows line, +y points into free space; the line may move and turn";
  PlanarMechanics.Interfaces.Frame_b disk "Circle centre";
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on disk = +normal.f along the outward normal";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "s = rolling coordinate; der(s) = slip of the disk's material contact point relative to the line's, along the line's local x; force on disk = +tangent.f along it, at the contact point. Leave unconnected for frictionless contact";
  SI.Position gap "Positive on free side (signed clearance from the line)";
  SI.Velocity normalSpeed = der(gap);
  Modelica.Blocks.Interfaces.BooleanOutput onSurface = sc >= sMin - sTol and sc <= sMax + sTol "Disk centre lies over the finite surface: connect to the law's available input";
protected
  // Coordinate differences written out, not as intermediate dx, dy: with those, OMC's default backend reports contact graphs
  // with two or more independent loops as structurally singular (Pantelides; multi-ball contact, 2026-12-07).
  Real tx = cos(line.phi);
  Real ty = sin(line.phi);
  SI.Position sc = tx*(disk.x - line.x) + ty*(disk.y - line.y) "Centre position along the line";
  parameter SI.Length s0 = if sMin > -Modelica.Constants.inf then sMin elseif sMax < Modelica.Constants.inf then sMax - drawLength else -drawLength/2;
  parameter SI.Length s1 = if sMax < Modelica.Constants.inf then sMax else s0 + drawLength;
  Shape surface(shapeType = "box", r = {line.x + s0*tx + drawThickness/2*ty, line.y + s0*ty - drawThickness/2*tx, 0},
    lengthDirection = {tx, ty, 0}, widthDirection = {-ty, tx, 0}, length = s1 - s0, width = drawThickness,
    height = drawDepth, color = color) if animate and drawSurface;
  Shape wheel(shapeType = "cylinder", r = {disk.x, disk.y, -drawDepth/2}, lengthDirection = {0, 0, 1}, widthDirection = {1, 0, 0},
    length = drawDepth, width = 2*R, height = 2*R, color = diskColor) if animate and drawDisk;
  Shape spoke(shapeType = "box", r = {disk.x, disk.y, drawDepth/2}, lengthDirection = {cos(disk.phi), sin(disk.phi), 0},
    widthDirection = {-sin(disk.phi), cos(disk.phi), 0}, length = R, width = R/8, height = 0.01, color = {240, 240, 240}) if animate and drawDisk;
initial equation
  assert(gap >= -1e-10 or not onSurface, "CircleLinePort starts penetrating (over the surface): check pose, R and outward normal");
equation
  gap = -ty*(disk.x - line.x) + tx*(disk.y - line.y) - R;
  normal.s = gap;
  // Rolling coordinate (mech_sb planar_contact_kinematics): its rate is the material slip at the contact point,
  // also on a moving, turning line
  tangent.s = sc + R*(disk.phi - line.phi);
  // Force on the disk N*n + Ft*t acts at the contact point Q = C - R*n
  disk.fx = -(-normal.f*ty + tangent.f*tx);
  disk.fy = -(normal.f*tx + tangent.f*ty);
  disk.t = -R*tangent.f;
  line.fx = -disk.fx;
  line.fy = -disk.fy;
  line.t = normal.f*sc - tangent.f*gap;
  annotation (Icon(graphics = {
    Line(points = {{-90, -40}, {90, -40}}, thickness = 1),
    Ellipse(extent = {{-40, 40}, {40, -40}}, lineColor = {0, 0, 0}),
    Line(points = {{0, 0}, {0, -40}}, pattern = LinePattern.Dash),
    Text(extent = {{-150, 90}, {150, 50}}, textString = "%name", textColor = {0, 0, 255})}),
    Documentation(info = "<html>
<p>Geometry only. Connect <code>normal</code> to a contact law (<code>UnilateralStop1D</code>, or MSL <code>ElastoGap</code>) and,
for friction or rolling, <code>tangent</code> to a tangential law; stick of the tangential law is rolling without slip.
With finite <code>sMin</code>/<code>sMax</code>, connect <code>onSurface</code> to the law's <code>available</code> input; the disk is then released when its centre passes an end (point-of-release idealisation:
the pivot about the edge is not modelled). <code>animate</code> draws the surface and the disk with a spoke that shows its rotation; <code>drawSurface</code> and
<code>drawDisk</code> switch each part separately (a disk touching two surfaces: <code>drawDisk = false</code> on one port).
Sign convention as for all Sollab contact ports: a connected law sees the compressive normal force N = -flange.f and the
tangential force on the disk F<sub>t</sub> = -flange.f. The rolling coordinate follows mech_sb's rotating-face formulation,
so the line may be carried by a moving, rotating body.</p>
</html>"));
end CircleLinePort;
