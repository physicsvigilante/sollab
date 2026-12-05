within Sollab.Mechanics;
model CircleLinePort "Contact geometry between a circle (disk, wheel) and a frame-fixed infinite line: normal gap flange and rolling-slip flange"
  import SI = Modelica.Units.SI;
  parameter SI.Radius R = 0.5 "Circle radius about the disk frame origin";
  PlanarMechanics.Interfaces.Frame_a line "Local x follows line, +y points into free space; the line may move and turn";
  PlanarMechanics.Interfaces.Frame_b disk "Circle centre";
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on disk = +normal.f along the outward normal";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "s = rolling coordinate; der(s) = slip of the disk's material contact point relative to the line's, along the line's local x; force on disk = +tangent.f along it, at the contact point. Leave unconnected for frictionless contact";
  SI.Position gap "Positive on free side";
  SI.Velocity normalSpeed = der(gap);
protected
  SI.Position dx = disk.x - line.x;
  SI.Position dy = disk.y - line.y;
  Real tx = cos(line.phi);
  Real ty = sin(line.phi);
  SI.Position sc = tx*dx + ty*dy "Centre position along the line";
initial equation
  assert(gap >= -1e-10, "CircleLinePort starts penetrating: check pose, R and outward normal");
equation
  gap = -ty*dx + tx*dy - R;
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
Sign convention as for all Sollab contact ports: a connected law sees the compressive normal force N = -flange.f and the
tangential force on the disk F<sub>t</sub> = -flange.f. The rolling coordinate follows mech_sb's rotating-face formulation,
so the line may be carried by a moving, rotating body.</p>
</html>"));
end CircleLinePort;
