within Sollab.Mechanics;
model PointLinePort "Contact geometry between a point and a frame-fixed infinite line: normal gap flange and tangential slip flange"
  import SI = Modelica.Units.SI;
  PlanarMechanics.Interfaces.Frame_a line "Local x follows line, +y points into free space";
  PlanarMechanics.Interfaces.Frame_b point "Use FixedTranslation to locate an eccentric tip";
  Modelica.Mechanics.Translational.Interfaces.Flange_a datum;
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal "s = gap; force on point = +normal.f along the outward normal";
  Modelica.Mechanics.Translational.Interfaces.Flange_b tangent "s = position of the point along the line's local x; force on point = +tangent.f along it. Leave unconnected for frictionless contact";
  SI.Position gap "Positive on free side";
  SI.Velocity normalSpeed = der(gap);
protected
  SI.Position dx = point.x - line.x;
  SI.Position dy = point.y - line.y;
  Real nx = -sin(line.phi);
  Real ny = cos(line.phi);
initial equation
  assert(gap >= -1e-10, "PointLinePort starts behind line: check pose and outward normal");
equation
  gap = nx*dx + ny*dy;
  datum.s = 0;
  normal.s = gap;
  tangent.s = ny*dx - nx*dy;
  point.fx = -(normal.f*nx + tangent.f*ny);
  point.fy = -(normal.f*ny - tangent.f*nx);
  point.t = 0;
  line.fx = -point.fx;
  line.fy = -point.fy;
  line.t = dx*line.fy - dy*line.fx;
end PointLinePort;
