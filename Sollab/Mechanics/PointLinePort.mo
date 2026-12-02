within Sollab.Mechanics;
model PointLinePort "Frictionless normal port between a point and a frame-fixed infinite line"
  import SI = Modelica.Units.SI;
  PlanarMechanics.Interfaces.Frame_a line "Local x follows line, +y points into free space";
  PlanarMechanics.Interfaces.Frame_b point "Use FixedTranslation to locate an eccentric tip";
  Modelica.Mechanics.Translational.Interfaces.Flange_a datum;
  Modelica.Mechanics.Translational.Interfaces.Flange_b normal;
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
  point.fx = -normal.f*nx;
  point.fy = -normal.f*ny;
  point.t = 0;
  line.fx = -point.fx;
  line.fy = -point.fy;
  line.t = dx*line.fy - dy*line.fx;
end PointLinePort;
