within Sollab.Visualizers;
model DiskView
  "Zero-load planar disk/cylinder visualizer at exact outer radius with explicit contrasting radial spin spoke"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Radius radius(min = 1e-4) = 0.35 "Exact physical outer radius of the rolling/rotating cylinder";
  parameter SI.Length thickness(min = 1e-4) = 0.20 "Axial z thickness of the cylinder";
  parameter SI.Position zOffset = 0.0 "Out-of-plane z center offset";
  parameter Real color[3] = {196, 102, 58} "Disk body RGB color in [0, 255]";
  parameter Real hubColor[3] = {62, 74, 90} "Center axle marker RGB color in [0, 255]";
  parameter Real spokeColor[3] = {244, 246, 250} "Radial spin marker RGB color in [0, 255]";
  parameter Boolean showSpoke = true "Show radial spin spoke marker at angle phi" annotation(Evaluate = true);
  parameter Real specularCoefficient = 0.4 "Surface specular reflection coefficient";

  SI.Position x "World x coordinate of disk center";
  SI.Position y "World y coordinate of disk center";
  SI.Angle phi = 0.0 "Absolute counter-clockwise rotation angle (rad)";

protected
  Real c = cos(phi);
  Real s = sin(phi);
  SI.Radius hubRadius = min(0.16 * radius, 0.045);
public
  Shape disc(
    shapeType = "cylinder",
    r = {x, y, zOffset - thickness / 2.0},
    r_shape = {0.0, 0.0, 0.0},
    lengthDirection = {0.0, 0.0, 1.0},
    widthDirection = {1.0, 0.0, 0.0},
    length = thickness,
    width = 2.0 * radius,
    height = 2.0 * radius,
    color = color,
    specularCoefficient = specularCoefficient);
  Shape hub(
    shapeType = "cylinder",
    r = {x, y, zOffset - 0.56 * thickness},
    r_shape = {0.0, 0.0, 0.0},
    lengthDirection = {0.0, 0.0, 1.0},
    widthDirection = {1.0, 0.0, 0.0},
    length = 1.12 * thickness,
    width = 2.0 * hubRadius,
    height = 2.0 * hubRadius,
    color = hubColor,
    specularCoefficient = 0.5);
  // Explicit radial spoke visible on both front and back faces (Qt Quick 3D ignores cylinder `extra` stripes).
  // Cap width at 0.50*radius so far corner sqrt(0.94^2 + 0.25^2)*R = 0.973*R stays strictly inside the rim for all R.
  Shape spoke(
    shapeType = "box",
    r = {x, y, zOffset},
    r_shape = {0.0, 0.0, 0.0},
    lengthDirection = {c, s, 0.0},
    widthDirection = {-s, c, 0.0},
    length = 0.94 * radius,
    width = min(max(0.09 * radius, 0.012), 0.50 * radius),
    height = 1.08 * thickness,
    color = spokeColor,
    specularCoefficient = 0.5) if showSpoke;

  annotation(
    Documentation(info = "<html>
<p>Zero-load planar cylinder/disk visualizer rendered at its exact physical outer
<code>radius</code> with an optional contrasting radial spoke (<code>showSpoke = true</code>
by default; set <code>showSpoke = false</code> for point beads/particles) driven by solved
counter-clockwise angle <code>phi</code>.</p>
<p>Intended for rolling, slipping, and rotating bodies where contact seating
(<code>y_center = y_surface + radius</code>) and spin visibility matter (Qt Quick 3D
ignores MSL cylinder <code>extra</code> stripe attributes). Reserve
<code>Sollab.Visualizers.SheaveView</code> for routed rope sheaves that require
chord-sagitta clearance.</p>
</html>"));
end DiskView;
