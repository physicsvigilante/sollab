within Sollab.Visualizers;
model SphereView
  "Zero-load 3-D sphere visualizer with orthogonal equatorial spin bands so rolling rotation is unmistakable in OMEdit"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Radius R(min = 1e-6) = 0.08 "Sphere physical radius";
  parameter Real color[3] = {65, 115, 190} "Sphere RGB colour in [0, 255]";
  parameter Real bandColor[3] = {240, 240, 240} "Equatorial spin-band RGB colour in [0, 255]";
  parameter Real specularCoefficient = 0.5;
  parameter Boolean showBands = true "= true: draw two orthogonal meridian rings so 3-D rolling spin is visible" annotation(Evaluate = true);

  MB.Interfaces.Frame_a frame_a "Sphere centre frame";
protected
  Real ex[3] = Frames.resolve1(frame_a.R, {1.0, 0.0, 0.0});
  Real ey[3] = Frames.resolve1(frame_a.R, {0.0, 1.0, 0.0});
  Real ez[3] = Frames.resolve1(frame_a.R, {0.0, 0.0, 1.0});
  // Advanced.Shape("sphere") spans [0, length] along +lengthDirection (ex), so its center is at r + R*ex.
  // Subtract R*ex so the rendered sphere is centered at frame_a.r_0 (co-centered with band1 and band2).
  Shape ball(
    shapeType = "sphere",
    r = frame_a.r_0 - R*ex,
    lengthDirection = ex,
    widthDirection = ey,
    length = 2*R,
    width = 2*R,
    height = 2*R,
    color = color,
    specularCoefficient = specularCoefficient);
  Shape band1(
    shapeType = "cylinder",
    r = frame_a.r_0 - 0.06*R*ez,
    lengthDirection = ez,
    widthDirection = ex,
    length = 0.12*R,
    width = 2.02*R,
    height = 2.02*R,
    color = bandColor,
    specularCoefficient = 0.3) if showBands;
  Shape band2(
    shapeType = "cylinder",
    r = frame_a.r_0 - 0.06*R*ex,
    lengthDirection = ex,
    widthDirection = ey,
    length = 0.12*R,
    width = 2.02*R,
    height = 2.02*R,
    color = bandColor,
    specularCoefficient = 0.3) if showBands;
equation
  frame_a.f = zeros(3);
  frame_a.t = zeros(3);
  annotation(
    Documentation(info = "<html>
<p>Zero-load 3-D sphere visualizer at exact radius <code>R</code> with optional orthogonal spin
bands so 3-D rolling and spin are immediately visible in OMEdit Qt Quick 3D.</p>
</html>"));
end SphereView;
