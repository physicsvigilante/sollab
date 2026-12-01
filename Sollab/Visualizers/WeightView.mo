within Sollab.Visualizers;
model WeightView
  "Hanging rectangular weight block whose top-center face sits exactly at (x, yTop, zOffset)"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Length width(min = 1e-3) = 0.28 "Horizontal x width";
  parameter SI.Length height(min = 1e-3) = 0.24 "Vertical y height";
  parameter SI.Length depth(min = 1e-3) = 0.20 "Out-of-plane z depth";
  parameter Real color[3] = {191, 93, 58} "RGB color in [0, 255]";
  parameter Real specularCoefficient = 0.35 "Surface specular reflection coefficient";
  parameter SI.Position zOffset = 0 "Out-of-plane z offset";

  SI.Position x "Horizontal world x of top-center attachment";
  SI.Position yTop "Vertical world y of exact top face attachment (0.00 m gap)";

protected
  // For Advanced.Shape(shapeType="box") with lengthDirection={1,0,0}, widthDirection={0,1,0},
  // r is the center of the left face (x_min, y_center, z_center), so top face is at r[2] + width/2.
  Shape boxShape(
    shapeType = "box",
    r = {x - width / 2, yTop - height / 2, zOffset},
    lengthDirection = {1, 0, 0},
    widthDirection = {0, 1, 0},
    length = width,
    width = height,
    height = depth,
    color = color,
    specularCoefficient = specularCoefficient);

  annotation(
    Documentation(info = "<html>
<p>Renders a rectangular hanging block with exact zero-gap top-center attachment at
<code>(x, yTop, zOffset)</code>, accounting for <code>Advanced.Shape</code> box centering
along <code>widthDirection</code>.</p>
</html>"));
end WeightView;
