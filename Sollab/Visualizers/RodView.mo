within Sollab.Visualizers;
model RodView
  "Native 3D cylinder segment connecting two 3D world points A and B"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Radius radius(min = 1e-4) = 0.015 "Cylinder radius";
  parameter Real color[3] = {42, 52, 66} "RGB color in [0, 255]";
  parameter Real specularCoefficient = 0.5 "Surface specular reflection coefficient";
  parameter Boolean visible = true "Render this cylinder segment" annotation(Evaluate = true);

  SI.Position A[3] "Start point in world frame";
  SI.Position B[3] "End point in world frame";

protected
  SI.Position d[3];
  SI.Length L;
  Shape cyl(
    shapeType = "cylinder",
    r = A,
    lengthDirection = d,
    widthDirection = {0, 0, 1},
    length = L,
    width = 2 * radius,
    height = 2 * radius,
    color = color,
    specularCoefficient = specularCoefficient) if visible;

equation
  d = B - A;
  L = max(sqrt(d[1] * d[1] + d[2] * d[2] + d[3] * d[3]), 1e-6);

  annotation(
    Documentation(info = "<html>
<p>Renders a cylinder from world point <code>A</code> to world point <code>B</code>
using <code>Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape</code>.</p>
</html>"));
end RodView;
