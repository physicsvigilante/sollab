within Sollab.Visualizers;
model SpringView
  "Native 3D helical coil spring visualizer connecting two world endpoints A and B (zero force)"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Radius coilRadius(min = 1e-4) = 0.055
    "Helix centerline radius (mapped to Shape.width for OpenModelica OSG & Quick3D renderers)";
  parameter SI.Radius wireRadius(min = 1e-4) = 0.012
    "Spring wire radius (mapped to Shape.height for OpenModelica OSG & Quick3D renderers)";
  parameter Integer windings(min = 1) = 7 "Number of helical windings (Shape.extra)";
  parameter Real fallbackDir[3] = {1.0, 0.0, 0.0}
    "Fallback unit axis when endpoints A and B coincide (|B - A| <= 1e-6)";
  parameter Real color[3] = {46, 138, 92} "RGB color in [0, 255]";
  parameter Real specularCoefficient = 0.45 "Surface specular reflection coefficient";

  SI.Position A[3] "Start endpoint in world frame";
  SI.Position B[3] "End endpoint in world frame";

  SI.Length L "Rendered coil length (clamped to >= 1e-6 for degenerate endpoints)";

protected
  SI.Position d[3];
  SI.Length rawL;
  Real u[3];
public
  // widthDirection = {0, 0, 1} is strictly orthogonal to every planar XY span (including vertical).
  Shape coil(
    shapeType = "spring",
    r = A,
    r_shape = {0.0, 0.0, 0.0},
    lengthDirection = u,
    widthDirection = {0.0, 0.0, 1.0},
    length = L,
    width = coilRadius,
    height = wireRadius,
    extra = windings,
    color = color,
    specularCoefficient = specularCoefficient);

equation
  d = B - A;
  rawL = sqrt(d[1] * d[1] + d[2] * d[2] + d[3] * d[3]);
  L = noEvent(max(rawL, 1e-6));
  u = if noEvent(rawL > 1e-6) then d / rawL else fallbackDir;

  annotation(
    Documentation(info = "<html>
<p>Zero-load 3D helical coil visualizer connecting world endpoints <code>A</code> and <code>B</code>
using <code>Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape(shapeType = &quot;spring&quot;)</code>.</p>
<p>Uses <code>widthDirection = {0, 0, 1}</code> so horizontal, inclined, and vertical planar springs
are all well-conditioned, and maps <code>coilRadius -&gt; width</code> and <code>wireRadius -&gt; height</code>
to match OpenModelica's OSG (<code>1.27.1</code>) and Qt Quick 3D (<code>1.28-dev</code>) spring
mesh generators. Physical spring forces remain strictly owned by the model's mechanical spring
components.</p>
</html>"));
end SpringView;
