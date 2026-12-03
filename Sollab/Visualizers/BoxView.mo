within Sollab.Visualizers;
model BoxView
  "Frame-oriented planar rectangular box with explicit local center seating relative to pose (x, y, phi)"
  import SI = Modelica.Units.SI;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Length length(min = 1e-4) = 0.34 "Dimension along local +x axis (angle phi)";
  parameter SI.Length height(min = 1e-4) = 0.22 "Dimension along local +y axis (angle phi + pi/2)";
  parameter SI.Length depth(min = 1e-4) = 0.20 "Out-of-plane z thickness";
  parameter SI.Position centerLocal[3] = {0.0, 0.0, 0.0}
    "Box center in local {x, y, z} relative to (x, y, 0): {0,0,0}=centered, {0,height/2,0}=bottom-seated, {length/2,-height/2,0}=top-seated plate [0,length]";
  parameter Real color[3] = {178, 86, 52} "RGB color in [0, 255]";
  parameter Real specularCoefficient = 0.35 "Surface specular reflection coefficient";

  SI.Position x "World x coordinate of reference pose origin (unbound; bind via modifier or equation)";
  SI.Position y "World y coordinate of reference pose origin (unbound; bind via modifier or equation)";
  SI.Angle phi = 0.0 "In-plane orientation angle (rad) of local +x axis (default-bound to 0.0; override via component modifier, not equation)";

protected
  Real c = cos(phi);
  Real s = sin(phi);
  SI.Position xStartLocal = centerLocal[1] - length / 2.0;
  SI.Position yMidLocal = centerLocal[2];
public
  // Advanced.Shape("box") starts at the midpoint of its -x face along lengthDirection
  // and is centered along widthDirection (in-plane height) and heightDirection (z depth).
  Shape boxShape(
    shapeType = "box",
    r = {x + c * xStartLocal - s * yMidLocal,
         y + s * xStartLocal + c * yMidLocal,
         centerLocal[3]},
    r_shape = {0.0, 0.0, 0.0},
    lengthDirection = {c, s, 0.0},
    widthDirection = {-s, c, 0.0},
    length = length,
    width = height,
    height = depth,
    color = color,
    specularCoefficient = specularCoefficient);

  annotation(
    Documentation(info = "<html>
<p>Zero-load planar box visualizer driven by pose <code>(x, y, phi)</code> and local box center
<code>centerLocal[3]</code> using <code>Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape</code>.</p>
<p>Common seating conventions:</p>
<ul>
  <li>COM-centered block: <code>centerLocal = {0, 0, 0}</code> (bottom face at local <code>-height/2</code>)</li>
  <li>Surface-seated block on datum <code>y_local = 0</code>: <code>centerLocal = {0, height/2, 0}</code></li>
  <li>Top-seated ramp/plank on datum <code>y_local = 0</code> spanning <code>[0, L]</code>:
      <code>centerLocal = {L/2, -thickness/2, z}</code></li>
  <li>Hanging weight with top-center at <code>(x, y)</code>: <code>centerLocal = {0, -height/2, 0}</code></li>
</ul>
<p>All dimensions, offsets, and orientation angles remain runtime-editable for warm
<code>-override</code> / OMEdit <code>resimulate</code> without recompilation.</p>
<p><strong>Binding rule:</strong> <code>phi</code> carries a default binding of <code>0.0</code>
so horizontal boxes may omit it, whereas <code>x</code> and <code>y</code> are unbound. Always
supply a non-zero orientation as a component modifier (<code>BoxView v(x = ..., y = ..., phi = ...)</code>);
assigning <code>v.phi = ...</code> in an <code>equation</code> section over-determines the model.</p>
</html>"));
end BoxView;
