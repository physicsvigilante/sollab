within Sollab.Visualizers;
model CircularVGrooveView
  "Zero-load circular V-groove ring visualizer z = |rho - Rc|*tan(alpha); vertex-exact under affine warm-override with CircularVGroovePort3D"
  import SI = Modelica.Units.SI;
  import MB = Modelica.Mechanics.MultiBody;
  import Frames = Modelica.Mechanics.MultiBody.Frames;
  import Shape = Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;

  parameter SI.Radius Rc(min = 1e-6) = 1.0 "Groove centreline radius (bind to same knob as CircularVGroovePort3D.Rc)";
  parameter SI.Angle alpha(min = 1e-4, max = 1.56) = 0.6 "Flank inclination angle from horizontal (bind to CircularVGroovePort3D.alpha)";
  parameter Real color[3] = {155, 165, 180} "Ring RGB colour in [0, 255]";
  parameter Real specularCoefficient = 0.5;
  final parameter SI.Length vMaxMatch = 0.25*Rc/cos(alpha) "Exact flank generator length represented by the canonical unit ring";

  MB.Interfaces.Frame_a frame_a "Carrier frame (stationary, rotating, or freely moving)";
protected
  Shape ring(
    shapeType = "modelica://Sollab/Resources/Meshes/tracks/unit_vgroove_ring.stl",
    r = frame_a.r_0,
    lengthDirection = Frames.resolve1(frame_a.R, {1.0, 0.0, 0.0}),
    widthDirection = Frames.resolve1(frame_a.R, {0.0, 1.0, 0.0}),
    length = Rc,
    width = Rc,
    height = Rc*tan(alpha),
    extra = 1,
    color = color,
    specularCoefficient = specularCoefficient);
equation
  frame_a.f = zeros(3);
  frame_a.t = zeros(3);
  annotation(
    Documentation(info = "<html>
<p>Zero-load 3-D visualizer for a full-ring closed circular V-groove
<code>z = |rho - Rc|*tan(alpha)</code> using the shipped canonical watertight mesh
<code>unit_vgroove_ring.stl</code> affine-scaled by <code>(Rc, Rc, Rc*tan(alpha))</code>.
Mesh vertices lie exactly on the analytic flank cones under arbitrary positive affine scaling
(with finite polygonal chord discretization between vertices; intended for closed full-ring
grooves with flank extent <code>vMaxMatch = 0.25*Rc/cos(alpha)</code>). Sweeping <code>Rc</code>
or <code>alpha</code> via warm <code>-override</code> or <code>tools/param_panel.py</code>
updates both physics and 3-D ring geometry together with zero rebuild.</p>
</html>"));
end CircularVGrooveView;
