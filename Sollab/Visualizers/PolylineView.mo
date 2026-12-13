within Sollab.Visualizers;
model PolylineView "Passive open chain of straight segments through supplied world points"
  import SI = Modelica.Units.SI;
  parameter Integer n(min=1) = 1 "Segment count" annotation(Evaluate=true);
  parameter SI.Radius radius(min=1e-4) = 0.01;
  parameter Real color[3] = {53,170,204} "RGB in 0 to 255";
  parameter Real colors[n,3] = {color for i in 1:n} "Optional per-segment RGB";
  parameter Boolean visible = true annotation(Evaluate=true);
  input SI.Position points[n+1,3] "Ordered world points in metres";
protected
  RodView segment[n](each radius=radius, color=colors,
    A=points[1:n,:], B=points[2:n+1,:]) if visible;

  annotation(Documentation(info="<html>
<p>Supply ordered world coordinates, including any display magnification,
from the caller. For a closed path repeat the first point at the end.
Use distinct neighbours separated by at least one micrometre (RodView
minimum length). Crossing or reversed edges do not constrain the model.
Each visible edge emits one native cylinder. No interpolation, resampling,
physics or collision response is supplied.</p>
</html>"));
end PolylineView;
