within Sollab.Geometry;
function wrapSweep
  "Smooth wrap sweep angle in (0, 2*pi) from incoming and outgoing unit tangents"
  import SI = Modelica.Units.SI;
  import Modelica.Constants.pi;
  import Modelica.Math.atan2;

  input Real uIn[2] "Incoming unit tangent vector";
  input Real uOut[2] "Outgoing unit tangent vector";
  input Real s "Wrap sense (+1 CCW, -1 CW)";

  output SI.Angle wrap "Wrap angle in [0, 2*pi] (cut at 0 / 2*pi)";
  output Real cosWrap "cos(wrap) = uIn . uOut";
  output Real sinWrap "sin(wrap) = s * (uIn x uOut)";

algorithm
  cosWrap := uIn[1] * uOut[1] + uIn[2] * uOut[2];
  sinWrap := s * (uIn[1] * uOut[2] - uIn[2] * uOut[1]);
  wrap := pi + atan2(-sinWrap, -cosWrap);

  annotation(
    Inline = true,
    Documentation(info = "<html>
<p>Evaluates the pulley wrap angle in the smooth <code>(0, 2*pi)</code> chart
with branch cut shifted to <code>0 / 2*pi</code> (lift-off / full wrap).</p>
<p>Used for initialization and standalone geometry checks; dynamic wrap evolution
in <code>Sollab.Ropes.PlanarRope</code> uses the continuous angle lift ODE to avoid
both <code>2*pi</code> branch-cut jumps and OpenModelica's old-backend
<code>der(atan2)</code> defect (OpenModelica#18553).</p>
</html>"));
end wrapSweep;
