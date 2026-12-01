within Sollab.Geometry;
function signedTangent
  "Pure algebraic signed-radius common tangent between two planar nodes (point or circular pulley)"
  import SI = Modelica.Units.SI;

  input SI.Position p1[2] "Center or attachment position of node 1";
  input SI.Radius R1 "Radius of node 1 (0 for point attachment)";
  input Real s1 "Wrap sense of node 1 (+1 CCW, -1 CW, 0 for point)";
  input SI.Position p2[2] "Center or attachment position of node 2";
  input SI.Radius R2 "Radius of node 2 (0 for point attachment)";
  input Real s2 "Wrap sense of node 2 (+1 CCW, -1 CW, 0 for point)";
  input SI.Length minLegLength = 1e-4 "Minimum admissible tangent segment length";

  output SI.Length L "Straight tangent segment length";
  output Real u[2] "Unit tangent vector along segment from node 1 toward node 2";
  output SI.Position Ta[2] "Tangent contact point on node 1";
  output SI.Position Tb[2] "Tangent contact point on node 2";

protected
  SI.Position dx, dy;
  Real d2, offset, radicand;

algorithm
  assert((R1 == 0 and s1 == 0) or (R1 > 0 and (s1 == 1 or s1 == -1)),
    "Sollab.Geometry.signedTangent: node 1 requires (R1=0, s1=0) for a point or (R1>0, s1 in {-1,+1}) for a pulley");
  assert((R2 == 0 and s2 == 0) or (R2 > 0 and (s2 == 1 or s2 == -1)),
    "Sollab.Geometry.signedTangent: node 2 requires (R2=0, s2=0) for a point or (R2>0, s2 in {-1,+1}) for a pulley");
  dx := p2[1] - p1[1];
  dy := p2[2] - p1[2];
  d2 := dx * dx + dy * dy;
  offset := s2 * R2 - s1 * R1;
  radicand := d2 - offset * offset;
  assert(radicand > minLegLength * minLegLength,
    "Sollab.Geometry.signedTangent: infeasible or degenerate tangent geometry (d <= |s2*R2 - s1*R1|)");
  L := sqrt(radicand);
  u := {(L * dx + offset * dy) / d2, (L * dy - offset * dx) / d2};
  Ta := {p1[1] + s1 * R1 * u[2], p1[2] - s1 * R1 * u[1]};
  Tb := {p2[1] + s2 * R2 * u[2], p2[2] - s2 * R2 * u[1]};

  annotation(
    Inline = true,
    Documentation(info = "<html>
<p>Computes the unique signed-radius tangent segment from node 1 to node 2 using
the pure algebraic identity <code>L = sqrt(d^2 - (s2*R2 - s1*R1)^2)</code> without
trigonometric branch cuts. Handles point-to-point, point-to-pulley, pulley-to-point,
external common tangents (<code>s1 = s2</code>), and internal crossed tangents
(<code>s1 = -s2</code>) uniformly.</p>
<p>Note: For dynamic constraints inside DAE models, <code>Sollab.Ropes.PlanarRope</code>
writes these algebraic equations directly to avoid OpenModelica multi-output
algorithm differentiation warnings.</p>
</html>"));
end signedTangent;
