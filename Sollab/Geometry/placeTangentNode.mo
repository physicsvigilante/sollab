within Sollab.Geometry;
function placeTangentNode
  "Place the next planar rope node (point or pulley) so the straight tangent span has prescribed direction and length"
  import SI = Modelica.Units.SI;

  input SI.Position pFrom[2] "Center or attachment position of current node";
  input SI.Radius RFrom "Radius of current node (0 for point attachment)";
  input Integer sFrom "Wrap sense of current node (+1 CCW, -1 CW, 0 for point)";
  input SI.Radius RNext "Radius of next node (0 for point attachment)";
  input Integer sNext "Wrap sense of next node (+1 CCW, -1 CW, 0 for point)";
  input Real dir[2] "Desired span direction in rope traversal order (normalized internally)";
  input SI.Length length "Positive contact-to-contact straight span length (> rope.minLegLength)";

  output SI.Position pNext[2] "Center or attachment position of next node";

protected
  Real dnorm;
  Real u[2];
  Real signedDiff;

algorithm
  assert((RFrom == 0 and sFrom == 0) or (RFrom > 0 and (sFrom == 1 or sFrom == -1)),
    "Sollab.Geometry.placeTangentNode: source node requires (RFrom=0, sFrom=0) for a point or (RFrom>0, sFrom in {-1,+1}) for a pulley");
  assert((RNext == 0 and sNext == 0) or (RNext > 0 and (sNext == 1 or sNext == -1)),
    "Sollab.Geometry.placeTangentNode: target node requires (RNext=0, sNext=0) for a point or (RNext>0, sNext in {-1,+1}) for a pulley");
  dnorm := sqrt(dir[1] * dir[1] + dir[2] * dir[2]);
  assert(dnorm > 1e-12,
    "Sollab.Geometry.placeTangentNode: direction vector dir must be nonzero");
  assert(length > 0,
    "Sollab.Geometry.placeTangentNode: straight contact-to-contact span length must be positive");
  u := {dir[1] / dnorm, dir[2] / dnorm};
  signedDiff := sFrom * RFrom - sNext * RNext;
  pNext := {
    pFrom[1] + length * u[1] + signedDiff * u[2],
    pFrom[2] + length * u[2] - signedDiff * u[1]
  };

  annotation(
    Inline = true,
    Documentation(info = "<html>
<p>Exact inverse of <code>Sollab.Geometry.signedTangent</code> for parameter-driven
placement along a prescribed oriented span direction <code>dir</code>.</p>
<p>Given a source node <code>(pFrom, RFrom, sFrom)</code> and target node radii/senses
<code>(RNext, sNext)</code> using the exact same convention as <code>Sollab.Ropes.PlanarRope</code>
(<code>s = +1</code> CCW, <code>s = -1</code> CW, <code>R = 0, s = 0</code> for a point), returns
<code>pNext = pFrom + length * u + (sFrom*RFrom - sNext*RNext) * {u[2], -u[1]}</code>
where <code>u = dir / |dir|</code>.</p>
<p>Handles point-to-pulley, pulley-to-pulley (external <code>sFrom = sNext</code> and internal
crossed <code>sFrom = -sNext</code>), pulley-to-point, and point-to-point spans uniformly while
keeping all public angle and radius parameters editable for warm <code>resimulate</code> /
<code>-override</code> sweeps without recompilation. Route-wide admissibility (disk separation,
nonincident clearance, positive tension, wrap domain) remains enforced by
<code>Sollab.Ropes.PlanarRope</code>.</p>
<p>Adapted and simplified to Sollab's single wrap-sense convention from the directed contact-offset
identity in <code>mech_sb</code> (<code>constraints.py</code>, <code>reference_embedding.py</code>).</p>
</html>"));
end placeTangentNode;
