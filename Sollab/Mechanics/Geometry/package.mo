within Sollab.Mechanics;
package Geometry
  "Oriented contact-feature geometry providers with certified closest-point queries and exact 1st/2nd distance derivatives"

  annotation(
    Documentation(info = "<html>
<p>Pure-Modelica geometry families for planar curves (<code>BaseCurve2D</code>) and spatial surfaces
(<code>BaseSurface3D</code>). Every provider returns an explicit <code>QueryResult</code> with
Euclidean distance, signed normal coordinate, boundary classification, metric-scaled Hessian
conditioning margin, and dual-threshold qualification status, together with exact first and second
distance derivatives suitable for OpenModelica index reduction.</p>
</html>"));
end Geometry;
