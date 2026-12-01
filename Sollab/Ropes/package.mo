within Sollab;
package Ropes
  "Composable planar rope and pulley routing components using standard PlanarMechanics frames"

  annotation(
    Documentation(info = "<html>
<p>Provides acausal planar rope components using only standard
<code>PlanarMechanics.Interfaces.Frame_a</code> connectors.</p>
<ul>
  <li><code>PlanarRope</code>: massless, taut, ideal, explicitly routed planar rope
  supporting <code>nPulleys &gt;= 0</code> fixed, translating, or eccentrically mounted
  rotating guide pulleys.</li>
</ul>
</html>"));
end Ropes;
