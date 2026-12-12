within Sollab;
package Fluids
  "Hydrostatics, liquid columns, fitting loads and spherical gas volumes"

  annotation(
    Documentation(info = "<html>
<p>Composable 1-D submerged/floating body primitives on standard MSL translational flanges
with clamped immersion, fail-closed floor/emergence guards, and accelerating-frame effective
gravity. See <code>docs/REUSE-AND-ATTRIBUTION.md</code> for contract provenance.</p>
<p>PlanarBuoyancy and submergedMoments support finite heel in a fixed bath.</p>
<p>For an upright prism in a finite vessel use draftAt for a known clearance
or equilibrium for a known load. See Sollab.Examples.Reservoir.</p>
<p>Use fittingLoad for stationary fittings with known section states.</p>
<p>Use SphericalGas with a prescribed tension law and MSL gas and thermal connections. See Sollab.Examples.Films.</p>
</html>"));
end Fluids;
