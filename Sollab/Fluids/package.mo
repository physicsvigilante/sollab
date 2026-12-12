within Sollab;
package Fluids
  "Hydrostatics, liquid columns and fitting loads for native mechanics"

  annotation(
    Documentation(info = "<html>
<p>Composable 1-D submerged/floating body primitives on standard MSL translational flanges
with clamped immersion, fail-closed floor/emergence guards, and accelerating-frame effective
gravity. See <code>docs/REUSE-AND-ATTRIBUTION.md</code> for contract provenance.</p>
<p>PlanarBuoyancy and submergedMoments support finite heel in a fixed bath.</p>
<p>For an upright prism in a finite vessel use draftAt for a known clearance
or equilibrium for a known load. See Sollab.Examples.Reservoir.</p>
<p>Use fittingLoad for stationary fittings with known section states.</p>
</html>"));
end Fluids;
