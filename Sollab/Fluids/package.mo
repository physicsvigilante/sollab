within Sollab;
package Fluids
  "Hydrostatics, liquid columns, fitting loads, spherical gas volumes and molecular transport"

  annotation(
    Documentation(info = "<html>
<p>Composable 1-D submerged/floating body primitives on standard MSL translational flanges
with clamped immersion, fail-closed floor/emergence guards, and accelerating-frame effective
gravity. See <code>docs/REUSE-AND-ATTRIBUTION.md</code> for contract provenance.</p>
<p>PlanarBuoyancy and submergedMoments support finite heel in a fixed bath.</p>
<p>For an upright prism in a finite vessel use draftAt for a known clearance
or equilibrium for a known load. See Sollab.Examples.Reservoir.</p>
<p>For disjoint upright prisms sharing a level use sharedLevel or SharedBuoyancy1D. See Sollab.Examples.SharedTank.</p>
<p>Use fittingLoad for stationary fittings with known section states.</p>
<p>Use SphericalGas with a prescribed tension law and MSL gas and thermal connections. See Sollab.Examples.Films.</p>
<p>Use molecularFlux for one-way molecular effusion. See Sollab.Examples.Effusion.</p>
<p>Use freeMolecularFace for normal loading by a fresh monatomic gas. Choose total or excess force once.</p>
</html>"));
end Fluids;
