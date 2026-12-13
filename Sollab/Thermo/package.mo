within Sollab;
package Thermo
  "Minimal reusable thermodynamic components on unmodified MSL connectors"

  annotation(
    Documentation(info = "<html>
<p>Composable sealed-gas and solid-liquid phase-change components on standard MSL
<code>Flange_a</code>/<code>Flange_b</code> and <code>HeatPort_a</code> connectors.
Use WetSteamCylinder for a sealed liquid-vapour mixture with a moving piston. See Sollab.Examples.WetPiston.</p>
<p>Use OpenPhaseChangeStore for prescribed mass and enthalpy transfer at fixed pressure. See Sollab.Examples.Wash.</p>
<p>ReversibleConverter couples two heat ports to a rotational shaft with optional housing support. See Sollab.Examples.Conversion.</p>
<p>Use planckBandFraction for blackbody energy between two vacuum wavelengths. See Sollab.Examples.Spectrum.</p>
<p>See <code>docs/REUSE-AND-ATTRIBUTION.md</code> for provenance.</p>
</html>"));
end Thermo;
