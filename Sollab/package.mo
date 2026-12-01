within ;
package Sollab
  "Open-source (BSD-3-Clause) enhancement library for composable planar physics in Modelica and OpenModelica"

  annotation(
    version = "0.1.0",
    uses(
      Modelica(version = "4.1.0"),
      PlanarMechanics(version = "1.7.0")),
    Documentation(info = "<html>
<p><b>Sollab</b> provides minimal, standard Modelica components and visualizers that complement
the Modelica Standard Library (MSL 4.1.0) and PlanarMechanics (1.7.0) for scientifically reliable,
composable planar physics investigations.</p>
<p>Licensed under the BSD-3-Clause license. See <code>LICENSE</code> and
<code>docs/REUSE-AND-ATTRIBUTION.md</code> in the repository root.</p>
</html>"));
end Sollab;
