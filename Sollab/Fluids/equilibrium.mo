within Sollab.Fluids;
function equilibrium "Quasi-static upright prism in one liquid on a permeable bed"
  import SI = Modelica.Units.SI;
  input SI.Height u "Liquid volume / empty vessel area";
  input Real fraction "Prism footprint / vessel area, zero for the wide bath limit";
  input SI.Length H "Prism height";
  input SI.Length D "Downward load / (density * gravity * footprint)";
  output SI.Length draft "Immersed length";
  output SI.Height level "Free surface above the bed";
  output SI.Length zMin "Least admissible bottom clearance";
  output SI.Length zMax "Greatest admissible bottom clearance";
  output SI.Length deficit "Bed reaction / (density * gravity * footprint)";
algorithm
  assert(D > 0, "Downward load required");
  draft := min(D, Sollab.Fluids.draftAt(u, fraction, H, 0));
  level := u + fraction*draft;
  deficit := D - draft;
  zMax := if D <= H then max(0, u - (1 - fraction)*D) else 0;
  zMin := if D < H then zMax else 0;
  annotation(Documentation(info="<html>
<p>One vertical prism and constant vessel section. Assume uniform density,
positive downward gravity, liquid access under the base and no overflow.
For D = H all clearances in [zMin,zMax] are equilibria. For D &gt; H
the prism stays on the bed even if fully immersed. Zero reaction alone
does not establish separation.</p>
<p>For D &lt; H use u - (1 - fraction)*D as an explicit event surface when
support changes matter. Allow for input uncertainty near neutral buoyancy.
For a moving body use draftAt with native mechanics instead.</p></html>"));
end equilibrium;
