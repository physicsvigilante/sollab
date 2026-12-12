within Sollab.Fluids;
function draftAt "Immersed length of one upright prism at a known clearance"
  import SI = Modelica.Units.SI;
  input SI.Height u "Liquid volume / empty vessel area";
  input Real fraction "Prism footprint / vessel area, zero for the wide bath limit";
  input SI.Length H "Prism height";
  input SI.Length z "Bottom clearance above the vessel floor";
  output SI.Length draft "Length below the interface";
algorithm
  assert(u >= 0 and fraction >= 0 and fraction < 1 and H > 0 and z >= 0,
    "Invalid vertical section. Require u,z >= 0, H > 0 and 0 <= fraction < 1");
  draft := min(H, max(0, (u - z)/(1 - fraction)));
  annotation(Documentation(info="<html>
<p>Use constant horizontal sections and a level interface. Actual level above
the floor is u + fraction*draft. For layers, use cumulative liquid volumes
from the bottom and subtract adjacent drafts to obtain each wet length.</p>
<p>The caller supplies the pose, forces and motion. Excludes a sealed piston,
overflow and fluid inertia. Near unit fraction the partial draft is highly
sensitive to small errors in u and z.</p></html>"));
end draftAt;
