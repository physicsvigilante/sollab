within Sollab.Fluids;
function sharedLevel "One horizontal surface for disjoint upright prisms at known poses"
  import SI = Modelica.Units.SI;
  input SI.Area A "Empty tank area";
  input SI.Volume V "Liquid inventory";
  input SI.Area B[:] "Footprints";
  input SI.Length H[size(B,1)] "Heights";
  input SI.Position z[size(B,1)] "Bottom clearances above the floor";
  output SI.Height h;
  output SI.Length d[size(B,1)] "Immersed lengths";
protected
  SI.Volume remaining;
  SI.Area freeArea;
  SI.Height nextHeight;
algorithm
  assert(A > 0 and V >= 0 and size(B,1) > 0 and sum(B) < A,
    "Require nonnegative liquid volume and positive uncovered tank area");
  for i in 1:size(B,1) loop
    assert(B[i] > 0 and H[i] > 0 and z[i] >= 0,
      "Require positive footprints and heights and nonnegative floor clearances");
  end for;
  // Fill each horizontal interval once. Resolve coincident edges together.
  h := 0;
  remaining := V;
  for step in 1:2*size(B,1)+1 loop
    freeArea := A;
    nextHeight := max(h,max(z+H));
    for i in 1:size(B,1) loop
      if z[i] > h then
        nextHeight := min(nextHeight,z[i]);
      elseif z[i]+H[i] > h then
        freeArea := freeArea-B[i];
        nextHeight := min(nextHeight,z[i]+H[i]);
      end if;
    end for;
    assert(freeArea > 0,"Unresolved tank free area");
    if nextHeight == h or remaining/freeArea <= nextHeight-h then
      h := h+remaining/freeArea;
      break;
    end if;
    remaining := max(0,remaining-freeArea*(nextHeight-h));
    h := nextHeight;
  end for;
  for i in 1:size(B,1) loop
    d[i] := min(H[i],max(0,h-z[i]));
  end for;
  annotation(Documentation(info="<html><p>Constant vertical sections, one liquid, disjoint footprints.
Caller checks geometry and rim. The unique level satisfies A h = V + sum(B[i] d[i]).
Near-total coverage is ill-conditioned. Immersion changes inside this function need not
generate time events. For quasi-static positive downward loads see SharedTank.Load.</p></html>"));
end sharedLevel;
