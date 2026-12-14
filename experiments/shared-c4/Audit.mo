within ;
model Audit "Independent native regression harness for Sollab.Fluids.sharedLevel"
  import SI = Modelica.Units.SI;

  constant Integer n = 3 "Number of upright prisms";

  parameter SI.Area A = 1.0 "Vessel horizontal cross-sectional area";
  parameter SI.Volume V = 0.25 "Liquid volume in the vessel";

  parameter SI.Area B1 = 0.15 "Footprint area of prism 1";
  parameter SI.Area B2 = 0.20 "Footprint area of prism 2";
  parameter SI.Area B3 = 0.10 "Footprint area of prism 3";

  parameter SI.Length H1 = 0.20 "Height of prism 1";
  parameter SI.Length H2 = 0.30 "Height of prism 2";
  parameter SI.Length H3 = 0.25 "Height of prism 3";

  parameter SI.Length z1 = 0.05 "Bottom clearance of prism 1";
  parameter SI.Length z2 = 0.10 "Bottom clearance of prism 2";
  parameter SI.Length z3 = 0.15 "Bottom clearance of prism 3";

  SI.Area B[n] "Prism footprint areas";
  SI.Length H[n] "Prism heights";
  SI.Length z[n] "Prism bottom clearances";

  SI.Height h "Shared free-surface height above vessel floor";
  SI.Length d[n] "Immersed draft of each prism";
equation
  B = {B1, B2, B3};
  H = {H1, H2, H3};
  z = {z1, z2, z3};
  (h, d) = Sollab.Fluids.sharedLevel(A, V, B, H, z);
end Audit;
