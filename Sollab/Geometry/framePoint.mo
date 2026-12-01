within Sollab.Geometry;
function framePoint
  "Transform a local 3D offset in a planar frame (x, y, phi) into world 3D coordinates"
  import SI = Modelica.Units.SI;

  input SI.Position x "Planar frame world x coordinate";
  input SI.Position y "Planar frame world y coordinate";
  input SI.Angle phi "Planar frame counter-clockwise orientation angle";
  input SI.Position localPt[3] "Local offset {u, v, z} resolved in the frame (u along, v normal, z out-of-plane)";
  output SI.Position worldPt[3] "Transformed world coordinates {X, Y, Z}";
protected
  Real c;
  Real s;
algorithm
  c := cos(phi);
  s := sin(phi);
  worldPt := {
    x + localPt[1] * c - localPt[2] * s,
    y + localPt[1] * s + localPt[2] * c,
    localPt[3]
  };

  annotation(
    Inline = true,
    Documentation(info = "<html>
<p>Pure planar-to-world point transformation helper for zero-trig authoring of
frame-referenced attachment points, <code>SpringView</code> endpoints, and
<code>RodView</code> brackets.</p>
<p>Given a planar frame pose <code>(x, y, phi)</code> and local offset
<code>localPt = {u, v, z}</code> (along-axis <code>u</code>, normal-axis <code>v</code>,
out-of-plane <code>z</code>), returns
<code>{x + u*cos(phi) - v*sin(phi), y + u*sin(phi) + v*cos(phi), z}</code>.</p>
</html>"));
end framePoint;
