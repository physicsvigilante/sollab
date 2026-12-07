within Sollab.Visualizers;
model ArcWrapView
  "Chord-tessellated 3D rope wrap visualizer along a circular pulley groove (visual only)"
  import SI = Modelica.Units.SI;

  parameter SI.Radius R(min = 1e-4) = 0.25 "Groove centerline radius";
  parameter Integer s = -1 "Wrap sense: +1 CCW, -1 CW" annotation(Evaluate = true);
  parameter Integer nArc(min = 4) = 12 "Number of chord segments along the wrap arc" annotation(Evaluate = true);
  parameter SI.Radius ropeRadius(min = 1e-4) = 0.015 "Visual rope radius";
  parameter Real color[3] = {42, 52, 66} "Rope RGB color in [0, 255]";
  parameter SI.Position zOffset = 0 "Out-of-plane z offset";

  SI.Position center[2] "Pulley center {x, y} in world plane";
  SI.Angle thetaIn "Incoming contact radial angle in world plane";
  SI.Angle wrap "Positive wrap sweep angle";

protected
  SI.Position pts[nArc + 1, 3];
  RodView chords[nArc](each radius = ropeRadius, each color = color);

equation
  for j in 1:nArc + 1 loop
    pts[j, 1] = center[1] + R * cos(thetaIn + s * wrap * (j - 1) / nArc);
    pts[j, 2] = center[2] + R * sin(thetaIn + s * wrap * (j - 1) / nArc);
    pts[j, 3] = zOffset;
  end for;
  for j in 1:nArc loop
    chords[j].A = pts[j, :];
    chords[j].B = pts[j + 1, :];
  end for;

  annotation(
    Documentation(info = "<html>
<p>Renders the circular rope arc around a pulley using <code>nArc</code> cylinder chords.
This tessellation is purely visual and decoupled from the exact analytical arc length
<code>R * wrap</code> used in mechanical constraints.</p>
<p>For arcs of fixed span (tracks, bowls, domes) use the smooth and cheaper <code>ArcSurfaceView</code>.</p>
</html>"));
end ArcWrapView;
