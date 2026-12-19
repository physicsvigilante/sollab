within Sollab.Visualizers;
model MountedRod "Passive rod attached directly to planar endpoints"
  PlanarMechanics.Interfaces.Frame_a frame_a "Passive attachment";
  PlanarMechanics.Interfaces.Frame_b frame_b "Passive attachment";
  parameter Modelica.Units.SI.Position zOffset=0 "Common drawing depth";
  extends Sollab.Visualizers.RodView(final A={frame_a.x, frame_a.y, zOffset}, final B={frame_b.x, frame_b.y, zOffset});
equation
  frame_a.fx = 0;
  frame_a.fy = 0;
  frame_a.t = 0;
  frame_b.fx = 0;
  frame_b.fy = 0;
  frame_b.t = 0;
  annotation(Documentation(info="<html><p>Connect both frames to the two physical ends. Uses the standard PlanarMechanics XY world. Adds no load or kinematic constraint.</p></html>"));
end MountedRod;
