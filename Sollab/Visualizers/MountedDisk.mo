within Sollab.Visualizers;
model MountedDisk "Passive disk attached directly to planar body pose"
  PlanarMechanics.Interfaces.Frame_a frame "Passive attachment";
  extends Sollab.Visualizers.DiskView(final x=frame.x, final y=frame.y, final phi=frame.phi);
equation
  frame.fx = 0;
  frame.fy = 0;
  frame.t = 0;
  annotation(Documentation(info="<html><p>Connect frame to the physical body frame. Uses the standard PlanarMechanics XY world. Adds no load or kinematic constraint.</p></html>"));
end MountedDisk;
