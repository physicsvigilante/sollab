within Sollab.Fluids;
model PlanarBuoyancy "Frame at any axial reference, tilted in the world xy plane"
  import SI=Modelica.Units.SI;
  import PM=PlanarMechanics;
  outer PM.PlanarWorld planarWorld;
  parameter SI.Length R "Radius or half beam";
  parameter SI.Length L "Axial length";
  parameter SI.Length thickness=0 "Required positive for rectangular prisms";
  parameter Boolean roundBase=true "False selects a rectangular prism";
  parameter SI.Position offset=0 "Centre along local y from frame";
  parameter SI.Position level=0;
  parameter SI.Density rho=1000;
  final parameter SI.Acceleration g=-planarWorld.constantGravity[2];
  PM.Interfaces.Frame_a frame;
  PM.Sources.WorldForce load(animation=false,
    resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  SI.Position yc=frame.y+offset*cos(frame.phi)-level;
  SI.Volume volume;
  Real mx(unit="m4"),my(unit="m4");
  SI.Force lift=rho*g*volume;
  SI.Torque moment=rho*g*(mx-offset*sin(frame.phi)*volume);
  SI.Energy potential=-rho*g*(my+yc*volume);
equation
  assert(rho>0,"Positive fluid density required");
  assert(g>0 and abs(planarWorld.constantGravity[1])<=0,
    "PlanarBuoyancy requires vertical downward world gravity");
  (volume,mx,my)=Sollab.Fluids.submergedMoments(yc,frame.phi,R,L,roundBase,thickness);
  load.force={0,lift,moment};
  connect(load.frame_b,frame);
  annotation(Documentation(info="<html><p>Connect frame to the native planar body. The shape centre is offset metres along local +y from this frame. Use FixedTranslation for transverse offsets. The load supplies upward lift (N) and the complete moment about the attachment (N m). Do not add another lever arm at the same frame. Body weight belongs to the mechanics.</p>
<p>Fixed horizontal water level in world coordinates, uniform density and downward world gravity. Use disjoint displaced interiors only. No drag, added mass, slosh, entry impact, flooding or wave forces. Potential is the hydrostatic term only. First moments are about the shape centre in world axes.</p></html>"));
end PlanarBuoyancy;
