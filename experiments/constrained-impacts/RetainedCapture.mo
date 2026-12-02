model RetainedCapture "Vertical guide retained when an oblique fixed-length string goes taut"
  import P = PlanarMechanics;
  parameter Boolean taut = true annotation(Evaluate=true);
  inner P.PlanarWorld planarWorld(constantGravity={0,0},enableAnimation=false);
  P.Parts.Fixed origin(r={0,1}), anchor(r={-1,0});
  P.Joints.Prismatic guide(r={0,1}, useFlange=true,
    s(start=if taut then 0 else -0.0009995, fixed=not taut),
    v(start=if taut then 0 else 0.999, fixed=not taut));
  P.Parts.Body mass(m=1,I=0);
  Modelica.Mechanics.Translational.Sources.Force pull;
  Sollab.Ropes.PlanarRope rope(nPulleys=0,L_fixed=sqrt(2),
    useInitialLength=false,animate=false) if taut;
equation
  connect(origin.frame,guide.frame_a);
  connect(guide.frame_b,mass.frame_a);
  connect(pull.flange,guide.flange_a);
  pull.f = 1;
  connect(anchor.frame,rope.frame_start);
  connect(mass.frame_a,rope.frame_end);
end RetainedCapture;
