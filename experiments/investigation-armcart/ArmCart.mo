model ArmCart "Can the cart and the arm tip stay at rest together?"
  import P = PlanarMechanics;
  import SI = Modelica.Units.SI;
  parameter SI.Force F=2 "Horizontal drive on the cart at t=0";
  parameter Real mu_s(min=0)=0.5 "Static friction coefficient";
  parameter Real driveRate(unit="N/s")=0 "Optional drive ramp";
  final parameter SI.Force forceTol=1e-9 "Absolute numerical allowance at equality";
  inner P.PlanarWorld planarWorld(constantGravity={0,-10},defaultN_to_m=40);
  P.Parts.Fixed pivot(r={0,0.6}), base(r={0.8,-0.1});
  P.Joints.Revolute hinge(phi(start=0,fixed=true),w(start=0,fixed=true));
  P.Joints.Prismatic guide(r={1,0},s(start=0,fixed=true),v(start=0,fixed=true));
  P.Parts.FixedTranslation center(r={0.4,-0.3},animate=false), tip(r={0.8,-0.6}),
    surface(r={0,0.1},animate=false);
  P.Parts.Body arm(m=2,I=0.5), cart(m=2,I=1,animate=false);
  P.Sources.WorldForce tangent(color={210,100,15},resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world),
    normal(color={30,145,90},resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world),
    drive(color={45,90,200},resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world),
    reciprocal(animation=false,resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
  Sollab.Visualizers.BoxView deck(x=cart.r[1],y=cart.r[2],length=0.46,height=0.2,depth=0.08);
  Sollab.Visualizers.DiskView contact(x=tip.frame_b.x,y=tip.frame_b.y,
    radius=0.024,thickness=0.02,zOffset=0.08,showSpoke=false,color={250,195,45});
  SI.Velocity slip=der(tip.frame_b.x)-der(surface.frame_b.x);
  SI.Velocity opening=der(tip.frame_b.y)-der(surface.frame_b.y);
  SI.Force T "Horizontal contact force on the arm";
  SI.Force N "Upward contact force on the arm";
  SI.Force forwardReserve=mu_s*N-T, reverseReserve=mu_s*N+T;
  Boolean refused(start=false,fixed=true);
initial equation
  assert(mu_s >= 0, "Static friction coefficient must be nonnegative");
equation
  connect(pivot.frame,hinge.frame_a);
  connect(hinge.frame_b,center.frame_a);
  connect(hinge.frame_b,tip.frame_a);
  connect(center.frame_b,arm.frame_a);
  connect(base.frame,guide.frame_a);
  connect(guide.frame_b,cart.frame_a);
  connect(cart.frame_a,surface.frame_a);
  connect(cart.frame_a,drive.frame_b);
  connect(surface.frame_b,reciprocal.frame_b);
  connect(tip.frame_b,tangent.frame_b);
  connect(tip.frame_b,normal.frame_b);
  drive.force={F+driveRate*time,0,0};
  tangent.force={T,0,0};
  normal.force={0,N,0};
  reciprocal.force={-T,-N,0};
  // Coincident material points start at rest. Solve their two acceleration
  // constraints for the contact forces, then test unilateral feasibility.
  der(slip)=0;
  der(opening)=0;
  when {initial(), N < -forceTol, forwardReserve < -forceTol, reverseReserve < -forceTol} then
    refused=N < -forceTol or forwardReserve < -forceTol or reverseReserve < -forceTol;
    if refused then
      terminate("Sticking refused: inspect N, forwardReserve and reverseReserve");
    end if;
  end when;
  annotation(experiment(StopTime=1,Interval=0.02,Tolerance=1e-9));
end ArmCart;
