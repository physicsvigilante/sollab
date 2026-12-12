within Sollab.Examples;
package Momentum "Steady bend loads and free-jet deflection"
  import F=Modelica.Fluid;
  import P=PlanarMechanics;
  import SI=Modelica.Units.SI;
  import V=Sollab.Visualizers;
  constant Real pi=Modelica.Constants.pi;
  constant SI.Density rho=1000;

  package Water=Modelica.Media.Water.ConstantPropertyLiquidWater(d_const=rho);

  model Bend "Load on a fixed bend with specified mass rate and outlet pressure"
    inner F.System system(p_ambient=ambient);
    inner P.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,0});
    parameter Real lossFactor=.3 "Prescribed local loss coefficient, independent of geometry";
    parameter SI.MassFlowRate rate=.8;
    parameter SI.Pressure back=20000 "Outlet gauge";
    parameter SI.AbsolutePressure ambient=100000;
    parameter SI.Angle turn=pi/2, yaw=0;
    parameter SI.Position pivot[2]={.03,-.04};
    constant SI.Length d=.02,R=.08;
    constant SI.Area A=pi*d^2/4;
    final parameter Real signTurn=if turn>0 then 1 else -1;
    final parameter Real n[2]={cos(turn),sin(turn)};
    final parameter SI.Position ra[2]=-pivot;
    final parameter SI.Position rb[2]=R*{sin(abs(turn)),signTurn*(1-cos(turn))}-pivot;
    F.Sources.MassFlowSource_T supply(redeclare package Medium=Water,nPorts=1,m_flow=rate,T=293.15);
    F.Fittings.SimpleGenericOrifice pipe(redeclare package Medium=Water,
      diameter=d,zeta=lossFactor,allowFlowReversal=false);
    F.Sources.Boundary_pT sink(redeclare package Medium=Water,nPorts=1,p=ambient+back,T=293.15);
    SI.Pressure p1=pipe.port_a.p-ambient,p2=pipe.port_b.p-ambient;
    SI.Force inlet[2],outlet[2],total[2];
    SI.Torque moment;
    P.Parts.Fixed root(phi=yaw);
    // Draw a CCW arc from the lower angular endpoint, including for a right turn.
    SI.Position centre[3]=Sollab.Geometry.framePoint(root.frame.x,root.frame.y,
      root.frame.phi,{ra[1],ra[2]+signTurn*R,0});
    V.ArcWrapView elbow(R=R,s=1,nArc=32,ropeRadius=d/2,color={100,158,205},
      center=centre[1:2],thetaIn=yaw-signTurn*pi/2+min(0,turn),wrap=abs(turn));
    V.DiskView mount(x=root.frame.x,y=root.frame.y,showSpoke=false,
      radius=.006,thickness=.004,zOffset=.016,color={244,172,59});
    V.BoxView entrance(x=root.frame.x,y=root.frame.y,phi=root.frame.phi,
      centerLocal={ra[1],ra[2],0},length=.004,height=.026,depth=.024,color={52,185,163});
    SI.Position exitPoint[3]=Sollab.Geometry.framePoint(root.frame.x,root.frame.y,
      root.frame.phi,{rb[1],rb[2],0});
    V.BoxView exitPlane(x=exitPoint[1],y=exitPoint[2],phi=root.frame.phi+turn,
      length=.004,height=.026,depth=.024,color={210,112,102});
    P.Sources.WorldForce combined(animation=false,resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.frame_b);
  equation
    assert(ambient>0,"Positive ambient required");
    assert(lossFactor>0,"Positive loss factor required");
    assert(rate>0 and abs(turn)>0 and abs(turn)<=pi and back>=0,"Outside bend study");
    connect(supply.ports[1],pipe.port_a);
    connect(pipe.port_b,sink.ports[1]);
    (total,moment,inlet,outlet)=Sollab.Fluids.fittingLoad(
      pipe.m_flow,rho,A,A,p1,p2,{1,0},n,ra,rb);
    connect(root.frame,combined.frame_b);
    combined.force={total[1],total[2],moment};
    annotation(Documentation(info="<html><p>Prescribed local loss, independent of angle and radius. Supply a suitable coefficient for each geometry. Gauge pressures use ambient. The section forces, total and pivot are local. The fixed frame records the transmitted load in world axes. The restraint acts oppositely.</p></html>"),
      experiment(StopTime=.1,Interval=.01,Tolerance=1e-10));
  end Bend;

  model Vane "Free jet meets a guided translating point deflector in a horizontal plane"
    inner F.System system;
    inner P.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,0});
    parameter SI.Angle angle=pi/2;
    parameter Real retention=1;
    parameter SI.Mass mass=.8;
    parameter SI.Velocity initialSpeed=0;
    parameter SI.Pressure head=8000;
    constant SI.Area A=.0001;
    F.Sources.Boundary_pT upstream(redeclare package Medium=Water,nPorts=1,p=system.p_ambient+head);
    F.Fittings.SimpleGenericOrifice nozzle(redeclare package Medium=Water,diameter=sqrt(4*A/pi),zeta=1,allowFlowReversal=false);
    F.Sources.Boundary_pT air(redeclare package Medium=Water,nPorts=1,p=system.p_ambient);
    P.Parts.Fixed origin;
    P.Joints.Prismatic rail(r={1,0},animate=false,s(start=0,fixed=true),v(start=initialSpeed,fixed=true));
    P.Parts.Body cart(m=mass,I=.002,animate=false);
    P.Sources.WorldForce load(animation=false,resolveInFrame=Modelica.Mechanics.MultiBody.Types.ResolveInFrameB.world);
    SI.Velocity U=nozzle.m_flow/(rho*A),v=rail.v,w=U-v;
    SI.MassFlowRate hit=rho*A*w;
    SI.Velocity exitVelocity[2]={v,0}+retention*w*{cos(angle),sin(angle)};
    SI.Force reaction[2]=hit*({U,0}-exitVelocity) "Jet force on vane in world axes";
    SI.Power power=v*reaction[1];
    SI.Energy work(start=0,fixed=true),heat(start=0,fixed=true),outgoing(start=0,fixed=true),incoming(start=0,fixed=true);
    SI.Energy stored=rho*A*x*U^2/2 "Change in incoming free-jet energy";
    SI.Energy residual=incoming-stored-work-heat-outgoing;
    SI.Impulse impulse(start=0,fixed=true);
    SI.Position x=cart.frame_a.x;
    V.RodView guide(A={-.36,-.055,0},B={.7,-.055,0},radius=.006,color={145,157,171});
    V.BoxView cartView(x=x,y=-.035,length=.09,height=.045,depth=.015,color={238,156,64});
    V.RodView jet(A={-.4,0,.01},B={x,0,.01},radius=.007,color={45,170,226});
    V.RodView blade(A={x-.035,0,.02},B={x,0,.02},radius=.009,color={245,190,84});
    V.RodView tangent(A={x,0,.02},B={x+.065*cos(angle),.065*sin(angle),.02},radius=.009,color={245,190,84});
    constant SI.Time vectorScale=.06;
    SI.Position tip[2]=noEvent(if vectorScale*sqrt(exitVelocity*exitVelocity)<1e-6
      then {x+1e-6,0} else {x,0}+vectorScale*exitVelocity);
    V.RodView outVector(A={x,0,.03},B={tip[1],tip[2],.03},radius=.004,color={77,218,202});
  equation
    assert(abs(angle)<pi and retention>0 and retention<=1 and mass>0 and head>0,"Invalid vane");
    assert(w>0 and x>-.355,"Jet must reach vane");
    connect(upstream.ports[1],nozzle.port_a);
    connect(nozzle.port_b,air.ports[1]);
    connect(origin.frame,rail.frame_a);
    connect(rail.frame_b,cart.frame_a);
    connect(load.frame_b,cart.frame_a);
    load.force={reaction[1],reaction[2],0};
    der(impulse)=reaction[1];
    der(work)=power;
    der(heat)=hit*w^2*(1-retention^2)/2;
    der(outgoing)=hit*(exitVelocity*exitVelocity)/2;
    der(incoming)=nozzle.m_flow*U^2/2;
    annotation(Documentation(info="<html><p>Zero-holdup translating point vane. A unit-loss orifice sets the steady launch speed. The vane intercepts only the relative flux. The growing free jet stores energy. The teal segment shows laboratory exit velocity scaled by 0.06 s with a one micrometre display floor.</p></html>"),
      experiment(StopTime=.8,Interval=.002,Tolerance=1e-10));
  end Vane;
end Momentum;
