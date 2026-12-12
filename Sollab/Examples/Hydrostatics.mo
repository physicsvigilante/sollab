within Sollab.Examples;
package Hydrostatics "Free heave and roll in a fixed bath"
  import SI=Modelica.Units.SI;
  import PM=PlanarMechanics;
  import V=Sollab.Visualizers;
  constant Real pi=Modelica.Constants.pi;

  model FloatBody
    parameter Boolean roundBase=true;
    parameter SI.Length R=0.1,L=0.4;
    parameter SI.Mass ballast=2.285420507138629;
    parameter SI.Angle angle=0.12;
    parameter SI.Position x=0,heave=0;
    parameter SI.Velocity speed=0;
    final parameter SI.Mass wood=500*pi*R^2*L;
    final parameter SI.Mass mass=wood+ballast;
    final parameter SI.Length G=wood*L/(2*mass);
    final parameter SI.Inertia J=wood*((if roundBase then 3 else 4)*R^2+L^2)/12+
        wood*(L/2-G)^2+ballast*G^2;
    PM.Parts.Body body(m=mass,I=J,animate=false,
      r(start={x,G-mass/(1000*pi*R^2)+heave},each fixed=true),
      phi(start=angle,fixed=true),v(start={0,speed},each fixed=true),w(start=0,fixed=true));
    Sollab.Fluids.PlanarBuoyancy water(thickness=pi*R/2,R=R,L=L,roundBase=roundBase,offset=L/2-G);
    SI.Energy energy=mass*(water.g*body.r[2]+body.v*body.v/2)+J*body.w^2/2+water.potential;
    SI.Angle tilt=body.phi;
    SI.Position height=body.r[2];
    SI.Position cx=body.r[1]-water.offset*sin(tilt);
    SI.Position bx=cx+(if noEvent(water.volume>1e-12) then water.mx/water.volume else 0);
    SI.Position by=water.yc+(if noEvent(water.volume>1e-12) then water.my/water.volume else 0);
    V.BoxView section(x=cx,y=water.yc,phi=tilt,length=2*R,height=L,depth=.02,centerLocal={0,0,-.016},
      color=if roundBase then {188,131,79} else {119,148,183});
    V.BoxView weight(x=body.r[1]+G*sin(tilt),y=height-G*cos(tilt),phi=tilt,
      length=.032,height=.018,depth=.01,centerLocal={0,0,.018},color={55,55,55});
    V.BoxView centre(x=body.r[1],y=height,length=.012,height=.012,depth=.01,
      centerLocal={0,0,.03},color={255,204,67});
    V.ProcessViews.Strip buoy(vertical=true,x=bx-.003,y=by,width=.006,
      span=if noEvent(water.volume>1e-12) then .12 else 0,value=0);
  equation
    assert(ballast>=0,"Ballast must be nonnegative");
    connect(body.frame_a,water.frame);
  end FloatBody;

  model Pair "Cylinder on left and equal-volume rectangular prism on right"
    parameter SI.Acceleration gravity=9.81;
    inner PM.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,-gravity});
    parameter SI.Mass ballast=2.285420507138629;
    parameter SI.Angle angle=.12;
    parameter SI.Position heave=0;
    parameter SI.Velocity speed=0;
    FloatBody cylinder(x=-.27,ballast=ballast,angle=angle,heave=heave,speed=speed);
    FloatBody prism(roundBase=false,x=.27,ballast=ballast,angle=angle,heave=heave,speed=speed);
    V.BoxView bath(x=0,y=-.28,length=1.1,height=.56,depth=.008,
      centerLocal={0,0,-.04},color={34,81,113});
    V.BoxView datum(x=0,y=0,length=1.1,height=.002,depth=.003,
      centerLocal={0,0,.016},color={86,178,217});
    annotation(experiment(StopTime=8,Interval=.005,Tolerance=1e-9));
  end Pair;

  model Twin "Two rectangular pontoons rigidly attached to one native body"
    parameter SI.Acceleration gravity=9.81;
    inner PM.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,-gravity});
    parameter SI.Length spacing=.16 "Half centre spacing";
    parameter SI.Angle release=.01;
    constant SI.Length R=.05,L=.4,D=.2;
    constant SI.Mass m=8;
    final parameter SI.Inertia J=m*((4*R^2+L^2)/12+spacing^2);
    PM.Parts.Body raft(m=m,I=J,animate=false,r(start={0,0},each fixed=true),
        phi(start=release,fixed=true),v(start={0,0},each fixed=true),w(start=0,fixed=true));
    PM.Parts.FixedTranslation arm[2](each animate=false,r=[-spacing,0;spacing,0]);
    Sollab.Fluids.PlanarBuoyancy hull[2](each R=R,each L=L,each thickness=D,each roundBase=false);
    SI.Energy energy=m*(hull[1].g*raft.r[2]+raft.v*raft.v/2)+J*raft.w^2/2+sum(hull.potential);
    V.BoxView pontoon[2](x=hull.frame.x,y=hull.frame.y,each phi=raft.phi,
      each length=2*R,each height=L,each depth=.02,each color={187,146,96});
    V.BoxView bar(x=raft.r[1],y=raft.r[2],phi=raft.phi,length=2*spacing,
      height=.01,depth=.01,centerLocal={0,0,.02},color={150,155,155});
    V.BoxView datum(x=0,y=0,length=1,height=.002,depth=.003,
      centerLocal={0,0,.036},color={86,178,217});
  equation
    assert(spacing>=R,"Overlapping pontoons");
    for i in 1:2 loop
      connect(raft.frame_a,arm[i].frame_a);
      connect(arm[i].frame_b,hull[i].frame);
    end for;
    annotation(experiment(StopTime=6,Interval=.002,Tolerance=1e-10));
  end Twin;

  model Asymmetric "Unequal rectangular floats with eccentric point ballast"
    parameter SI.Acceleration gravity=9.81;
    inner PM.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,-gravity});
    parameter SI.Position payloadX=.15,level=0;
    parameter SI.Length shift=.04 "Move the attachment without changing the wetted solid";
    parameter SI.Angle release=0;
    parameter SI.Position height=-.03 "Initial height of mass centre above datum";
    constant SI.Length a=.18,D=.2,L=.4;
    constant SI.Mass mass=11.5;
    final parameter SI.Position gx=(2*a+1.5*payloadX)/mass,gy=-.15/mass;
    final parameter SI.Inertia J=4*((.1^2+L^2)/12+a^2)+6*((.15^2+L^2)/12+a^2)
      +1.5*(payloadX^2+.1^2)-mass*(gx^2+gy^2);
    PM.Parts.Body raft(m=mass,I=J,animate=false,r(start={0,level+height},each fixed=true),
      phi(start=release,fixed=true),v(start={0,0},each fixed=true),w(start=0,fixed=true));
    PM.Parts.FixedTranslation arm[2](each animate=false,r=[-a-gx,-gy-shift;a-gx,-gy-shift]);
    Sollab.Fluids.PlanarBuoyancy hull[2](R={.05,.075},each thickness=D,each L=L,
      each level=level,each offset=shift,each roundBase=false);
    SI.Energy energy=mass*(hull[1].g*(raft.r[2]-level)+raft.v*raft.v/2)+J*raft.w^2/2+sum(hull.potential);
    V.BoxView pontoon[2](x=hull.frame.x,y=hull.frame.y,each phi=raft.phi,
      each centerLocal={0,shift,0},length={.1,.15},each height=L,each depth=.02,each color={153,178,190});
    V.BoxView beam(x=raft.r[1],y=raft.r[2],phi=raft.phi,length=2*a,height=.01,depth=.01,
      centerLocal={-gx,-gy,.02},color={110,110,110});
    V.BoxView ballast(x=raft.r[1],y=raft.r[2],phi=raft.phi,length=.029,height=.029,depth=.01,
      centerLocal={payloadX-gx,-.1-gy,.03},color={224,148,40});
    V.BoxView datum(x=0,y=level,length=1,height=.002,depth=.003,
      centerLocal={0,0,.04},color={86,178,217});
  equation
    for i in 1:2 loop
      connect(raft.frame_a,arm[i].frame_a);
      connect(arm[i].frame_b,hull[i].frame);
    end for;
    annotation(experiment(StopTime=5,Interval=.002,Tolerance=1e-10));
  end Asymmetric;
end Hydrostatics;
