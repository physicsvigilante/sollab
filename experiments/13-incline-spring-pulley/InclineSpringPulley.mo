model InclineSpringPulley
  import SI=Modelica.Units.SI;
  import Shape=Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import RodView=PulleyLab.RodView;
  import SheaveView=PulleyLab.SheaveView;
  import pi=Modelica.Constants.pi;
  parameter SI.Angle theta=pi/6;
  parameter SI.Mass M=2,m=1.5;
  parameter SI.TranslationalSpringConstant k=12;
  parameter SI.Acceleration g=9.81;
  parameter SI.Length R=0.28,L=0.9,L0=0.8;
  Modelica.Mechanics.Translational.Components.Mass sliding(m=M,s(start=0,fixed=true),v(start=0,fixed=true));
  Modelica.Mechanics.Translational.Components.Mass hanging(m=m);
  Modelica.Mechanics.Translational.Components.Fixed axle;
  Modelica.Mechanics.Translational.Components.Fixed anchor(s0=-L);
  Modelica.Mechanics.Translational.Components.Spring spring(c=k,s_rel0=L0);
  Modelica.Mechanics.Translational.Sources.ConstantForce gravitySlide(f_constant=-M*g*sin(theta));
  Modelica.Mechanics.Translational.Sources.ConstantForce gravityHang(f_constant=-m*g);
  CompoundAtwood.IdealRope rope;
  output SI.Position q=sliding.s,h=hanging.s;
  output SI.Velocity v=sliding.v;
  output SI.Acceleration a=sliding.a;
  output SI.Force tension=rope.T,springForce=k*(L+q-L0);
  output SI.Length ropeResidual=q+h;
  output SI.Energy energyResidual=(M*sliding.v^2+m*hanging.v^2)/2+
    M*g*sin(theta)*q+m*g*h+k*((L+q-L0)^2-(L-L0)^2)/2;
  // Native visual declarations, bound directly to solved coordinates.
  parameter Real u[3]={cos(theta),sin(theta),0};
  parameter Real n[3]={-sin(theta),cos(theta),0};
  parameter SI.Position O[3]={0,0.65,0};
  parameter SI.Position P[3]=O+3.15*u+0.15*n;
  parameter SI.Position C[3]=P-R*n;
  parameter SI.Position exitPoint[3]=C+{R,0,0};
  parameter SI.Position springAnchor[3]=O+0.28*u+0.15*n;
  SI.Position blockBack[3]=O+(1.18+q)*u+0.15*n;
  SI.Position blockFront[3]=O+(1.62+q)*u+0.15*n;
  SI.Position hangTop[3]={exitPoint[1],exitPoint[2]-0.55+h,0};
  Shape ramp(shapeType="box",r=O-0.08*n,lengthDirection=u,widthDirection=n,
    length=2.7,width=0.16,height=0.45,color={100,116,139});
  Shape blockShape(shapeType="box",r=blockBack,lengthDirection=u,widthDirection=n,
    length=0.44,width=0.30,height=0.35,color={42,132,188});
  Shape weight(shapeType="box",r=hangTop+{-0.18,-0.2,0},
    length=0.36,width=0.4,height=0.30,color={191,93,58});
  Shape stopShape(shapeType="box",r=springAnchor-0.12*u,
    lengthDirection=u,widthDirection=n,length=0.12,width=0.3,height=0.35,color={92,113,139});
  SheaveView pulley(R=R,center={C[1],C[2]},phi=-q/R,w=-v/R);
  RodView incoming(A=blockFront,B=P),outgoing(A=exitPoint,B=hangTop);
  RodView wrap[16];
  RodView support(radius=0.035,rgb={92,113,139},
    A={C[1],C[2]-0.45,-0.15},B={C[1],C[2],-0.15});
  // A spring made of supported native cylinder primitives, not a browser drawing.
  parameter Integer N=48;
  SI.Position coil[N+1,3];
  RodView wire[N](each radius=0.012,each rgb={51,153,115});
equation
  connect(gravitySlide.flange,sliding.flange_a);
  connect(gravityHang.flange,hanging.flange_b);
  connect(anchor.flange,spring.flange_a);
  connect(spring.flange_b,sliding.flange_a);
  connect(sliding.flange_b,rope.left);
  connect(hanging.flange_a,rope.right);
  connect(axle.flange,rope.axle);
  for i in 1:16 loop
    wrap[i].A=C+R*{cos((pi/2+theta)*(1-(i-1)/16)),sin((pi/2+theta)*(1-(i-1)/16)),0};
    wrap[i].B=C+R*{cos((pi/2+theta)*(1-i/16)),sin((pi/2+theta)*(1-i/16)),0};
  end for;
  for i in 1:N+1 loop
    coil[i,:]=springAnchor+((i-1)/N)*(blockBack-springAnchor)
      +0.085*min(1,min((i-1)/2,(N+1-i)/2))*
       (cos(12*pi*(i-1)/N)*n+sin(12*pi*(i-1)/N)*{0,0,1});
  end for;
  for i in 1:N loop
    wire[i].A=coil[i,:];
    wire[i].B=coil[i+1,:];
  end for;
  assert(noEvent(tension>0 and q> -0.05 and q<0.85),"Outside taut-rope / no-contact modeled interval");
end InclineSpringPulley;
