model MovingWedge
  import SI=Modelica.Units.SI;
  import Shape=Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import RodView=PulleyLab.RodView;
  import SheaveView=PulleyLab.SheaveView;
  import pi=Modelica.Constants.pi;
  parameter SI.Angle theta=pi/6;
  parameter SI.Mass W=5 "Freely translating wedge and attached supports", M=2,m=1.5;
  parameter SI.TranslationalSpringConstant k=12;
  parameter SI.Acceleration g=9.81;
  parameter SI.Length R=0.28,L=0.9,L0=0.8;
  final parameter SI.Mass A=W+M+m,B=M*cos(theta),D=M+m;
  final parameter SI.Mass effectiveMass=D-B^2/A;
  final parameter SI.Position equilibrium=((m-M*sin(theta))*g-k*(L-L0))/k;
  output SI.Position X(start=0,fixed=true) "Wedge displacement, right positive";
  output SI.Position q(start=0,fixed=true) "Block displacement relative to wedge, uphill positive";
  output SI.Velocity V(start=0,fixed=true),v(start=0,fixed=true);
  output SI.Position h=-q "Guided weight's vertical displacement, upward positive";
  output SI.Acceleration aWedge=der(V),a=der(v);
  output SI.Force tension=m*(g-a),springForce=k*(L+q-L0);
  output SI.Force normalReaction=M*(g*cos(theta)-aWedge*sin(theta));
  output SI.Position blockX=X+q*cos(theta),blockY=q*sin(theta);
  output SI.Momentum horizontalMomentum=A*V+B*v;
  output SI.Energy energyResidual=(A*V^2+2*B*V*v+D*v^2)/2+
    (M*sin(theta)-m)*g*q+k*((L+q-L0)^2-(L-L0)^2)/2;
  output SI.Length analyticalError=q-equilibrium*(1-cos(sqrt(k/effectiveMass)*time));
  // Native visual declarations, bound directly to solved coordinates.
  parameter Real u[3]={cos(theta),sin(theta),0};
  parameter Real n[3]={-sin(theta),cos(theta),0};
  SI.Position O[3]={X,0.65,0};
  SI.Position P[3]=O+3.15*u+0.15*n;
  SI.Position C[3]=P-R*n;
  SI.Position exitPoint[3]=C+{R,0,0};
  SI.Position springAnchor[3]=O+0.28*u+0.15*n;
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
  // A visible mobile frame, with a vertical guide rigidly attached to it.
  Shape floorShape(shapeType="box",r={-1.1,0.02,0},length=5.5,width=0.1,height=0.72,color={155,163,172});
  Shape baseFrame(shapeType="box",r={X-0.22,0.15,0},length=3.62,width=0.16,height=0.48,color={100,116,139});
  RodView lowBrace(radius=0.045,rgb={100,116,139},
    A={X+0.04,0.23,-0.15},B=O-0.08*n+{0,0,-0.15});
  RodView highBrace(radius=0.045,rgb={100,116,139},
    A={C[1],0.23,-0.15},B={C[1],C[2]-0.45,-0.15});
  RodView guideLeft(radius=0.018,rgb={100,116,139},
    A={exitPoint[1]-0.21,0.23,-0.20},B={exitPoint[1]-0.21,exitPoint[2]-0.1,-0.20});
  RodView guideRight(radius=0.018,rgb={100,116,139},
    A={exitPoint[1]+0.21,0.23,-0.20},B={exitPoint[1]+0.21,exitPoint[2]-0.1,-0.20});
  RodView guideCrossbar(radius=0.018,rgb={100,116,139},
    A={exitPoint[1]-0.21,exitPoint[2]-0.1,-0.20},B={exitPoint[1]+0.21,exitPoint[2]-0.1,-0.20});
equation
  der(X)=V;
  der(q)=v;
  // Native coupled equations from the kinetic energy and ideal rope constraint.
  A*aWedge+B*a=0;
  B*aWedge+D*a=(m-M*sin(theta))*g-springForce;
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
  assert(noEvent(tension>0 and normalReaction>0 and q> -0.05 and q<0.85),"Outside taut-rope / contact-free domain");
  assert(noEvent(abs(horizontalMomentum)<1e-6 and abs(energyResidual)<1e-5 and abs(analyticalError)<1e-6),"Conservation or analytical motion mismatch");
end MovingWedge;
