within;
package CompoundAtwood
  import SI=Modelica.Units.SI;
  import Shape=Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import RodView=PulleyLab.RodView;
  import SheaveView=PulleyLab.SheaveView;
  import Modelica.Constants.pi;

  model IdealRope "One taut inextensible rope over a negligible-inertia sheave"
    Modelica.Mechanics.Translational.Interfaces.Flange_a left,right,axle;
    output SI.Force T=-left.f;
  equation
    left.s+right.s=2*axle.s;
    left.f=right.f;
    axle.f=-2*left.f;
  end IdealRope;

  model OverheadRopeView "Two vertical legs and a half-turn wrap"
    parameter SI.Radius R=0.38;
    parameter Integer nArc=12;
    parameter Integer ropeRGB[3]={225,157,44};
    parameter Integer wheelRGB[3]={92,113,139};
    input SI.Position center[2];
    input SI.Position yLeft,yRight;
    input SI.Angle phi;
    input SI.AngularVelocity w;
    SheaveView wheel(R=R,center=center,phi=phi,w=w,rgb=wheelRGB);
    RodView leftLeg(rgb=ropeRGB,A={center[1]-R,yLeft,0},B={center[1]-R,center[2],0});
    RodView rightLeg(rgb=ropeRGB,A={center[1]+R,center[2],0},B={center[1]+R,yRight,0});
    RodView wrap[nArc](each rgb=ropeRGB);
  equation
    for j in 1:nArc loop
      wrap[j].A={center[1]-R*cos(pi*(j-1)/nArc),center[2]+R*sin(pi*(j-1)/nArc),0};
      wrap[j].B={center[1]-R*cos(pi*j/nArc),center[2]+R*sin(pi*j/nArc),0};
    end for;
  end OverheadRopeView;

  model WeightView
    input SI.Position x,yTop;
    parameter Integer rgb[3]={191,93,58};
    Shape solid(shapeType="box",r={x-0.18,yTop-0.2,0},
      length=0.36,width=0.4,height=0.25,color=rgb);
  end WeightView;

  model View
    parameter SI.Radius R1=0.62,R2=0.38;
    parameter SI.Position H=3.8,P0=2.5,A0=2.5,B0=1.55,C0=1.55;
    input SI.Position qA,qP,qB,qC;
    input SI.Velocity vA,vP,vB;
    OverheadRopeView top(R=R1,center={0,H},yLeft=A0+qA,
      yRight=P0+qP+R2+0.15,phi=-qA/R1,w=-vA/R1);
    OverheadRopeView bottom(R=R2,center={R1,P0+qP},yLeft=B0+qB,yRight=C0+qC,
      phi=(qP-qB)/R2,w=(vP-vB)/R2,ropeRGB={35,154,120},wheelRGB={42,132,188});
    WeightView A(x=-R1,yTop=A0+qA,rgb={191,93,58});
    WeightView B(x=R1-R2,yTop=B0+qB,rgb={60,126,186});
    WeightView C(x=R1+R2,yTop=C0+qC,rgb={128,89,173});
    Shape ceiling(shapeType="box",r={-0.92,H+R1+0.2,-0.15},
      length=1.84,width=0.12,height=0.24,color={100,115,132});
    RodView fixedMount(radius=0.025,rgb={100,115,132},
      A={0,H,-0.15},B={0,H+R1+0.2,-0.15});
    RodView hanger(radius=0.025,rgb={100,115,132},
      A={R1,P0+qP,-0.15},B={R1,P0+qP+R2+0.15,-0.15});
    RodView hangerEye(radius=0.025,rgb={100,115,132},
      A={R1,P0+qP+R2+0.15,-0.15},B={R1,P0+qP+R2+0.15,0});
  end View;

  model Machine "Compound Atwood: three weights and translating sheave assembly"
    parameter Boolean animation=true;
    parameter SI.Mass mA=2.6,mP=0.4,mB=1.1,mC=1.3;
    parameter SI.Acceleration g=9.81;
    Modelica.Mechanics.Translational.Components.Mass massA(m=mA,s(start=0,fixed=true),v(start=0,fixed=true));
    Modelica.Mechanics.Translational.Components.Mass massP(m=mP);
    Modelica.Mechanics.Translational.Components.Mass massB(m=mB,s(start=0,fixed=true),v(start=0,fixed=true));
    Modelica.Mechanics.Translational.Components.Mass massC(m=mC);
    Modelica.Mechanics.Translational.Components.Fixed ceilingAnchor;
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityA(f_constant=-mA*g);
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityP(f_constant=-mP*g);
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityB(f_constant=-mB*g);
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityC(f_constant=-mC*g);
    IdealRope upper,lower;
    View visuals(qA=massA.s,qP=massP.s,qB=massB.s,qC=massC.s,
      vA=massA.v,vP=massP.v,vB=massB.v) if animation;
    output SI.Position qA=massA.s,qP=massP.s,qB=massB.s,qC=massC.s;
    output SI.Velocity vA=massA.v,vP=massP.v,vB=massB.v,vC=massC.v;
    output SI.Acceleration aA=massA.a,aP=massP.a,aB=massB.a,aC=massC.a;
    output SI.Force T1=upper.T,T2=lower.T;
    output SI.Energy energyResidual=(mA*vA^2+mP*vP^2+mB*vB^2+mC*vC^2)/2+
      g*(mA*qA+mP*qP+mB*qB+mC*qC);
  equation
    connect(upper.axle,ceilingAnchor.flange);
    connect(upper.left,massA.flange_a);
    connect(upper.right,massP.flange_a);
    connect(lower.axle,massP.flange_a);
    connect(lower.left,massB.flange_a);
    connect(lower.right,massC.flange_a);
    connect(gravityA.flange,massA.flange_b);
    connect(gravityP.flange,massP.flange_b);
    connect(gravityB.flange,massB.flange_b);
    connect(gravityC.flange,massC.flange_b);
  end Machine;

  model Swapped
    extends Machine(mB=1.3,mC=1.1);
  end Swapped;
  model Bare
    extends Machine(animation=false);
  end Bare;
end CompoundAtwood;
