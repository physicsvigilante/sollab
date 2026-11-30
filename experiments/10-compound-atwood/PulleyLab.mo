within;
package PulleyLab
  import SI=Modelica.Units.SI;
  import Shape=Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape;
  import Frames=Modelica.Mechanics.MultiBody.Frames;
  import Modelica.Constants.pi;

  model RodView "A native cylinder between two authored points"
    input SI.Position A[3];
    input SI.Position B[3];
    parameter SI.Radius radius=0.008;
    parameter Integer rgb[3]={225,157,44};
    Shape tube(shapeType="cylinder",r=A,
      lengthDirection=(B-A)/Modelica.Math.Vectors.length(B-A),
      widthDirection={0,0,1},length=Modelica.Math.Vectors.length(B-A),
      width=2*radius,height=2*radius,color=rgb);
  end RodView;

  model SheaveView "Massless sheave presentation with a rotating material marker"
    parameter SI.Radius R=0.28 "Ideal rope centerline radius";
    input SI.Position center[2];
    input SI.Angle phi;
    input SI.AngularVelocity w;
    parameter Integer rgb[3]={80,135,195};
    Shape disc(shapeType="cylinder",r={center[1],center[2],-0.07},
      lengthDirection={0,0,1},widthDirection={1,0,0},
      length=0.14,width=2*(R-0.012),height=2*(R-0.012),color=rgb);
    Shape marker(shapeType="box",r={center[1],center[2],0.08},
      R=Frames.planarRotation({0,0,1},phi,w),
      length=0.82*R,width=0.026,height=0.016,color={248,248,248});
  end SheaveView;

  model TackleView "Alternating moving/fixed sheaves; one ideal reeved rope"
    parameter Integer n(min=1)=2 "Moving sheaves; mechanical advantage is 2*n";
    parameter Integer nArc(min=4)=12 "Visual chord subdivisions per semicircle";
    parameter SI.Radius R=0.28;
    parameter SI.Position H=3.2;
    parameter SI.Position y0=1.3;
    parameter SI.Position z0=2.65;
    input SI.Position q "Upward moving assembly displacement";
    input SI.Velocity v;
    input SI.Position sFree "Upward free weight displacement";
    SI.Position y=y0+q;
    SI.Position z=z0+sFree;
    SheaveView lower[n](each R=R,each rgb={42,132,188});
    SheaveView upper[n](each R=R,each rgb={92,113,139});
    RodView leg[2*n+1];
    RodView lowerArc[n,nArc],upperArc[n,nArc];
    RodView upperMount[n](each radius=0.027,each rgb={100,115,132});
    RodView lowerMount[n](each radius=0.027,each rgb={100,115,132});
    RodView anchor(radius=0.024,rgb={100,115,132},
      A={0,H,0},B={0,H+R+0.18,-0.12});
    Shape ceiling(shapeType="box",r={-0.2,H+R+0.18,-0.12},
      length=4*n*R+0.4,width=0.12,height=0.20,color={111,125,141});
    Shape carrier(shapeType="box",r={R-0.22,y-R-0.16,-0.1},
      length=(4*n-4)*R+0.44,width=0.12,height=0.20,color={76,97,117});
    Shape loadBlock(shapeType="box",r={(2*n-1)*R-0.22,y-R-0.45,0},
      length=0.44,width=0.46,height=0.30,color={36,116,175});
    Shape freeBlock(shapeType="box",r={4*n*R-0.18,z-0.22,0},
      length=0.36,width=0.44,height=0.25,color={191,93,58});
  equation
    for i in 1:n loop
      lower[i].center={(4*i-3)*R,y};
      upper[i].center={(4*i-1)*R,H};
      lower[i].phi=(2*i-1)*q/R;
      lower[i].w=(2*i-1)*v/R;
      upper[i].phi=-2*i*q/R;
      upper[i].w=-2*i*v/R;
      leg[2*i-1].A={(4*i-4)*R,H,0};
      leg[2*i-1].B={(4*i-4)*R,y,0};
      leg[2*i].A={(4*i-2)*R,y,0};
      leg[2*i].B={(4*i-2)*R,H,0};
      upperMount[i].A={(4*i-1)*R,H,-0.12};
      upperMount[i].B={(4*i-1)*R,H+R+0.18,-0.12};
      lowerMount[i].A={(4*i-3)*R,y-R-0.16,-0.1};
      lowerMount[i].B={(4*i-3)*R,y,-0.1};
      for j in 1:nArc loop
        lowerArc[i,j].A={(4*i-3)*R-R*cos(pi*(j-1)/nArc),
          y-R*sin(pi*(j-1)/nArc),0};
        lowerArc[i,j].B={(4*i-3)*R-R*cos(pi*j/nArc),
          y-R*sin(pi*j/nArc),0};
        upperArc[i,j].A={(4*i-1)*R-R*cos(pi*(j-1)/nArc),
          H+R*sin(pi*(j-1)/nArc),0};
        upperArc[i,j].B={(4*i-1)*R-R*cos(pi*j/nArc),
          H+R*sin(pi*j/nArc),0};
      end for;
    end for;
    leg[2*n+1].A={4*n*R,H,0};
    leg[2*n+1].B={4*n*R,z,0};
  end TackleView;

  model Tackle "Native ideal transmission equivalent of one inextensible reeved rope"
    parameter Integer n(min=1)=2;
    parameter Boolean animation=true;
    parameter SI.Mass M=4 "Moving assembly mass";
    parameter SI.Mass m=4.4/(2*n) "Free counterweight";
    parameter SI.Acceleration g=9.81;
    parameter SI.Radius R=0.28;
    parameter SI.Position H=3.2;
    parameter SI.Position y0=1.3;
    parameter SI.Position z0=2.65;
    Modelica.Mechanics.Translational.Components.Mass load(
      m=M,s(start=0,fixed=true),v(start=0,fixed=true));
    Modelica.Mechanics.Translational.Components.Mass freeWeight(m=m);
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityLoad(f_constant=-M*g);
    Modelica.Mechanics.Translational.Sources.ConstantForce gravityFree(f_constant=-m*g);
    // A virtual shared rotational coordinate encodes the rope length constraint.
    // It is not a model of meshing gears or of sheave inertia.
    Modelica.Mechanics.Rotational.Components.IdealGearR2T loadTransmission(ratio=1/R);
    Modelica.Mechanics.Rotational.Components.IdealGearR2T freeTransmission(ratio=-1/(2*n*R));
    TackleView visuals(n=n,R=R,H=H,y0=y0,z0=z0,q=load.s,
      v=load.v,sFree=freeWeight.s) if animation;
    output SI.Position q=load.s;
    output SI.Position sFree=freeWeight.s;
    output SI.Velocity v=load.v;
    output SI.Velocity vFree=freeWeight.v;
    output SI.Acceleration a=load.a;
    output SI.Acceleration aFree=freeWeight.a;
    output SI.Force tension=-freeTransmission.flangeT.f;
    output SI.Force supportForce=-loadTransmission.flangeT.f;
    output SI.Length ropeLength=2*n*(H-y0-q)+H-z0-sFree+2*n*pi*R;
    output SI.Energy energyResidual=M*v^2/2+m*vFree^2/2+M*g*q+m*g*sFree;
  equation
    connect(gravityLoad.flange,load.flange_a);
    connect(gravityFree.flange,freeWeight.flange_a);
    connect(load.flange_b,loadTransmission.flangeT);
    connect(freeWeight.flange_b,freeTransmission.flangeT);
    connect(loadTransmission.flangeR,freeTransmission.flangeR);
  end Tackle;

  model TwoToOne
    extends Tackle(n=1);
  end TwoToOne;
  model FourToOne
    extends Tackle(n=2);
  end FourToOne;
  model SixToOne
    extends Tackle(n=3);
  end SixToOne;
  model FourToOneBare
    extends Tackle(n=2,animation=false);
  end FourToOneBare;
end PulleyLab;
