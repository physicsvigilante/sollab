package Hybrid
  import P = PlanarMechanics;
  import T = Modelica.Mechanics.Translational.Components;
  import S = Modelica.Mechanics.Translational.Sources;
  import Rot = Modelica.Mechanics.Rotational.Components;

  partial model Base
    inner P.PlanarWorld planarWorld(enableAnimation=false,constantGravity={0,-9.81});
    P.Parts.Fixed origin;
    parameter Boolean moving=false annotation(Evaluate=true);
    parameter Real X0=0,U0=0;
    P.Joints.Prismatic guide(r={1,0},s(start=X0,fixed=true),v(start=U0,fixed=true)) if moving;
    P.Parts.Body carrier(m=0.83,I=0.01) if moving;
    P.Interfaces.Frame_b center;
    Real X=center.x, U=der(X);
  equation
    connect(origin.frame,guide.frame_a);
    connect(guide.frame_b,carrier.frame_a);
    if moving then
      connect(guide.frame_b,center);
    else
      connect(origin.frame,center);
    end if;
  end Base;

  partial model Circular
    extends Base;
    parameter Real R=1.37,seed=0.035;
    P.Joints.Revolute pivot(phi(start=-seed,fixed=true),w(start=0,fixed=true));
    P.Joints.Revolute bearing;
    P.Parts.Body bead(m=0.83,I=0.01,phi(start=0,fixed=true),w(start=0,fixed=true));
    Real N=bead.f[1]*sin(-pivot.phi)+bead.f[2]*cos(pivot.phi);
  equation
    connect(center,pivot.frame_a);
    connect(bearing.frame_b,bead.frame_a);
  end Circular;

  model Supported
    extends Circular;
    P.Parts.FixedTranslation rod(r={0,R});
  equation
    connect(pivot.frame_b,rod.frame_a);
    connect(rod.frame_b,bearing.frame_a);
    when N<=0 then terminate("release boundary"); end when;
  end Supported;

  model MovingSupported
    extends Supported(final moving=true);
  end MovingSupported;

  model Flight
    extends Base;
    parameter Real x0=0,y0=1,vx0=0,vy0=0,phi0=0,w0=0;
    P.Parts.Body bead(m=0.83,I=0.01,r(start={x0,y0},each fixed=true),
      v(start={vx0,vy0},each fixed=true),phi(start=phi0,fixed=true),w(start=w0,fixed=true));
  equation
    when bead.r[2]<=0 then terminate("landing plane"); end when;
  end Flight;

  model MovingFlight
    extends Flight(final moving=true);
  end MovingFlight;

  partial model Radial
    extends Circular;
    parameter Real radius0=R;
    P.Joints.Prismatic radial(r={0,1},useFlange=true,s(start=radius0,fixed=true),v(start=0,fixed=true));
  equation
    connect(pivot.frame_b,radial.frame_a);
    connect(radial.frame_b,bearing.frame_a);
    when bead.r[2]<=0 then terminate("landing plane"); end when;
  end Radial;

  model RadialGap
    parameter Real k=1e5;
    extends Radial(radius0=R-0.83*9.81*cos(seed)/(k*(if moving then 1+sin(seed)^2 else 1)));
    T.ElastoGap gap(c=k,d=0.7*2*sqrt(k*0.83),s_rel0=R);
  equation
    connect(gap.flange_b,radial.flange_a);
    connect(gap.flange_a,radial.support);
  end RadialGap;

  model MovingGap
    extends RadialGap(final moving=true);
  end MovingGap;

  model RadialLatch
    extends Radial;
    T.Brake latch(fn_max=100,cgeo=1);
    discrete Boolean released(start=false,fixed=true);
  equation
    connect(latch.flange_a,radial.flange_a);
    latch.f_normalized=if released then 0 else 1;
    when not pre(released) and N<=0 then released=true; end when;
  end RadialLatch;

  model MovingLatch
    extends RadialLatch(final moving=true);
  end MovingLatch;

  model TetherLatch
    "Negative control: one-way radial latch on an inward tether must refuse r > L after release."
    parameter Real g = 9.81, L = 1.0, m = 1.0;
    parameter Real v0SqOverGL = 3.0, releaseTol = 0.0, stretchTol = 1e-6;
    parameter Boolean guardTether = true;
    final parameter Real v0 = sqrt(v0SqOverGL * g * L);
    inner P.PlanarWorld planarWorld(enableAnimation=false, constantGravity={0,-g});
    P.Parts.Fixed pivot;
    P.Joints.Revolute swing(phi(start=0,fixed=true), w(start=v0/L,fixed=true));
    P.Joints.Prismatic radial(r={0,-1}, useFlange=true, s(start=L,fixed=true), v(start=0,fixed=true));
    P.Joints.Revolute bearing;
    P.Parts.Body bob(m=m, I=0, phi(start=0,fixed=true), w(start=0,fixed=true));
    T.Brake latch(fn_max=500, cgeo=1);
    discrete Boolean released(start=false, fixed=true);
    discrete Boolean escaped(start=false, fixed=true);
    discrete Real tRelease(start=-1.0, fixed=true);
    Real tension = {-sin(swing.phi), cos(swing.phi)}*bob.f;
  equation
    connect(pivot.frame, swing.frame_a);
    connect(swing.frame_b, radial.frame_a);
    connect(radial.frame_b, bearing.frame_a);
    connect(bearing.frame_b, bob.frame_a);
    connect(latch.flange_a, radial.flange_a);
    latch.f_normalized = if released then 0 else 1;
    when not pre(released) and tension <= releaseTol then
      released = true;
      tRelease = time;
    end when;
    when released and radial.s > L + stretchTol then
      escaped = true;
    end when;
    assert(not guardTether or not escaped,
      "TetherLatch: radial one-way latch escaped past r = L (not a unilateral tether)");
  end TetherLatch;

  model Pair
    T.Mass a(m=1.7,s(start=-0.27,fixed=true),v(start=2.7,fixed=true));
    T.Mass b(m=1.7,s(start=0,fixed=true),v(start=0,fixed=true));
    T.Mass rear(m=3.4,s(start=0,fixed=true),v(start=0,fixed=true));
    T.Spring spring(c=49);
  equation
    connect(b.flange_b,spring.flange_a);
    connect(spring.flange_b,rear.flange_a);
    when a.s>=b.s and a.v>b.v then
      reinit(a.v,pre(b.v));
      reinit(b.v,pre(a.v));
    end when;
  end Pair;

  partial model Wheel
    parameter Real R=0.23,x0=0,v0=1.2,p0=-0.08,u0=6;
    parameter Real nx=-0.6,arm=R;
    final parameter Real h=nx-arm/R "Strike port velocity per unit center velocity";
    final parameter Real rollingMass=wheel.m+spin.J/R^2;
    final parameter Real mobility=h^2/rollingMass+1/shot.m;
    T.Mass wheel(m=2.5,s(start=x0,fixed=true),v(start=v0,fixed=true,stateSelect=StateSelect.always));
    Rot.Inertia spin(J=2.5*R^2);
    Rot.IdealGearR2T rolling(ratio=-1/R);
    // Two ideal gears scale the translational contribution to the strike port.
    Rot.IdealGearR2T inputGear(ratio=1),scaleGear(ratio=1/nx);
    Rot.IdealGearR2T eccentric(ratio=1/arm,useSupportT=true);
    T.Mass shot(m=0.5,s(start=p0,fixed=true),v(start=u0,fixed=true));
    Real separation=eccentric.flangeT.s-shot.s;
  equation
    connect(wheel.flange_a,rolling.flangeT);
    connect(rolling.flangeR,spin.flange_a);
    connect(wheel.flange_b,inputGear.flangeT);
    connect(inputGear.flangeR,scaleGear.flangeR);
    connect(scaleGear.flangeT,eccentric.supportT);
    connect(spin.flange_b,eccentric.flangeR);
  end Wheel;

  model WheelReset
    extends Wheel;
    parameter Real e=20/33;
    Real impulse=(1+e)*(shot.v-h*wheel.v)/mobility;
  equation
    when separation<=0 then
      reinit(wheel.v,pre(wheel.v)+h*pre(impulse)/rollingMass);
      reinit(shot.v,pre(shot.v)-pre(impulse)/shot.m);
    end when;
  end WheelReset;

  model WheelGap
    extends Wheel;
    parameter Real zeta=0.2;
    T.ElastoGap gap(c=1e6,d=2*zeta*sqrt(1e6/mobility));
  equation
    connect(shot.flange_b,gap.flange_a);
    connect(gap.flange_b,eccentric.flangeT);
  end WheelGap;

  model WheelProbe
    extends Wheel;
    parameter Real drive=1;
    S.Force2 probe;
  equation
    connect(shot.flange_b,probe.flange_a);
    connect(eccentric.flangeT,probe.flange_b);
    probe.f=drive;
  end WheelProbe;

  model WheelApproach
    extends Wheel;
  equation
    when separation<=0 then terminate("strike boundary"); end when;
  end WheelApproach;

  model Floor
    parameter Real referenceForce=1e5;
    T.Fixed floor;
    T.ElastoGap gap(c=1e5,f_ref=referenceForce,d=2*0.186265695*sqrt(1e5*1.65));
    T.Mass ball(m=1.65,s(start=1.37,fixed=true),v(start=0,fixed=true));
    S.Force gravity;
  equation
    gravity.f=-1.65*9.81;
    connect(gravity.flange,ball.flange_b);
    connect(ball.flange_a,gap.flange_b);
    connect(gap.flange_a,floor.flange);
  end Floor;
end Hybrid;
