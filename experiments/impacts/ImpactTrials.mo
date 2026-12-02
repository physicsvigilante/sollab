package ImpactTrials
  import T = Modelica.Mechanics.Translational.Components;

  model ContactPort
    parameter Real c,d;
    T.ElastoGap element(c=c,d=d);
    Real f=element.f, lossPower=element.lossPower;
    Modelica.Mechanics.Translational.Sources.Position left(exact=true), right(exact=true);
  equation
    connect(left.flange,element.flange_a);
    connect(right.flange,element.flange_b);
  end ContactPort;

  partial model ThreeCarts
    parameter Real m=1.7, springK=49;
    parameter Real a0=-0.27, b0=0, c0=0, va0=2.7, vb0=0, vc0=0;
    Real a(start=a0,fixed=true), b(start=b0,fixed=true), c(start=c0,fixed=true);
    Real va(start=va0,fixed=true), vb(start=vb0,fixed=true), vc(start=vc0,fixed=true);
    Real force, compression=b-c, springForce=springK*compression;
  equation
    der(a)=va; der(b)=vb; der(c)=vc;
    m*der(va)=-force; m*der(vb)=force-springForce; 2*m*der(vc)=springForce;
  end ThreeCarts;

  model PairEvent
    extends ThreeCarts;
    parameter Real e=1;
  equation
    force=0;
    when a>=b and va>vb then
      reinit(va,pre(va)-(1+e)*(pre(va)-pre(vb))/2);
      reinit(vb,pre(vb)+(1+e)*(pre(va)-pre(vb))/2);
    end when;
  end PairEvent;

  model PairPhase
    extends ThreeCarts;
    parameter Boolean approach=true;
  equation
    force=0;
    when approach and a>=b then terminate("impact boundary"); end when;
  end PairPhase;

  model PairGap
    extends ThreeCarts;
    parameter Real k=1e5, zeta=0;
    ContactPort gap(c=k,d=2*zeta*sqrt(k*m/2));
    Real heat(start=0,fixed=true), impulse(start=0,fixed=true);
  equation
    gap.left.s_ref=a; gap.right.s_ref=b; force=-gap.f;
    der(heat)=gap.lossPower; der(impulse)=force;
  end PairGap;

  partial model SupportedWheel
    // Frozen eccentric port geometry, positive x right and rotation CCW.
    parameter Real m=2.5, R=0.23, mp=0.5, nx=-0.6, ny=-0.8, arm=R;
    parameter Real vx0=1.2, rim0=-1.2, vp0=6, mu=0.18;
    Real vx(start=vx0,fixed=true), w(start=rim0/R,fixed=true), vp(start=vp0,fixed=true);
    Real slip=vx+R*w, traction, normalForce, acceleration=der(vx);
  equation
    m*der(vx)=nx*normalForce+traction;
    m*R^2*der(w)=arm*normalForce+R*traction;
    mp*der(vp)=-normalForce;
  end SupportedWheel;

  model WheelEvent
    extends SupportedWheel;
    parameter Real hit=0.015, vpOut=-4;
    final parameter Real J=mp*(vp0-vpOut);
    discrete Boolean sliding(start=false,fixed=true);
  equation
    normalForce=0;
    traction=if sliding then -mu*m*9.81 else 0;
    when time>=hit then
      reinit(vx,pre(vx)+nx*J/m); reinit(w,pre(w)+arm*J/(m*R^2));
      reinit(vp,vpOut);
      sliding=true;
    elsewhen slip<=0 and pre(sliding) then
      sliding=false;
    end when;
  end WheelEvent;

  model WheelGap
    extends SupportedWheel;
    parameter Real k=1e6, zeta=0.2;
    parameter Boolean locked=false "Enforce ideal rolling throughout the strike";
    final parameter Real inverseMass=1/mp+(if locked then (nx-arm/R)^2/(2*m)
      else nx^2/m+arm^2/(m*R^2));
    ContactPort gap(c=k,d=2*zeta*sqrt(k/inverseMass));
    Real projectile(start=-0.08,fixed=true), port(start=0,fixed=true);
    Real impulse(start=0,fixed=true), floorImpulse(start=0,fixed=true), heat(start=0,fixed=true);
  equation
    der(projectile)=vp; der(port)=nx*vx+arm*w;
    gap.left.s_ref=projectile; gap.right.s_ref=port;
    normalForce=-gap.f;
    if locked then der(vx)+R*der(w)=0; else traction=0; end if;
    der(impulse)=normalForce; der(floorImpulse)=traction; der(heat)=gap.lossPower;
  end WheelGap;

  model WheelProbe
    extends SupportedWheel;
    parameter Boolean locked=false;
    parameter Real drive=1;
  equation
    normalForce=drive;
    if locked then der(vx)+R*der(w)=0; else traction=0; end if;
  end WheelProbe;

  model LockedProbe
    extends WheelProbe(final locked=true);
  end LockedProbe;

  model PowerContact
    // Isolated Hunt-Crossley contact. Compression and approach speed positive.
    parameter Real m=1.4, k=40000, alpha=0.16, speed=2.3;
    Real x(start=0,fixed=true), v(start=speed,fixed=true);
    Real force=k*max(x,0)^1.5*(1+alpha*v);
    Real heat(start=0,fixed=true);
  equation
    der(x)=v; m*der(v)=-force;
    der(heat)=k*max(x,0)^1.5*alpha*v^2;
    when x<0 then terminate("separated"); end when;
  end PowerContact;

  model WheelLocked
    extends WheelGap(final locked=true);
  end WheelLocked;

  model WheelPhase
    extends SupportedWheel;
    parameter Boolean approach=true;
    parameter Real hit=0.015;
  equation
    normalForce=0;
    traction=if not approach and slip>0 then -mu*m*9.81 else 0;
    when approach and time>=hit then terminate("strike boundary"); end when;
  end WheelPhase;

  model FloorEvent
    parameter Real h=1.37, g=9.81, m=1.65, e=0.63, cutoff=0.025;
    Real y(start=h,fixed=true), v(start=0,fixed=true);
    discrete Boolean rest(start=false,fixed=true);
    discrete Integer hits(start=0,fixed=true);
  equation
    der(y)=v; der(v)=if rest then 0 else -g;
    when y<=0 and v<0 then
      rest=-e*pre(v)<cutoff;
      reinit(v,if rest then 0 else -e*pre(v));
      hits=pre(hits)+1;
    end when;
  end FloorEvent;

  model FloorPhase
    parameter Real h=1.37, v0=0, g=9.81;
    Real y(start=h,fixed=true), v(start=v0,fixed=true);
  equation
    der(y)=v; der(v)=-g;
    when y<=0 and v<0 then terminate("impact boundary"); end when;
  end FloorPhase;

  model FloorGap
    parameter Real h=1.37, g=9.81, m=1.65, k=1e5, zeta=0.16;
    ContactPort gap(c=k,d=2*zeta*sqrt(k*m));
    Real y(start=h,fixed=true), v(start=0,fixed=true);
    Real heat(start=0,fixed=true), impulse(start=0,fixed=true);
  equation
    gap.left.s_ref=0; gap.right.s_ref=y;
    der(y)=v; m*der(v)=-m*g-gap.f;
    der(heat)=gap.lossPower; der(impulse)=-gap.f;
  end FloorGap;
end ImpactTrials;