package CircularRelease
  partial model Setup
    parameter Real R=1.37, m=0.83, M=0.83, g=9.81, seed=0.035;
    parameter Boolean moving=false annotation(Evaluate=true);
  end Setup;

  model Supported
    extends Setup;
    Real theta(start=seed,fixed=true), w(start=0,fixed=true);
    Real X(start=0,fixed=true), U(start=0,fixed=true);
    Real x=X+R*sin(theta), y=R*cos(theta);
    Real vx=U+R*cos(theta)*w, vy=-R*sin(theta)*w;
    Real N;
  initial equation
    assert(seed>0 and cos(seed)>0 and sin(seed)>0 and N>0,"start on compressive descending branch");
  equation
    der(X)=U;
    der(U)=if moving then -N*sin(theta)/M else 0;
    der(theta)=w;
    R*der(w)=g*sin(theta)-der(U)*cos(theta);
    N=m*(g*cos(theta)-R*w*w+der(U)*sin(theta));
    when N<=0 then terminate("smooth release"); end when;
  end Supported;

  model Flight
    parameter Real x0=0,y0=1,vx0=1,vy0=0,X0=0,U0=0,g=9.81;
    Real x(start=x0,fixed=true),y(start=y0,fixed=true);
    Real vx(start=vx0,fixed=true),vy(start=vy0,fixed=true);
    Real X(start=X0,fixed=true),U(start=U0,fixed=true);
  equation
    der(x)=vx; der(y)=vy; der(vx)=0; der(vy)=-g;
    der(X)=U; der(U)=0;
    when y<=0 then terminate("landing plane"); end when;
  end Flight;

  model Penalty
    extends Setup;
    parameter Real k=1e5, damping=0.7*2*sqrt(k*m);
    // Preload the initial normal balance, including support recoil.
    parameter Real r0=R-m*g*cos(seed)/(k*(1+(if moving then m/M*sin(seed)^2 else 0)));
    Real x(start=r0*sin(seed),fixed=true),y(start=r0*cos(seed),fixed=true);
    Real vx(start=0,fixed=true),vy(start=0,fixed=true);
    Real X(start=0,fixed=true),U(start=0,fixed=true);
    Real r=sqrt((x-X)^2+y^2), nx=(x-X)/r, ny=y/r;
    Real vr=(vx-U)*nx+vy*ny;
    Real rawForce=k*(R-r)-damping*vr;
    Real N=if r<R then max(0,rawForce) else 0;
    discrete Real clearanceTime(start=-1,fixed=true);
    discrete Real releaseTime(start=-1,fixed=true),angle(start=0,fixed=true);
  equation
    der(x)=vx; der(y)=vy; der(vx)=N*nx/m; der(vy)=N*ny/m-g;
    der(X)=U; der(U)=if moving then -N*nx/M else 0;
    when r>=R then clearanceTime=time; end when;
    when rawForce<=0 then releaseTime=time; angle=atan2(nx,ny); end when;
    when y<=0 then terminate("landing plane"); end when;
  end Penalty;

  model Reduced
    "Acceleration-level support law with a one-way switch"
    extends Setup;
    Real x(start=R*sin(seed),fixed=true), y(start=R*cos(seed),fixed=true);
    Real vx(start=0,fixed=true), vy(start=0,fixed=true);
    Real X(start=0,fixed=true), U(start=0,fixed=true);
    Real r=sqrt((x-X)^2+y^2), nx=(x-X)/r, ny=y/r;
    Real vt=(vx-U)*ny-vy*nx;
    Real trial=m*(g*ny-vt^2/r)/(1+(if moving then m/M*nx^2 else 0));
    discrete Boolean supported(start=true,fixed=true);
    Real N=if supported then trial else 0;
  equation
    der(x)=vx; der(y)=vy; der(vx)=N*nx/m; der(vy)=N*ny/m-g;
    der(X)=U; der(U)=if moving then -N*nx/M else 0;
    when trial<=0 then supported=false; end when;
    when y<=0 then terminate("landing plane"); end when;
  end Reduced;

  model Switched
    extends Setup;
    Real x(start=R*sin(seed),fixed=true),y(start=R*cos(seed));
    Real vx(start=0,fixed=true),vy(start=0);
    Real X(start=0,fixed=true),U(start=0,fixed=true),N;
    discrete Boolean supported(start=true,fixed=true);
  equation
    der(x)=vx; der(y)=vy; der(vx)=N*(x-X)/(m*R); der(vy)=N*y/(m*R)-g;
    der(X)=U; der(U)=if moving then -N*(x-X)/(M*R) else 0;
    if supported then (x-X)^2+y^2=R^2; else N=0; end if;
    when N<=0 then supported=false; end when;
    when y<=0 then terminate("landing plane"); end when;
  end Switched;
end CircularRelease;
