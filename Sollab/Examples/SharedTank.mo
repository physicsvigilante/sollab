within Sollab.Examples;
package SharedTank "Loading and heave in a finite hydrostatic bath"
  import SI=Modelica.Units.SI;
  import M=Modelica.Mechanics.Translational.Components;
  import Box=Sollab.Visualizers.BoxView;

  model Load "Compare external ballast with water transferred from the tank"
    parameter SI.Mass dose=1.2 "Final ballast on the first float";
    parameter Real internal(min=0,max=1)=0 "Fraction drawn from this tank";
    parameter SI.Area second=.015;
    final parameter SI.Area B[2]={.01,second};
    final parameter SI.Density rho=1000;
    final parameter SI.Time duration=10;
    SI.Mass added=dose*min(1,time/duration);
    SI.Volume V=.008-internal*added/rho;
    SI.Length D[2]={.04+added/(rho*B[1]),.06};
    SI.Length d[2],z[2],h;
    Boolean grounded[2];
    SI.Force support[2]=rho*9.81*(B .* (D-d));
    Box blocks[2](x={-.09,.09},y=z+fill(.1,2),length={.10,.12},each height=.2,
      each depth=.01,color={{195,116,51},{52,142,115}});
    Box level(x=0,y=h,length=.36,height=.002,depth=.002,centerLocal={0,0,.01},color={23,86,184});
    Box bed(x=0,y=-.003,length=.36,height=.006,depth=.01);
  equation
    assert(dose>=0 and internal>=0 and internal<=1 and second>0,"Invalid loading");
    // Each freely supported draft is capped by the load, height and local depth.
    (h,d)=Sollab.Fluids.sharedLevel(.1,V,B,{min(.2,D[i]) for i in 1:2},{0,0});
    for i in 1:2 loop
      grounded[i]=D[i]>=min(.2,h);
      z[i]=if D[i]<.2 then max(0,h-D[i]) else 0;
    end for;
    // Even full immersion gives h < .08 + .20, below the .30 m rim.
    annotation(experiment(StopTime=10,Interval=.01,Tolerance=1e-10),
      Documentation(info="<html><p>Positive loads, water-permeable bed. At neutral buoyancy
      show the lowest admissible clearance. Compare h, z[2] and support[1].
      Quasi-static loading, no transient transfer dynamics. Widths schematic.</p></html>"));
  end Load;

  model Motion "Zero-fluid-inertia thought experiment on heave with an optional external spring and damper"
    parameter SI.Position x1=.01,x2=0 "Release offsets";
    parameter SI.TranslationalSpringConstant k=0;
    parameter SI.TranslationalDampingConstant damping=0;
    parameter SI.Volume extra=0 "Volume added during the first second";
    final parameter SI.Time fillTime=1;
    Sollab.Fluids.SharedBuoyancy1D tank(A=.05,B={.01,.01},H={.2,.2},rim=.45,g=9.81,
      V=.01+extra*min(time/fillTime,1));
    M.Mass body[2](each m=1,s(each nominal=.1,start={.14+x1,.14+x2},each fixed=true),each v(nominal=.2,start=0,fixed=true));
    Modelica.Mechanics.Translational.Sources.ConstantForce weight[2](each f_constant=-9.81);
    M.SpringDamper link(c=max(0,k),d=max(0,damping),s_rel0=0);
    SI.Energy lost(nominal=.01,start=0,fixed=true),supplied(nominal=.1,start=0,fixed=true);
    SI.Energy balance=tank.potential+sum(body[i].m*(body[i].v^2/2+tank.g*body[i].s)
      for i in 1:2)+k*link.s_rel^2/2+lost-supplied;
    Box blocks[2](x={-.08,.08},y=body.s+fill(.1,2),each length=.1,each height=.2,
      each depth=.01,color={{195,116,51},{52,142,115}});
    Box level(x=0,y=tank.h,length=.32,height=.002,depth=.002,centerLocal={0,0,.01},color={23,86,184});
  equation
    assert(k>=0 and damping>=0,"Nonnegative coupling required");
    for i in 1:2 loop
      connect(tank.flange[i],body[i].flange_a);
      connect(weight[i].flange,body[i].flange_b);
    end for;
    connect(link.flange_a,body[1].flange_b);
    connect(link.flange_b,body[2].flange_b);
    der(lost)=damping*link.v_rel^2;
    der(supplied)=tank.rho*tank.g*tank.h*(if time<fillTime then extra/fillTime else 0);
    annotation(experiment(StopTime=5,Interval=.002,Tolerance=1e-11),
      Documentation(info="<html><p>The cancellation is specific to instantaneous hydrostatics. At this blockage a 2D potential-flow benchmark gives about 8.69 rad/s for symmetric heave versus 12.79 here. Compare k=0 and 32.7 N/m. Equal bodies have equal mode
      frequencies at 32.7, suppressing transfer at constant volume without damping.
      Ideal vertical coupling is schematic and is not drawn. No fluid inertia or slosh.</p></html>"));
  end Motion;
end SharedTank;
