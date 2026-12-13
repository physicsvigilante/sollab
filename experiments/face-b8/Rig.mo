within ;
package Rig
  import SI=Modelica.Units.SI;
  import M=Modelica.Mechanics.Translational;
  import E=Modelica.Electrical.Analog.Basic;
  import H=Modelica.Thermal.HeatTransfer;
  import Modelica.Constants.pi;

  import Sollab.Fluids.freeMolecularFace;

  model Probe
    parameter SI.Pressure p=1;
    parameter SI.Temperature T=300,Tw=300;
    parameter SI.MolarMass molarMass=.039948;
    parameter SI.Area A=1e-8;
    parameter SI.Velocity u=0;
    parameter Real alpha=1;
    SI.Force total,extra;
    SI.Power heat;
    Real production(unit="W/K");
  equation
    (total,extra,heat,production)=freeMolecularFace(p,T,Tw,molarMass,A,u,alpha);
  end Probe;

  model Contact "Maxwell monatomic correction to static pressure, stationary bulk gas"
    parameter Integer side "1 when gas is on left, -1 on right";
    parameter Real alpha "Probability of diffuse re-emission";
    input SI.Pressure p;
    parameter SI.Area A;
    parameter SI.MolarMass molarMass=0.039948;
    H.Interfaces.HeatPort_a reservoir "Gas internal-energy correction in addition to static pressure work";
    SI.Temperature T=reservoir.T;
    M.Interfaces.Flange_b flange;
    H.Interfaces.HeatPort_b port;
    SI.Velocity v=der(flange.s);
    SI.Force total,extra,F=side*extra;
    SI.Power Q;
    Real sigma(unit="W/K");
  equation
    assert(abs(side)==1,"Invalid face");
    (total,extra,Q,sigma)=freeMolecularFace(p,T,port.T,molarMass,A,-side*v,alpha);
    flange.f=-F;
    port.Q_flow=-Q;
    reservoir.Q_flow=Q+F*v;
    assert(noEvent(p>0 and A>0 and T>0 and molarMass>0),"Invalid gas data");
    annotation(Documentation(info="<html><p>Use only for normal motion into locally Maxwellian monatomic gas at rest. The gas must present fresh incident velocities. Return flights and drift are excluded. Pressure is absolute and uniform at the face. Positive F acts on the plate along +x, in addition to side*p*A. Positive Q heats the plate. Attach the reservoir port to a consistent gas temperature node. For finite gas use the native cylinder to supply static pressure work. For two equal fixed baths static pressures cancel. Do not add a second heat correction.</p></html>"));
  end Contact;
  model Generator
    parameter Real left=1,right=0,eps=0;
    parameter SI.Resistance loadR=2,coilR=1;
    parameter SI.ElectricalForceConstant k=2e-5;
    parameter SI.Temperature startT=1200;
    parameter SI.Velocity startV=0;
    constant SI.Temperature T=300;
    constant SI.Area A=1e-8;
    constant SI.Pressure p=1;
    constant SI.Mass m=1e-12;
    constant SI.HeatCapacity C=5e-10;
    M.Components.Mass plate(m=m,s(start=0,fixed=true),v(start=startV,fixed=true,nominal=10));
    H.Components.HeatCapacitor body(C=C,T(start=startT,fixed=true));
    H.Components.BodyRadiation rad(final Gr=2*eps*A);
    H.Sources.FixedTemperature room(T=T);
    Contact face[2](side={1,-1},alpha={left,right},each p=p,each A=A);
    E.TranslationalEMF emf(k=k);
    E.Resistor coil(R=coilR),load(R=loadR);
    E.Ground ground;
    SI.Velocity v=plate.v;
    SI.Temperature Tw=body.T;
    SI.Power outputPower=load.v*load.i;
    SI.Energy delivered(start=0,fixed=true,nominal=1e-9);
    SI.Energy winding(start=0,fixed=true,nominal=1e-9);
    SI.Energy extracted(start=0,fixed=true,nominal=1e-9);
    SI.Entropy loss(start=0,fixed=true,nominal=1e-9);
    SI.Energy available=C*(Tw-T-T*log(Tw/T))+0.5*m*v*v;
    final parameter SI.Energy initialExergy=C*(startT-T-T*log(startT/T))+0.5*m*startV^2;
    SI.Energy residual=initialExergy-available-extracted-T*loss;
  equation
    assert(loadR>0 and coilR>0 and k>=0 and eps>=0 and eps<=1 and startT>0,"Invalid circuit or wall");
    for i in 1:2 loop
      connect(face[i].flange,plate.flange_a);
      connect(face[i].port,body.port);
      connect(face[i].reservoir,room.port);
    end for;
    connect(body.port,rad.port_a);
    connect(rad.port_b,room.port);
    connect(plate.flange_b,emf.flange);
    connect(emf.p,coil.p);
    connect(coil.n,load.p);
    connect(load.n,emf.n);
    connect(emf.n,ground.p);
    der(delivered)=outputPower;
    der(winding)=coil.v*coil.i;
    der(extracted)=emf.f*v;
    der(loss)=sum(face.sigma)+rad.Q_flow*(1/T-1/Tw);
  end Generator;
  model Chambers "Idealized instantaneous mixing, two sealed gas inventories"
    constant SI.Area A=1e-8;
    constant SI.Pressure p0=1;
    constant SI.Temperature T0=300;
    constant SI.Mass m=1e-12;
    constant SI.HeatCapacity C=5e-10;
    constant Real R=Modelica.Constants.R;
    parameter SI.Length L=3 "Initial gas volume per area on each side";
    parameter SI.Temperature startT=1200;
    parameter Real left=1,right=0;
    parameter SI.Resistance loadR=4;
    parameter SI.ElectricalForceConstant k=2e-5;
    final parameter SI.AmountOfSubstance N=p0*A*L/(R*T0);
    M.Components.Mass plate(m=m,s(start=0,fixed=true),v(start=0,fixed=true,nominal=10));
    M.Components.Fixed base;
    H.Components.HeatCapacitor body(C=C,T(start=startT,fixed=true));
    Sollab.Thermo.IdealGasCylinder gas[2](each n=N,each C_v=1.5*R,each R=R,each A=A,each V_0=A*L,
      each s_0=0,e={1,-1},each p_amb=p0,each V_min=.001*A*L,each V_max=2*A*L,each T_max=10000,
      each T(start=T0,fixed=true));
    Contact face[2](side={1,-1},alpha={left,right},p=gas.p,each A=A);

    E.TranslationalEMF emf(k=k);
    E.Resistor coil(R=1),load(R=loadR);
    E.Ground ground;
    SI.Velocity v=plate.v;
    SI.Position x=plate.s;
    SI.Temperature Tw=body.T;
    SI.Energy delivered(start=0,fixed=true,nominal=1e-9);
    SI.Energy extracted(start=0,fixed=true,nominal=1e-9);
    SI.Entropy produced(start=0,fixed=true,nominal=1e-9);
    SI.Energy residual=C*(Tw-startT)+0.5*m*v^2+extracted+1.5*N*R*(sum(gas.T)-2*T0);
    SI.Entropy entropy=C*log(Tw/startT)+N*R*sum(1.5*log(gas[i].T/T0)+log(gas[i].V/(A*L)) for i in 1:2);
  equation
    assert(L>0 and loadR>0 and startT>0,"Invalid reservoir");
    for i in 1:2 loop
      connect(gas[i].flange_a,base.flange);
      connect(gas[i].flange_b,plate.flange_a);
      connect(plate.flange_a,face[i].flange);
      connect(face[i].port,body.port);
      connect(face[i].reservoir,gas[i].heatPort);

    end for;
    connect(plate.flange_b,emf.flange);
    connect(emf.p,coil.p);
    connect(coil.n,load.p);
    connect(load.n,emf.n);
    connect(emf.n,ground.p);
    der(delivered)=load.v*load.i;
    der(extracted)=emf.f*v;
    der(produced)=sum(face.sigma);
  end Chambers;
  model View "Compare perfectly specular and partially accommodating right faces"
    import V=Sollab.Visualizers.ProcessViews;
    constant SI.Length unitLength=1;
    constant SI.Energy scale=6e-9;
    Chambers test[2](each final L=30,right={0,.1});
    SI.Position centre[2]=unitLength*{test[i].x/test[i].L for i in 1:2};
    V.Strip blue[2](each x=-1.02,y={.5,-.2},span=fill(1,2)+centre,each width=.24,
      value={(test[i].gas[1].T-300)/300 for i in 1:2});
    V.Strip red[2](x=centre+fill(.02,2),y={.5,-.2},span=fill(1,2)-centre,each width=.24,
      value={(test[i].gas[2].T-300)/300 for i in 1:2});
    V.Strip wall[2](x=centre-fill(.02,2),y={.5,-.2},each span=.04,each width=.34,
      value={(test[i].Tw-300)/900 for i in 1:2});
    V.Strip energy[2](each x=-1,y={.24,-.46},span=2*unitLength*test.delivered/scale,each width=.06,each value=.78);
    Sollab.Visualizers.BoxView tick[2](each x=0,y={.73,.03},each length=.01,each height=.09,each depth=.01);
    annotation(experiment(StopTime=8,Interval=.004,Tolerance=1e-11));
  end View;
end Rig;
