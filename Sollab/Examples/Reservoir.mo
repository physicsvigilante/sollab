within Sollab.Examples;
package Reservoir "Finite vessel with an upright prism and a permeable floor"
  import SI = Modelica.Units.SI;
  import F = Modelica.Fluid;
  import V = Sollab.Visualizers;
  constant SI.Density rho=1000;
  package Water = Modelica.Media.Water.ConstantPropertyLiquidWater(d_const=rho);

  model Balance
    outer F.System system;
    parameter SI.Area area=.04,B=.01;
    parameter SI.Length H=.2;
    input SI.Volume water;
    input SI.Mass supportedMass;
    SI.Length draft,level,z,zMax,deficit;
    SI.Force support=rho*system.g*B*deficit;
    SI.Volume residual=area*level-B*draft-water;
    Boolean bedLoaded=margin<0 "Contact indicator for subcritical loads";
    SI.Length margin=water/area-(1-B/area)*supportedMass/(rho*B);
  equation
    assert(area>B and B>0 and H>0 and supportedMass<rho*B*H,"Invalid reservoir geometry");
    (draft,level,z,zMax,deficit)=Sollab.Fluids.equilibrium(water/area,B/area,H,supportedMass/(rho*B));
  end Balance;

  model View
    parameter SI.Position x;
    parameter SI.Length width=.2;
    parameter SI.Length H=.2;
    input SI.Height level;
    input SI.Length z;
    input SI.Force reaction;
    V.ProcessViews.Strip liquid(x=x,y=0,vertical=true,width=.40,span=2*level,value=.12,tile(height=.002));
    V.BoxView raft(x=x,y=2*z+H,length=width,height=2*H,depth=.002,
      centerLocal={0,0,.003},color={191,152,105});
    V.BoxView line(x=x,y=2*level,length=.41,height=.003,depth=.002,
      centerLocal={0,0,.006},color={90,209,252});
    V.BoxView bed(x=x,y=-.009,length=.42,height=.018,depth=.01,color={144,148,159});
    V.ProcessViews.Strip load(x=x,y=-.025,width=.012,span=.03*max(0,reaction),value=1);
  end View;

  model Inventory
    extends F.Vessels.OpenTank(redeclare package Medium=Water,nPorts=1,
      crossArea=.04,height=1,use_portsData=false,T_start=293.15,
      energyDynamics=F.Types.Dynamics.FixedInitial,massDynamics=F.Types.Dynamics.FixedInitial);
  end Inventory;

  model Ballast "Left adds external payload, right draws it from the tank"
    inner F.System system(g=9.80665);
    parameter SI.Mass dose=.9;
    parameter SI.Area footprint=.01;
    parameter SI.Time duration=60;
    Inventory tank(level_start=.12);
    F.Sources.MassFlowSource_T feed(redeclare package Medium=Water,nPorts=1,
      use_m_flow_in=true,T=293.15);
    Real added(unit="kg",start=0,fixed=true) "Signed integral of payload flux";
    SI.MassFlowRate rate=if time<duration then dose/duration else
      if time<duration+20 then 0 else if time<2*duration+20 then -dose/duration else 0;
    Balance outside(B=footprint,water=.0048,supportedMass=.8+added);
    Balance inside(B=footprint,water=tank.V,supportedMass=.8+added);
    View left(width=2*sqrt(footprint),x=-.25,level=outside.level,z=outside.z,reaction=outside.support);
    View right(width=2*sqrt(footprint),x=.25,level=inside.level,z=inside.z,reaction=inside.support);
    V.BoxView mass[2](x={-.25,.25},y={2*outside.z+.4,2*inside.z+.4},each length=.055,
      each height=.025,each depth=.015,each centerLocal={0,0,.009},each color={246,186,59});
  equation
    assert(dose>0 and dose<4.8 and dose+.8<200*footprint and duration>0,"Stay below full immersion");
    connect(feed.ports[1],tank.ports[1]);
    feed.m_flow_in=-rate;
    der(added)=rate;
    annotation(experiment(StopTime=160,Interval=.05,Tolerance=1e-10));
  end Ballast;

  model Drain "Drain under actual hydrostatic head, then refill at constant flow"
    inner F.System system(g=9.80665);
    parameter SI.Area orifice=.00002;
    parameter SI.Length cutoff=.06;
    parameter SI.VolumeFlowRate refill=.00004;
    Inventory tank(level_start=.21);
    F.Sources.MassFlowSource_T feed(redeclare package Medium=Water,nPorts=1,
      use_m_flow_in=true,T=293.15);
    Balance floatBody(water=tank.V,supportedMass=1.2);
    Boolean filling(start=false,fixed=true);
    SI.Length head=floatBody.level;
    View section(x=0,level=floatBody.level,z=floatBody.z,reaction=floatBody.support);
  equation
    assert(orifice>0 and cutoff>0 and cutoff<.12 and refill>0,"Invalid drain");
    assert(floatBody.level<tank.height,"Stop before overflow");
    connect(feed.ports[1],tank.ports[1]);
    feed.m_flow_in=rho*(if filling then refill else -orifice*sqrt(2*system.g*max(0,head)));
    when floatBody.level<=cutoff then
      filling=true;
    end when;
    annotation(experiment(StopTime=320,Interval=.05,Tolerance=1e-10));
  end Drain;

end Reservoir;
