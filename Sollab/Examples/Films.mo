within Sollab.Examples;
package Films "Gas exchange and heating of thin spherical films"
  import SI=Modelica.Units.SI;
  import F=Modelica.Fluid;
  import Air=Modelica.Media.Air.SimpleAir;
  import H=Modelica.Thermal.HeatTransfer;
  import pi=Modelica.Constants.pi;

  model Pair "Two isothermal bubbles connected through a finite gas chamber"
    parameter SI.Volume capacity=.04 "Central chamber volume";
    parameter SI.Pressure offset=0 "Change in total nRT divided by chamber volume";
    parameter SI.Radius meanRadius=.005 "Initial mean radius";
    parameter Real bias=.04 "Left/right initial radii are meanRadius times (1 +/- bias)";
    constant SI.Pressure ambient=101325;
    constant SI.Radius a=.005;
    constant Real elasticity=.99;
    final parameter SI.Radius radii[2]=meanRadius*{1+bias,1-bias};
    final parameter Real ratios[2]={max(1e-6,radii[i]/a) for i in 1:2};
    final parameter SI.Energy inventory[2]={4*pi*a^3/3*(ambient*ratios[i]^3
      +36*(1+elasticity*log(ratios[i]))*ratios[i]^2) for i in 1:2};
    final parameter SI.Pressure charge=35.90213395655+offset+
      (2*(ambient+36)*4*pi*a^3/3-sum(inventory))/max(capacity,1e-12)
      "Compensate the initial bubble charge so bias preserves total inventory";
    inner F.System system(final p_ambient=ambient);
    F.Vessels.ClosedVolume chamber(redeclare package Medium=Air,V=capacity,nPorts=2,
      use_portsData=false,use_HeatTransfer=true,p_start=system.p_ambient+charge,T_start=300,
      massDynamics=F.Types.Dynamics.DynamicFreeInitial,energyDynamics=F.Types.Dynamics.DynamicFreeInitial);
    H.Sources.FixedTemperature bath(T=300);
    F.Pipes.StaticPipe pipe[2](redeclare each package Medium=Air,each length=.025,
      each diameter=.0005,each roughness=0,each flowModel(useUpstreamScheme=false,from_dp=true));
    Sollab.Fluids.SphericalGas bubble[2](each nPorts=1,final initialRadius=radii,each final doubleSurface=true,each final minimumRadius=.001);
    SI.Pressure centre=chamber.medium.p;
    SI.Radius r[2]=bubble.r;
    SI.Power loss;
    Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape spheres[2](
      each shapeType="sphere",each lengthDirection={1,0,0},each widthDirection={0,1,0},
      r={{-.8-80*r[1],0,0},{.8-80*r[2],0,0}},length=160*r,width=160*r,height=160*r,
      color={{57,174,210},{240,152,65}});
    Sollab.Visualizers.RodView tube(A={-.8,0,0},B={.8,0,0},radius=.02);
  initial equation
    centre=system.p_ambient+charge;
  equation
    assert(capacity>=1e-9 and min(radii)>.001 and abs(bias)<1 and abs(charge)<100,"Invalid chamber or film parameters");
    assert(sum(r)<.02,"Outside non-overlapping sphere display range");
    connect(bath.port,chamber.heatPort);
    for i in 1:2 loop
      bubble[i].gamma=.045*(1+elasticity*log(r[i]/.005));
      connect(bubble[i].heatPort,bath.port);
      connect(bubble[i].ports[1],pipe[i].port_a);
      connect(pipe[i].port_b,chamber.ports[i]);
    end for;
    loss=sum(Air.R_gas*300*pipe[i].port_a.m_flow*log(bubble[i].p/centre) for i in 1:2);
    annotation(experiment(StopTime=60000,Interval=10,Tolerance=1e-11),
      Documentation(info="<html><p>Change bias from 0.04 to 0.12 at fixed total gas. Chamber initial gauge pressure compensates for both starting radii. Keep |charge| below 100 Pa. Tubes and chamber are schematic, with no acoustic or inertial transients. Both radii use the same 80x scale.</p></html>"));
  end Pair;

  model Pulse "Sealed gas heated for ten seconds with a finite liquid film"
    parameter SI.Length thickness=1e-6 "Initial film thickness";
    parameter SI.ThermalConductance G=1e-5 "Gas to film";
    parameter Real slope(unit="N/(m.K)")=-.00015 "Temperature derivative of tension";
    constant SI.Radius r0=.001;
    constant SI.Temperature T0=300;
    constant SI.SurfaceTension g0=.045;
    constant SI.Pressure ambient=101325;
    constant SI.Mass m0=(ambient+4*g0/r0)*4*pi*r0^3/(3*Air.R_gas*T0);
    inner F.System system(final p_ambient=ambient);
    Sollab.Fluids.SphericalGas bubble(final initialRadius=r0,final doubleSurface=true,T(final start=T0,fixed=true));
    H.Sources.PrescribedHeatFlow heater(final alpha=0),surface(final alpha=0);
    H.Components.HeatCapacitor film(final C=4*pi*r0^2*thickness*1000*4200,
      T(stateSelect=StateSelect.always,final start=T0,fixed=true));
    H.Components.ThermalConductor contact(final G=G);
    SI.Temperature T=bubble.T;
    SI.Temperature Tf=film.T;
    SI.Radius r=bubble.r;
    SI.Length currentThickness=thickness*(r0/r)^2;
    SI.Entropy generation(start=0,nominal=1e-9,fixed=true);
    Modelica.Mechanics.MultiBody.Visualizers.Advanced.Shape sphere(
      shapeType="sphere",lengthDirection={1,0,0},widthDirection={0,1,0},
      r={-.55-400*r,0,0},length=800*r,width=800*r,height=800*r,color={57,174,210});
    Sollab.Visualizers.ProcessViews.Strip gasRise(x=0,y=.1,span=.01+.04*(T-T0),value=(T-T0)/35);
    Sollab.Visualizers.ProcessViews.Strip filmRise(x=0,y=-.1,span=.01+.04*(Tf-T0),value=(Tf-T0)/35);
  equation
    assert(not initial() or (abs(Tf-T0)<1e-7 and abs(T-T0)<1e-7),"Film and gas must start at 300 K");
    assert(G>=0 and thickness>=1e-7 and thickness<=1e-5 and abs(slope)<=.00015,"Invalid film parameters");
    connect(heater.port,bubble.heatPort);
    connect(contact.port_a,bubble.heatPort);
    connect(contact.port_b,film.port);
    connect(surface.port,film.port);
    bubble.gamma=g0+slope*(Tf-T0);
    surface.Q_flow=Tf*slope*der(bubble.area);
    heater.Q_flow=if time<10 then m0*100/Air.MM_const else 0;
    der(generation)=G*(T-Tf)^2/(T*Tf);
    assert(Tf>273.15 and Tf<373.15,"Outside film domain");
    annotation(experiment(StopTime=30,Interval=.02,Tolerance=1e-11),
      Documentation(info="<html><p>Compare G=1e-6 and 1e-3 W/K. Upper and lower strips show gas and film temperature rise, with a 0.01 m baseline and 0.04 m/K scale. Film liquid mass is fixed. No ambient losses, drainage or evaporation.</p></html>"));
  end Pulse;
end Films;
