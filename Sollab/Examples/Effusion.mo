within Sollab.Examples;
package Effusion "Molecular exchange through sparse thin pores"
  import F=Modelica.Fluid;
  import H=Modelica.Thermal.HeatTransfer;
  import Views=Sollab.Visualizers.ProcessViews;
  import SI=Modelica.Units.SI;
  constant SI.Length meter=1;
  constant SI.AmountOfSubstance inventory=1e-5;
  constant SI.Volume volume=1e-5;
  constant SI.Area pores=1e-8 "Sum over thin independent pores, each much smaller than mean free path";
  constant SI.Temperature bathT=300;
  constant Real R(unit="J/(mol.K)")=Modelica.Constants.R;
  constant SI.MolarMass M=Modelica.Media.IdealGases.SingleGases.He.fluidConstants[1].molarMass;
  // Transport properties are unused by the ideal ports. Only the monatomic caloric law enters.
protected
  package Gas
    extends Modelica.Media.Interfaces.PartialSimpleIdealGasMedium(
      mediumName="MonatomicHe",cp_const=2.5*R/M,R_gas=R/M,MM_const=M,
      eta_const=2e-5,lambda_const=.15,T_min=50,T_max=2500,T0=0,
      fluidConstants={Modelica.Media.Interfaces.Types.Basic.FluidConstants(
        iupacName="helium",casRegistryNumber="7440-59-7",chemicalFormula="He",
        structureFormula="He",molarMass=M)});
  end Gas;
  constant SI.MolarMass Ma=Modelica.Media.IdealGases.SingleGases.Ar.fluidConstants[1].molarMass;
  package Argon
    extends Modelica.Media.Interfaces.PartialSimpleIdealGasMedium(
      mediumName="MonatomicAr",cp_const=2.5*R/Ma,R_gas=R/Ma,MM_const=Ma,
      eta_const=2e-5,lambda_const=.15,T_min=50,T_max=2500,T0=0,
      fluidConstants={Modelica.Media.Interfaces.Types.Basic.FluidConstants(
        iupacName="argon",casRegistryNumber="7440-37-1",chemicalFormula="Ar",
        structureFormula="Ar",molarMass=Ma)});
  end Argon;

  model Species "One partial pressure in a shared rigid cell"
    replaceable package Medium=Gas constrainedby Modelica.Media.Interfaces.PartialSimpleIdealGasMedium;
    parameter Real fraction(unit="1");
    input Real outRate(unit="mol/s"),inRate(unit="mol/s");
    input SI.Temperature otherT;
    H.Interfaces.HeatPort_a port;
    F.Vessels.ClosedVolume tank(redeclare package Medium=Medium,V=volume,nPorts=2,
      use_portsData=false,use_HeatTransfer=true,p_start=R*bathT*fraction*inventory/volume,T_start=bathT);
    F.Sources.MassFlowSource_T sink(redeclare package Medium=Medium,nPorts=1,use_m_flow_in=true);
    F.Sources.MassFlowSource_T inlet(redeclare package Medium=Medium,nPorts=1,use_T_in=true,use_m_flow_in=true);
    SI.AmountOfSubstance amount=tank.m/Medium.MM_const;
  equation
    assert(noEvent(outRate>=0 and inRate>=0),"Invalid gross rate");
    connect(tank.heatPort,port);
    connect(tank.ports[1],sink.ports[1]);
    connect(tank.ports[2],inlet.ports[1]);
    sink.m_flow_in=-outRate*Medium.MM_const;
    inlet.m_flow_in=inRate*Medium.MM_const;
    inlet.T_in=otherT;
  end Species;
public
  model Pair "Helium exchange with independent molar and energy currents"
    parameter SI.Temperature hot=1200 "Left initial temperature";
    parameter SI.Temperature cold=300 "Right initial temperature";
    parameter Real ratio(unit="1")=.5 "Initial left/right molar density ratio";
    parameter Real scaleV(unit="1")=1 "Left/right volume ratio";
    parameter SI.TemperatureDifference theta=0 "Symmetric total kinetic energy cutoff divided by R";
    parameter SI.Area area=pores "Total over independent thin pores with Kn >> 1";
    constant Real rateScale(unit="mol/s")=1e-5;
    constant SI.Power powerScale=.15;
    final parameter SI.Volume V[2]={(if scaleV>0 then scaleV else 1)*volume,volume};
    final parameter SI.Temperature Ti[2]={if hot>=50 and hot<=2500 then hot else bathT,if cold>=50 and cold<=2500 then cold else bathT};
    final parameter Real ci[2](each unit="mol/m3")={if ratio>0 then ratio else 1,1}*(inventory/volume);
    inner F.System system(energyDynamics=F.Types.Dynamics.FixedInitial,massDynamics=F.Types.Dynamics.FixedInitial);
    F.Vessels.ClosedVolume cell[2](redeclare each package Medium=Gas,V=V,
      each use_portsData=false,each nPorts=2,each use_HeatTransfer=true,
      T_start=Ti,p_start=R*ci.*Ti);
    F.Sources.MassFlowSource_T source[2](redeclare each package Medium=Gas,
      each nPorts=1,each use_T_in=true,each use_m_flow_in=true);
    F.Sources.MassFlowSource_T sink[2](redeclare each package Medium=Gas,each nPorts=1,each use_m_flow_in=true);
    H.Sources.PrescribedHeatFlow correction[2](each final alpha=0) "Stream enthalpy adjustment only, no external heating";
    Real n[2](each unit="mol"),T[2](each unit="K"),j[2](each unit="mol/s"),e[2](each unit="W");
    Real Jn(unit="mol/s") "Positive left to right",Je(unit="W") "Positive left to right",sigma(unit="W/K"),Sgen(nominal=1e-4,start=0,fixed=true,unit="J/K");
    constant SI.Temperature colorMin=200;
    constant SI.TemperatureDifference colorRange=1100;
    Views.Strip vessel[2](x={-.14-1.26*V[1]/volume,.14},span={1.26*V[1]/volume,1.26},each y=.3,
      each width=.32,value=(T-fill(colorMin,2))/colorRange);
    Views.Strip number[2](x={0,-meter*j[2]/rateScale},each y=-.12,span=meter*j/rateScale,each width=.08,value={1,0});
    Views.Strip power[2](x={0,-meter*e[2]/powerScale},each y=-.33,span=meter*e/powerScale,each width=.08,value={1,0});
  equation
    assert(hot>=50 and cold>=50 and hot<=2500 and cold<=2500,"Invalid starting temperature");
    assert(theta>=0 and theta<=3600 and area>0 and ratio>0 and scaleV>0,"Invalid aperture or inventory");
    // A port pair per cell retains both gross currents even when Jn vanishes.
    for i in 1:2 loop
      connect(cell[i].ports[1],source[i].ports[1]);
      connect(correction[i].port,cell[i].heatPort);
      n[i]=cell[i].m/M;
      T[i]=cell[i].medium.T;
      assert(noEvent(T[i]>=50 and T[i]<=2500),"Invalid transient gas temperature");
      (j[i],e[i])=Sollab.Fluids.molecularFlux(n[i]/V[i],T[i],area,M,theta);
      connect(cell[i].ports[2],sink[i].ports[1]);
      sink[i].m_flow_in=-M*j[i];
      source[i].T_in=T[3-i];
      source[i].m_flow_in=M*j[3-i];
      correction[i].Q_flow=(2*i-3)*(Je-2.5*R*(T[1]*j[1]-T[2]*j[2]));
    end for;
    Jn=j[1]-j[2];
    Je=e[1]-e[2];
    sigma=Je*(1/T[2]-1/T[1])+R*Jn*(log(n[1]*V[2]/(n[2]*V[1]))-1.5*log(T[1]/T[2]));
    der(Sgen)=sigma;
    annotation(Documentation(info="<html><p>The upper bars below the chambers encode gross molar rates, the lower bars encode kinetic power. Compare ratio=0.5 with 0.375. Each thermal correction replaces advected enthalpy with kinetic energy. The corrections cancel across both cells.</p></html>"),
      experiment(StopTime=30,Interval=.02,Tolerance=1e-11));
  end Pair;
  model Mixture "Temperature reversal during helium and argon exchange"
    parameter Real fraction(unit="1")=.8 "Initial helium mole fraction on the left";
    parameter SI.TemperatureDifference theta=0 "Symmetric total kinetic energy cutoff divided by R";
    parameter SI.ThermalConductance bathG=0 "Conductance from each cell to the common 300 K bath";
    inner F.System system(energyDynamics=F.Types.Dynamics.DynamicFreeInitial,
      massDynamics=F.Types.Dynamics.FixedInitial);
    final parameter Real f(unit="1")=if fraction>0 and fraction<1 then fraction else .5;
    // Dalton partial pressures share a temperature, never a fluid connection.
    Species he[2](fraction={f,1-f},outRate=j[:,1],inRate={j[2,1],j[1,1]},otherT={T[2],T[1]});
    Species arg[2](redeclare each package Medium=Argon,fraction={1-f,f},
      outRate=j[:,2],inRate={j[2,2],j[1,2]},otherT={T[2],T[1]});
    H.Sources.PrescribedHeatFlow correction[2](each final alpha=0) "Kinetic power minus stream enthalpy";
    SI.AmountOfSubstance n[2,2] "Cell then species (helium, argon)";
    SI.Energy U[2];
    SI.Temperature T[2](each start=bathT,each fixed=true);
    SI.TemperatureDifference deltaT=T[2]-T[1] "Positive when right side is hotter";
    SI.Pressure p[2];
    Real j[2,2](each unit="mol/s"),current[2](each unit="mol/s") "Net per species, positive left to right";
    SI.Power e[2,2],power "Net kinetic power left to right";
    SI.HeatFlowRate q[2] "Physical heat into each cell";
    Real sigma(unit="W/K") "Combined gas and bath entropy production rate";
    SI.Entropy Sgen(nominal=1e-4,start=0,fixed=true);
    SI.Energy heat[2](each nominal=.01,each start=0,each fixed=true) "Integrated heat into each gas";
    H.Sources.FixedTemperature bath(T=bathT);
    H.Components.ThermalConductor film[2](each G=bathG);
    constant SI.Temperature colorMin=200;
    constant SI.TemperatureDifference colorRange=200;
    constant SI.TemperatureDifference fullScale=50;
    Sollab.Visualizers.BoxView baseline(x=0,y=-.65,length=2,height=.012,depth=.01,color={130,145,160});
    Sollab.Visualizers.BoxView zeroMark(x=0,y=-.65,length=.012,height=.2,depth=.015,color={200,210,220});
    SI.TemperatureDifference offScale=noEvent(max(0,abs(deltaT)-fullScale)) "Read deltaT directly if marker saturates";
    Sollab.Visualizers.BoxView marker(x=meter*noEvent(max(-1,min(1,deltaT/fullScale))),y=-.55,length=.055,height=.09,
      depth=.04,color={255,192,60});
    Views.Strip vessel[2](x={-.14-1.26,.14},span={1.26,1.26},each y=.3,
      each width=.32,value=(T-fill(colorMin,2))/colorRange);
    Views.Strip helium[2](x={-1.4,.14},each y=-.15,span=n[:,1]*meter/inventory,each width=.08,each value=.9);
    Views.Strip argon[2](x={-1.4,.14},each y=-.35,span=n[:,2]*meter/inventory,each width=.08,each value=.1);
  equation
    assert(fraction>0 and fraction<1 and theta>=0 and theta<=3600 and bathG>=0,"Invalid mixture");
    for i in 1:2 loop
      connect(bath.port,film[i].port_a);
      connect(film[i].port_b,he[i].port);
      connect(he[i].port,arg[i].port);
      connect(he[i].port,correction[i].port);
      T[i]=he[i].port.T;
      assert(noEvent(T[i]>=50 and T[i]<=2500),"Invalid transient gas temperature");
      n[i,:]={he[i].amount,arg[i].amount};
      U[i]=he[i].tank.U+arg[i].tank.U;
      p[i]=he[i].tank.medium.p+arg[i].tank.medium.p;
      q[i]=-film[i].port_b.Q_flow;
      der(heat[i])=q[i];
      (j[i,1],e[i,1])=Sollab.Fluids.molecularFlux(n[i,1]/volume,T[i],pores,M,theta);
      (j[i,2],e[i,2])=Sollab.Fluids.molecularFlux(n[i,2]/volume,T[i],pores,Ma,theta);
      correction[i].Q_flow=(2*i-3)*(power-2.5*R*(T[1]*sum(j[1,:])-T[2]*sum(j[2,:])));
    end for;
    for k in 1:2 loop
      current[k]=j[1,k]-j[2,k];
    end for;
    power=sum(e[1,:])-sum(e[2,:]);
    sigma=power*(1/T[2]-1/T[1])+R*sum(current[k]*(log(n[1,k]/n[2,k])-1.5*log(T[1]/T[2])) for k in 1:2)
      +sum(q[i]*(1/T[i]-1/bathT) for i in 1:2);
    der(Sgen)=sigma;
    annotation(Documentation(info="<html><p>Equal initial pressures and temperatures, opposite compositions. Each gas occupies the entire cell volume. Compare theta=0 and 900 K. The gold marker moves toward the warmer side, with 50 K from centre to each end. It saturates there. Plot deltaT and check offScale. The two rows encode helium and argon inventories. Sgen includes the external bath.</p></html>"),
      experiment(StopTime=60,Interval=.02,Tolerance=1e-11));
  end Mixture;
end Effusion;
