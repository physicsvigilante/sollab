within Sollab.Examples;
model WetPiston "Compare phase volumes and masses under finite thermal contact"
  import SI=Modelica.Units.SI;
  import C=Modelica.Mechanics.Translational.Components;
  import H=Modelica.Thermal.HeatTransfer.Components;
  import Strip=Sollab.Visualizers.ProcessViews.Strip;
  parameter SI.TemperatureDifference delta=25 "Initial bath temperature minus water temperature";
  parameter Real quality(unit="1")=0.1 "Initial vapour mass fraction";
  parameter SI.ThermalConductance G=5000 "Thermal contact";
  parameter SI.Temperature T0=550 "Initial saturation temperature";
  final parameter SI.Pressure ambient=Modelica.Media.Water.StandardWater.saturationPressure(min(622,max(350,T0)));
  final parameter SI.Length scaleLength=1 "Length of the total mass bar";
  Sollab.Thermo.WetSteamCylinder water(final T0=T0,final x0=quality,
    final V0=0.01,final A=0.01,final exterior=ambient);
  C.Fixed ground(s0=0);
  C.Mass piston(final m=100,s(start=0,fixed=true),v(start=0,fixed=true));
  C.SpringDamper load(final c=20000,final d=1800,final s_rel0=0);
  H.HeatCapacitor bath(final C=10000,T(start=T0+delta,fixed=true));
  H.ThermalConductor contact(final G=G);
  SI.Length liquidLength=water.liquidVolume/water.A;
  SI.Length steamLength=water.vapourVolume/water.A;
  Strip liquid(x=-0.5,y=0.14,width=0.22,span=liquidLength,value=0);
  Strip steam(x=-0.5+liquidLength,y=0.14,width=0.22,span=steamLength,value=1);
  Strip back(x=-0.53,y=0.14,width=0.25,span=0.03,value=0.5);
  Strip head(x=0.5+piston.s,y=0.14,width=0.25,span=0.03,value=0.5);
  Strip liquidMass(x=-0.5,y=-0.1,width=0.08,span=scaleLength*(1-water.x),value=0);
  Strip steamMass(x=-0.5+liquidMass.span,y=-0.1,width=0.08,span=scaleLength*water.x,value=1);
equation
  assert(G>=0 and T0+delta>0,"Invalid thermal contact");
  connect(water.flange,piston.flange_a);
  connect(piston.flange_b,load.flange_b);
  connect(ground.flange,load.flange_a);
  connect(bath.port,contact.port_a);
  connect(contact.port_b,water.port);
  annotation(experiment(StopTime=2,Interval=0.0005,Tolerance=1e-10),
    Documentation(info="<html><p>Upper section shows equivalent lengths (phase volume divided by area).
Blue is liquid, orange is vapour. The right cap tracks actual piston motion.
The lower bar represents mass on a fixed scale. The split is schematic.
Compare delta=25 and -25 K. Plot water.x, piston.s and water.p separately.</p></html>"));
end WetPiston;
