within ;
package Controls
  model NoView extends Sollab.Examples.ThermalFluid.Calorimetry(animate=false);
    annotation(experiment(StopTime=900,Interval=0.5,Tolerance=1e-9));
  end NoView;
  model NoRiseView extends Sollab.Examples.ThermalFluid.Rise(animate=false);
    annotation(experiment(StopTime=0.4,Interval=0.0002,Tolerance=1e-9));
  end NoRiseView;
  model FineCylinder extends Sollab.Examples.ThermalFluid.HollowCylinder(n=48,animate=false);
    annotation(experiment(StopTime=1500,Interval=1,Tolerance=1e-9));
  end FineCylinder;
  model FineBranches extends Sollab.Examples.ThermalFluid.Branches(n=16,animate=false);
    annotation(experiment(StopTime=10,Interval=0.005,Tolerance=1e-9));
  end FineBranches;
end Controls;
