within ;
  model Freeze
    import SI=Modelica.Units.SI;
    import HT=Modelica.Thermal.HeatTransfer;
    parameter SI.Power leak=50;
    parameter SI.MassFlowRate rate=.0001;
    constant SI.SpecificEnthalpy Lf=80*4184,Lv=540*4184;
    discrete Boolean running(start=true,fixed=true);
    SI.MassFlowRate vapour=if running then rate else 0;
    Sollab.Thermo.OpenPhaseChangeStore bath(M0=.1,c_s=2100,c_l=4200,T_m=273.15,T_min=260,T_max=350,L=Lf,H0=.1*Lf,net=-vapour,advected=-vapour*(Lf+Lv));
    HT.Sources.PrescribedHeatFlow heat;
  equation
    assert(rate>0 and leak>=0 and leak<rate*Lv,"Outside evaporative freezing");
    heat.Q_flow=if running then leak else 0;
    connect(heat.port,bath.port);
    when bath.H<=0 then
      running=false;
    end when;
  end Freeze;
