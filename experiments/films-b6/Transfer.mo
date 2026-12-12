within ;
model Transfer "Metered isothermal gas transfer through the pressure maximum"
  import F=Modelica.Fluid;
  import Air=Modelica.Media.Air.SimpleAir;
  parameter Real rate(unit="kg/s")=1e-7;
  parameter Real k=1;
  parameter Real tension(unit="N/m")=.045;
  parameter Real startRadius(unit="m")=.004;
  parameter Real cutoff(unit="m")=.002;
  inner F.System system(final p_ambient=101325);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(T=300);
  F.Sources.MassFlowSource_T supply[2](redeclare each package Medium=Air,
    each T=300,each nPorts=1,each m_flow=rate);
  Sollab.Fluids.SphericalGas cell[2](each nPorts=1,each initialRadius=startRadius,
    each minimumRadius=cutoff,doubleSurface={false,true});
equation
  for i in 1:2 loop
    cell[i].gamma=tension*(1+k*log(cell[i].r/.005));
    connect(supply[i].ports[1],cell[i].ports[1]);
    connect(bath.port,cell[i].heatPort);
  end for;
end Transfer;
