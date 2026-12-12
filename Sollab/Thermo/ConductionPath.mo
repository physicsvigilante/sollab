within Sollab.Thermo;
model ConductionPath "Cell-centred axial or radial heat diffusion with two surface ports"
  import SI=Modelica.Units.SI;
  import H=Modelica.Thermal.HeatTransfer;
  constant Real pi=Modelica.Constants.pi;
  parameter Integer n(min=1)=16 annotation(Evaluate=true);
  parameter Boolean radial=false "True for a cylindrical annulus" annotation(Evaluate=true);
  parameter SI.Length L=0.1 "Axial length in both geometries";
  parameter SI.Area area=1e-4 "Cross section for axial conduction only";
  parameter SI.Radius innerRadius=0.01, outerRadius=0.10 "Radial mode only";
  parameter SI.ThermalConductivity k=10;
  parameter Real cv(unit="J/(m3.K)")=1e6 "Volumetric heat capacity";
  parameter SI.Temperature initialT=293.15;
  final parameter SI.Length dx=(if radial then outerRadius-innerRadius else L)/n;
  final parameter SI.Length face[n+1]={(if radial then innerRadius else 0)+(i-1)*dx for i in 1:n+1};
  final parameter SI.Length x[n+2]={if i==1 then face[1] else if i==n+2 then face[n+1]
    else face[1]+(i-1.5)*dx for i in 1:n+2};
  final parameter SI.Volume volume[n]={if radial then pi*L*dx*(face[i+1]+face[i])
    else area*dx for i in 1:n};
  final parameter SI.ThermalResistance resistance[n+1]={if radial then
    log(x[i+1]/x[i])/(2*pi*k*L) else (x[i+1]-x[i])/(k*area) for i in 1:n+1};
  H.Interfaces.HeatPort_a a "Left or inner surface";
  H.Interfaces.HeatPort_b b "Right or outer surface";
  H.Components.HeatCapacitor cell[n](C=cv*volume,each T(start=initialT,fixed=true));
  H.Components.ThermalConductor edge[n+1](G=1 ./ resistance);
  SI.Energy stored=sum({cell[i].C*(cell[i].T-initialT) for i in 1:n});
equation
  assert(n>=1 and k>0 and cv>0 and L>0 and initialT>0 and
    (if radial then innerRadius>0 and outerRadius>innerRadius else area>0),
    "Check cell count, material properties and geometry");
  connect(a,edge[1].port_a);
  connect(edge[n+1].port_b,b);
  for i in 1:n loop
    connect(edge[i].port_b,cell[i].port);
    connect(cell[i].port,edge[i+1].port_a);
  end for;
  annotation(Documentation(info="<html>Static homogeneous solid with insulated lateral boundaries.
  Each face has a half-cell resistance to the nearest cell centre. Unconnected ports are insulated.
  Use cell.T for the profile. Refine n for transient accuracy. Radial coordinates increase outwards.</html>"));
end ConductionPath;
