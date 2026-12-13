within Sollab.Mechanics;
model WaveLine1D "Uniform lossless scalar elastic line with half-cell end masses"
  import SI = Modelica.Units.SI;
  import Tr = Modelica.Mechanics.Translational;

  parameter Integer n(min=2) = 24 "Number of equal cells" annotation(Evaluate=true);
  parameter SI.Length L "Equilibrium length";
  parameter SI.LinearDensity mu "Mass per unit length";
  parameter SI.Force K "Tension, EA or static spring stiffness times L";
  parameter SI.Position q0[n-1] = zeros(n-1) "Internal displacements from equilibrium";
  parameter SI.Velocity u0[n-1] = zeros(n-1) "Internal material velocities";

  final parameter SI.Length dx = L/n;
  final parameter SI.Velocity c = if K>0 and mu>0 then sqrt(K/mu) else 1;
  final parameter SI.TranslationalDampingConstant Z = mu*c "Continuum impedance";
  final parameter SI.Time cellTime = dx/c "Continuum transit time of one cell";
  final parameter SI.Frequency cutoff = if cellTime>0 then 1/(Modelica.Constants.pi*cellTime) else 0
    "Upper frequency of the infinite lattice passband";

  Tr.Interfaces.Flange_a a "Node 1";
  Tr.Interfaces.Flange_b b "Node n+1";
  SI.Position s[n+1] = node.s "Material displacements including ends";
  SI.Velocity v[n+1] = node.v "Material velocities";
  SI.Length extension[n] = link.s_rel "Signed difference of neighbouring displacements";
  SI.Energy E = (sum(node.m.*v.^2) + stiffness*sum(extension.^2))/2
    "Kinetic and elastic energy including this line's endpoint halves";
  SI.Power power_a = a.f*v[1] "Power entering at a";
  SI.Power power_b = b.f*v[n+1] "Power entering at b";

protected
  // Keep invalid initialization trials evaluable until the assertion reports the input.
  final parameter SI.Mass dm = if mu>0 and L>0 then mu*dx else 1;
  final parameter SI.TranslationalSpringConstant stiffness = if L>0 and K>0 then K/dx else 1;
  Tr.Components.Mass node[n+1](each final L=0,
    final m={if i==1 or i==n+1 then dm/2 else dm for i in 1:n+1});
  Tr.Components.Spring link[n](each final c=stiffness, each final s_rel0=0);

initial equation
  s[2:n] = q0;
  v[2:n] = u0;
equation
  assert(n>=2 and L>0 and K>0 and mu>0, "Invalid line data");
  connect(a,node[1].flange_a);
  connect(b,node[n+1].flange_b);
  for i in 1:n loop
    connect(node[i].flange_b,link[i].flange_a);
    connect(link[i].flange_b,node[i+1].flange_a);
  end for;

  annotation(Documentation(info="<html>
<p>Linear displacements about equilibrium. Use constant tension and small slopes
for a transverse string, or axial rigidity for a longitudinal rod. The link
difference divided by dx is respectively slope or strain. No geometric
stiffening, bending, contact, damping or transport delay is included.</p>
<p>Only the n-1 interior nodes are initialized here. For a free or force-loaded
end set displacement and velocity once in the parent. A prescribed or fixed
end supplies its own constraint. Join flanges directly and initialize the shared
motion once, including any attached point mass. Each line supplies its own
half cell. Count both ends in E, including kinetic energy at a driven end.
The energy rate equals power_a + power_b.</p>
<p>Choose n before translation. Match cellTime across joins for broadband
continuum scattering. Below cutoff the discrete impedance at frequency f
is Z sqrt(1-(f/cutoff)^2). Check convergence of phase, pulses and beats
separately. An external damper of coefficient Z matches long waves only.</p>
</html>"));
end WaveLine1D;
