# Milestone A | Thermal and fluid experiments

Start with [the examples](../../Sollab/Examples/ThermalFluid.mo). Load this checkout's Sollab/package.mo in an isolated OpenModelica session with Modelica 4.1.0 and PlanarMechanics 1.7.0. Select Sollab.Examples.ThermalFluid followed by a name below. Use the embedded duration, interval and tolerance. The animation bindings are optional. Set animate=false before translation to remove them. Do not mix two Sollab checkouts in one compiler.

## Choosing a model

| Question | Starting point and parameters | What to read |
|---|---|---|
| How much ice melts? | IcePulse, mass in kg and power in W for 10 s | ice.H, ice.T, ice.f_liq |
| Do two bodies meet halfway? | Exchange, change G | a.T and b.T, 200 and 300 J/K |
| Does all ice melt? | Calorimetry, waterStart 313.15 or 323.15 K | 0.2 kg water and 0.1 kg ice, thermal contact only |
| Why does compression heat a gas? | Compression, push 150 or 300 N | gas.V, gas.T, gas.p and piston.v |
| Does equal level imply equal temperature? | Equalization, MSL TwoTanks with its normalized medium | level1, level2, T1, T2 |
| How does outlet loss matter? | Drainage, loss 0 or 3 | tank.level above the bottom, stop before dry-out |
| Will a wetting front overshoot? | Rise, radius, sigma, gravity, theta (rad), viscosity, pickup and density | tube.h, tube.v, tube.equilibrium, lost |
| Which direction transmits heat first? | HollowCylinder, change shared r, R, L, k or cv | Negative b-port flow is delivered power. difference is radial minus axial joules |
| Does extra insulation always help? | Insulation, b 0.018, 0.020 or 0.022 m | loss in W, steady sphere with convection only |
| Can a faster conductor initially deliver less? | Branches, use even n, common gaugeLoad in J | A and B are cumulative delivered heat. Straight and unfolded paths have lengths in normalized SI units |
| Can slower closure leave more oscillation? | Hammer, closure 0.005, 0.040 or 0.060 s, use rungekutta | dp[20] in Pa at the outlet for the default 20 right-end samples |

For new questions prefer the MSL directly. Use HeatCapacitor for lumped storage, ThermalConductor for fixed conductance, Convection for driven conductance and BodyRadiation for diffuse exchange with a specified effective area. Use Fluid.Vessels.OpenTank for open vessels. Keep existing Sollab.Thermo.PhaseChangeBody and IdealGasCylinder for an exact lumped melting plateau and an ideal gas with moving faces. Expose the relevant source, load or boundary as a parameter. Check the recorded value after each override.

## Reusable components

- [ConductionPath](../../Sollab/Thermo/ConductionPath.mo) composes MSL capacitors and conductors. Supply positive volumetric heat capacity cv in J/(m3 K), conductivity k and length L. For axial transfer supply area. For radial transfer set radial=true and supply positive innerRadius and larger outerRadius. Connect heat ports a and b at the actual surfaces. The logarithmic radial resistances and annular cell volumes preserve steady resistance and total capacity. An unconnected end is insulated. Refine n before trusting early transients.
- [CapillaryColumn](../../Sollab/Fluids/CapillaryColumn.mo) adds a variable-inertia law to native translational elements. The flange accepts an additional axial load. In the unloaded case capillary work equals the increase in kinetic and gravitational energy plus integrated dissipation. Positive entrance length regularizes initial inertia. Specify the contact angle, radius, surface tension, viscosity and pickup assumption independently. The unloaded equilibrium is not a bound on driven motion.
- [ProcessViews](../../Sollab/Visualizers/ProcessViews.mo) reads input signals without physical connectors. Strip starts at x,y. Its scalar colour coordinate goes from blue at 0 to orange at 1. clipResidual reports signed excess before colour saturation. Profile binds a uniformly spaced ordered temperature array with fixed cold and hot endpoints. Gauge uses equal zero and full marks and a dimensionless fraction. Vessel requires height above the floor. Bore requires both physical face positions. Do not substitute a mass fraction for a length.

Example of a new insulated-end rod using only public components:

~~~modelica
model HeatingRod
  parameter Integer n=24;
  Sollab.Thermo.ConductionPath rod(n=n,L=0.2,area=1e-4,
    k=400,cv=4e6,initialT=293.15);
  Modelica.Thermal.HeatTransfer.Sources.FixedTemperature bath(T=373.15);
  Sollab.Visualizers.ProcessViews.Profile view(n=n,length=0.2,width=0.02,
    cold=293.15,hot=373.15,T=rod.cell.T);
equation
  connect(bath.port,rod.a);
  annotation(experiment(StopTime=360,Interval=0.2,Tolerance=1e-9));
end HeatingRod;
~~~

## What the views mean

The vessel and bore widths are schematic. The rise tick marks static equilibrium and the width is magnified. The two cylinder rows run from inner to outer and near to far respectively, each normalized to unit display length. The branched network is unfolded with separate rows for side paths. The gauges indicate remaining latent load, clipped at zero. The sinks stay at fixed temperature after that threshold. No post-melt dynamics are inferred. Insulation shows three point temperatures, not a time-dependent field. Hammer uses MSL TLine as the normalized lossless acoustic analogue. The reservoir fixes pressure, the outlet imposes a linear velocity reduction, and the colour scale spans minus to plus rho times wave speed times initial velocity. For defaults that is +/-50 kPa. No valve mechanics, cavitation or distributed friction are represented.

## Local qualification and replay

[Qualification report](QUALIFICATION.md), [recorded metrics](metrics.json) and [live acceptance with direct parameter examples](LIVE-ACCEPTANCE.md). Local ignored results under results/integratedA/baseline contain review.mp4, sheet.png, verified.json, and one full MAT, manifest and log per successful run. Keep matching XML, initial conditions, source stamps and executables in the parent build directory. The negative logs are expected refusals.

From this directory use the pinned Windows native_toolchain paths and the sibling live-pilot and shared directories. Python requires NumPy, SciPy, OpenCV and FFmpeg on PATH. Leave assertions enabled. Use fresh alphanumeric build and run names.

~~~powershell
python -B build.py myBuild
python -B run.py myBuild myRun
python -B verify.py myBuild myRun
python -B capture.py myBuild myRun
~~~

The common batch build uses each class's experiment annotation. Native execution checks effective overrides, endpoints and ordered timestamps. The longer settling cases change only output settings via copied initialization XML. The verifier checks saved MAT and XML hashes, independent physics, event rows and packed dimensions and colours. Capture projects the existing packed XY boxes at recorded rows, holding the final frame briefly. Its timeline uses the rightmost recorded row at or before the requested time. Keep duplicate rows for verification. A shot specifies channels, units, explanatory caption and scale. No equations for the physical trajectory are in the film authoring path. The projection is scoped to these axis-aligned planar boxes. It is not an OMEdit or browser playback test.
