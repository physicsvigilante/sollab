// Contract adapted from physicsvigilante/sim_fl (commit b07f4768eb56194b086c213ea1940ff851c485d0):
//   - Flange & prism dynamics contract: experiments/simfl_core/SimFL.mo (DynamicSubmergedPrism, L239-270)
//   - Effective-field contract e = (-a_x, -g - a_z): experiments/quantity_buoyancy/PlanarTether.mo
//     and AcceleratingHydrostatics.mo.
// Source repository has no LICENSE file; contract reused under Sollab's BSD-3-Clause license
// with the copyright holder's permission (2026-12-03). See docs/REUSE-AND-ATTRIBUTION.md.
within Sollab.Fluids;
model SubmergedBody1D "1-D hydrostatic prism aligned with effective vertical (clamped draft, refusal latches, no drag/added mass/sloshing/rotation)"
  import SI = Modelica.Units.SI;

  // Scope and omissions:
  // - Cross-section A is normal to the EFFECTIVE vertical (prism axis aligned with -e_eff).
  //   A partially immersed upright prism in a horizontally accelerating tank is NOT covered;
  //   the verified horizontal-acceleration (a_x != 0) benchmark is fully submerged.
  // - Omitted physics: added mass, free-surface sloshing, viscous/form drag, tank-fluid
  //   kinetic energy, body rotation/tilting, and wetting/rewetting laws.
  // - guardFloor and guardEmergence are fail-closed domain refusals, not unilateral contact laws.

  parameter SI.Area A "Prism cross-sectional area normal to the effective vertical";
  parameter SI.Length h "Body height";
  parameter SI.Mass m "Body mass";
  parameter SI.Density rho_f = 1000.0 "Fluid density";
  parameter SI.Acceleration g = 9.81 "Gravitational acceleration";
  parameter SI.Acceleration a_x = 0.0 "Container horizontal acceleration (+right)";
  parameter SI.Acceleration a_z = 0.0 "Container vertical acceleration (+up)";
  parameter SI.Position floorZ = 0.0 "Container floor elevation along effective vertical";
  parameter SI.Position surfaceZ0 = 1.0 "Unperturbed liquid level (dry elevation if A_tank > 0)";
  parameter SI.Area A_tank = 0.0 "Container area (0 = wide reservoir; > A = finite prismatic tank)";
  parameter Boolean guardFloor = true "Refuse floor penetration (floorClearance < 0)" annotation(Evaluate = true);
  parameter Boolean guardEmergence = true "Refuse full emergence (d_raw < 0)" annotation(Evaluate = true);
  final parameter Real lambda = if A_tank > 0.0 then 1.0 - A / A_tank else 1.0 "Free-surface coupling factor";
  final parameter SI.Acceleration e_eff[2] = {-a_x, -g - a_z} "Effective field (-a_x, -g - a_z)";
  final parameter SI.Acceleration g_eff = sqrt(e_eff[1]^2 + e_eff[2]^2) "Effective gravity magnitude";
  final parameter SI.Angle surfaceTilt = atan2(a_x, g + a_z) "Free-surface tilt angle";

  Modelica.Mechanics.Translational.Interfaces.Flange_a bottom;
  Modelica.Mechanics.Translational.Interfaces.Flange_b top;

  SI.Position z(stateSelect = StateSelect.prefer) "Bottom face elevation along effective vertical";
  SI.Velocity v(stateSelect = StateSelect.prefer) "Velocity along effective vertical";
  SI.Acceleration a "Acceleration along effective vertical";
  SI.Length floorClearance "Clearance above container floor (bottom.s - floorZ)";
  SI.Length d_raw "Unclamped immersion depth";
  SI.Length draft "Clamped immersion depth in [0, h]";
  SI.Position surfaceZ "Actual free-surface elevation";
  SI.Volume displacedVolume "Displaced fluid volume A * draft";
  SI.Force buoyancy "Upward buoyant force along effective vertical";
  discrete Boolean refusedFloor(start = false, fixed = true);
  discrete Boolean refusedEmergence(start = false, fixed = true);
equation
  assert(A > 0 and h > 0 and m > 0 and rho_f > 0 and g > 0 and g + a_z > 0
    and A_tank >= 0.0 and (A_tank <= 0.0 or A_tank > A) and surfaceZ0 > floorZ,
    "Invalid SubmergedBody1D parameters");
  bottom.s = z;
  top.s = z + h;
  der(z) = v;
  der(v) = a;
  floorClearance = z - floorZ;
  d_raw = (surfaceZ0 - z) / lambda;
  draft = min(h, max(0.0, d_raw));
  surfaceZ = surfaceZ0 + (if A_tank > 0.0 then (A / A_tank) * draft else 0.0);
  displacedVolume = A * draft;
  buoyancy = rho_f * g_eff * displacedVolume;
  m * a = bottom.f + top.f + buoyancy - m * g_eff;
  when floorClearance < -1e-9 then
    refusedFloor = true;
  end when;
  when d_raw < -1e-9 then
    refusedEmergence = true;
  end when;
  assert(not guardFloor or (floorClearance >= -1e-9 and not refusedFloor),
    "SubmergedBody1D contacted or penetrated container floor");
  assert(not guardEmergence or (d_raw >= -1e-9 and not refusedEmergence),
    "SubmergedBody1D emerged completely above the liquid free surface");
end SubmergedBody1D;
