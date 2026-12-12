# B2 | Free heave and roll

Use [PlanarBuoyancy](../../Sollab/Fluids/PlanarBuoyancy.mo) for a solid right circular cylinder or rectangular prism moving in a vertical plane. For an aligned translating prism with no rotation see SubmergedBody1D. For prescribed poses, [submergedMoments](../../Sollab/Fluids/submergedMoments.mo) returns displaced volume and first moments independently of any mechanics.

## Native composition

Declare an inner PlanarMechanics.PlanarWorld with constant vertical downward gravity. A 0.1 m wide prism, 0.4 m long and 0.2 m deep can use

    Sollab.Fluids.PlanarBuoyancy wet(roundBase=false,R=.05,L=.4,thickness=.2);
    // In the equation section, if the frame is at the geometric centre
    connect(wet.frame,body.frame_a);

The local y axis runs along the solid. Positive heel rotates that axis counterclockwise. R is the half width or circular radius. Specify level in world metres and rho in kg/m3. Use offset in metres from the attachment along local +y to the geometric centre. Use native FixedTranslation arms for transverse separation. Multiple loads may share a rigid body when the displaced interiors are disjoint. The author supplies consistent mass, inertia and nonoverlap.

For centre height yc above the surface, mx and my are volume integrals of world coordinate differences from that centre in m4. For positive volume V the buoyancy centre relative to the shape centre is (mx,my)/V. Leave this point undefined when dry. Force and moment use no division by V. The native world force applies rho g V upward and rho g (mx - offset sin(phi) V) about the attachment. Do not add that moment again. Gravitational potential belongs to the body. Add the water potential -rho g (my + yc V) for the energy check.

The cut function splits at end crossings, integrates along the axis exactly, and uses two Gauss nodes for rectangular strips or sixteen in the circular footprint angle per band. For grazing poses assess absolute error relative to the full body scale. The method has no guaranteed relative accuracy for tiny wet or dry slivers. The bath is unbounded with a fixed level. No drag, added mass, impact, flooding, flow, waves or finite-vessel feedback. Violent entry and inversion cases test numerical behaviour only.

## Three [examples](../../Sollab/Examples/Hydrostatics.mo)

- **Pair** compares equal-volume solids of different footprint. Ochre is the cylinder, gray-blue the rectangular prism. The gold marker is the mass centre and the blue strip starts at the projected buoyancy centre. Its length is illustrative. The world supplies gravity. There is no damping. From 0.12 rad the cylinder initially tips further and the prism returns toward upright.
- **Twin** varies half spacing a. At upright draft d=0.2 m the metacentric height is (a^2+0.05^2/3)/d - 0.1 m. The critical half spacing is 0.138443731 m. Try 0.12 and 0.16 m. At 0.13844 m the nonzero equilibrium is 0.0101639 rad. Releases of 0.01 and 0.02 rad initially accelerate in opposite directions despite identical negative upright stability. The near-critical result assumes micrometre-level dimensional control.
- **Asymmetric** joins 4 kg and 6 kg floats with centres at -0.18 and +0.18 m. Both have the same uniform density. The beam and orange point ballast displace no water. The waterplane centroid lies 0.036 m right of the midpoint. Placing the 1.5 kg ballast there aligns weight and buoyancy at upright draft 0.23 m. Set payloadX=0.036 and height=-0.043043478260869565 for equilibrium. Compare with the default eccentric release. Use raft.phi, raft.r[2], hull[1].lift, hull[2].lift and energy. The orange marker gives the attached point position. Its support is idealized. Changing shift moves the frame without moving the solid, while changing level translates the bath and initial state together.

## Compare the same assembly in Live Viewer

Use a free session. Compare the equilibrium reference with an eccentric load at the same initial draft, so only the ballast location changes. Pause at 0.5 s and inspect the two lifts separately. Positive angle is counterclockwise.

    viewer_load(className="Sollab.Examples.Hydrostatics.Asymmetric", overrides={"payloadX":0.036,"height":-0.043043478260869565}, stopTime=5, stepSize=0.002, tolerance=1e-10)
    viewer_plot(action="set", panels=[{"y":["raft.phi"]},{"y":["hull[1].lift","hull[2].lift"]}])
    viewer_plot(action="pin")
    viewer_set_params(variables={"payloadX":0.15,"height":-0.043043478260869565})
    viewer_control(play=False,time=0.5)
    viewer_plot(action="status")

Wait for each selection to be ready before pinning. Confirm distinct run IDs and the reference and current overrides. The balanced case should remain upright. The shifted load initially turns clockwise. A plotted marker at the centre of buoyancy is undefined at zero displacement.

## Qualification

[Saved numerical summary](evidence.json) covers 41 positive executions and eight expected refusals per tolerance. The pressure audit checks 10,080 poses including full turns, grazing, dry and full states, each at a finite set of depths. For the paired and twin motions it tests selected poses against pressure and checks energy over every recorded row. The asymmetric audit tests every recorded row against both polygon integrals and wetted-edge pressure, then compares trajectories against independent DOP853 integration. It changes frame and datum separately and together. At tolerance 1e-12 the worst asymmetric differences were below 5e-9 m and 5.3e-8 rad. The narrow raft required additional refinement against independent polygon clipping. Energy conservation alone did not ensure phase accuracy.

Independent reviews covered the original geometry, the asymmetric assembly and the library candidate. Review findings led to native world gravity throughout, positive explicit rectangular thickness, negative ballast rejection and tests of all three examples with gravity 10. The existing Rise regression is a focused compatibility check.

From this directory in the pinned workspace run the following with a fresh build name and assertions enabled. The native toolchain uses the adjacent thermal-a setup. Results retain source hashes, native MAT files, logs, effective overrides and numerical audits.

    python -B build_b2.py repeat
    python -B cases.py repeat base
    python -B cases.py repeat tight 1e-11
    python -B cases.py repeat fine 1e-12
    python -B cases.py repeat narrowRef 1e-13
    python -B audit.py repeat base
    python -B audit.py repeat tight
    python -B audit.py repeat fine
    python -B compare.py repeat
    python -B asym_check.py repeat

For optional browser acceptance start a dedicated Live Viewer 0.6 instance on 18970 using this checkout and one connected browser. Use a private viewer cache. Running the command below replaces its active experiment. It verifies the checkout, run identities, model delivery and 36 recorded values including a warm update. Inspect the four saved snapshots for geometry.

    python -B live.py repeat live
