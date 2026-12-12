# B3 finite reservoirs

Use [draftAt](../../Sollab/Fluids/draftAt.mo) when the position comes from native mechanics or a prescribed pose. Use [equilibrium](../../Sollab/Fluids/equilibrium.mo) for quasi-static support in one liquid. Keep SubmergedBody1D for compatible fixed-inventory mechanical systems and [B2](../hydro-b2/README.md) for free heave and roll at fixed waterline.

## Authoring

One upright prism of footprint B and height H in a vessel of constant section A, with 0 < B < A. Assume no overflow, horizontal interfaces and a permeable floor. Pressure must reach the underside at contact. Exclude sealed bases, impacts, flow inertia and multiple solids. All heights are in metres above the bed.

    u = tank.V/A;
    fraction = B/A;
    draft = Sollab.Fluids.draftAt(u, fraction, H, z);
    level = u + fraction*draft;

The empty-vessel equivalent height u comes from liquid inventory alone. For two layers, evaluate draftAt first with water volume and again with combined volume. Their difference is the wet length in oil. Sum density times wet length for each fluid and multiply by g*B to get lift. Supply z from the body. A fraction of zero represents the wide-bath limit. Near unit fraction, errors in u-z are amplified by 1/(1-fraction) in partial immersion.

For a positive downward force W, density rho and positive gravitational magnitude g, use the alternative formulation below.

    D = W/(rho*g*B);
    (draft,level,zMin,zMax,deficit) = Sollab.Fluids.equilibrium(u,fraction,H,D);
    support = rho*g*B*deficit;

For D below H the clearance is unique. Use the signed margin u-(1-fraction)*D for event detection. At zero margin a body can touch with zero reaction. Interpret machine-scale residuals using the input resolution. Above H the body stays on the bed. At exact neutrality D=H every clearance between zMin and zMax is admissible. Propagate load uncertainty before choosing a branch. This calculation supplies no dynamics.

## Native examples

Load [Sollab.Examples.Reservoir](../../Sollab/Examples/Reservoir.mo) in a viewer using this checkout.

* Ballast compares external loading on the left with transfer from the vessel on the right. Hold footprint at 0.01 m2 and change dose from 0.9 to 0.7 kg. At 70 s only the right raft carries a bed reaction in the second run. Compare inside.level and outside.level, then inside.support and outside.support. Gold indicates payload location. Orange bars share a linear scale of 0.03 scene units per newton. Use these doses for the illustrated comparison. Extreme loads can extend the bars beyond the tank.
* Drain drives an MSL mass-flow source with the displaced head, then refills at constant flow. Inspect floatBody.level, floatBody.bedLoaded and floatBody.support. Default grounding, flow reversal and release occur at 129.5984, 198.3283 and 243.3283 s. Stop before overflow. OpenTank handles inventory only. Its connector pressure has no correction for the displaced volume. This experiment tests an imposed ideal flow law.

## Qualification

[Saved evidence](evidence.json) covers 36 successful cases and eight expected refusals per tolerance. The separate independent audit ran 21 successful cases over 95,208 rows and eight refusals. It checks face pressures, gravitational work, volume, support timing at altered gravity and neutral interval interiors. Its selected layer transitions align with the integration grid. Maximum force and work discrepancies were 6.4e-14 N and 1.33e-12 J. Extreme gap tests qualify algebra only. A fresh build reproduced the independent summary exactly. The existing B2 base run and audit also passed, including 10,080 poses.

Run from this directory with the pinned thermal-a environment, NumPy, SciPy and a fresh build name.

    python -B build_b3.py repeat
    python -B cases.py repeat tight 1e-11
    python -B cases.py repeat base 1e-9
    python -B audit.py repeat review

Optional browser check requires one dedicated Live Viewer 0.6 instance on port 18970 rooted at this checkout and one connected browser. It replaces the current scene. Run python -B live.py repeat after the tight run. The original check matched all 45 sampled channel values, including a warm dose change. Nine stopped frames were captured. Playback speed was outside this check.
