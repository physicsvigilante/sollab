# Milestone A qualification record

Local worktree research/thermal-fluid-a based on 6f8e5b108134182fc7c5620154c9fabbe9f19585. Pinned OMC v1.28.0-dev.2213+gc3316fef06, MSL 4.1.0, PlanarMechanics 1.7.0. Read [the guide](README.md) for modelling boundaries and [the metrics](metrics.json) for individual results.

## Acceptance evidence

The finalA build produced 11 example binaries and four structural controls. Two executions, baseline and repeat, each passed 29 cases with 61,898 finite ordered float64 output rows including 34 equal-time repeats. These are stored rows, not 34 distinct physical events. Three additional invalid inputs stopped at the intended assertion each time. Negative pickup, liquid water initially below freezing, and coating radius below the inner radius were rejected. Zero loss, zero viscosity and zero pickup produced generic override warnings. The recorded values and corresponding limits were checked.

The two executions produced byte-identical verified.json, sheet.png and review.mp4. The review film contains 1,650 decoded frames at 30 fps across 11 shots of 10 models. Insulation is a separate steady calculation. The SHA-256 of the film is 5a52085482654be4d26444765b1500dfcec1a2c60753a88142ec41f0ac99f08a. Each run has a MAT, log and manifest in its own directory. Model and control source hashes are in finalA/sources.json. Earlier trial builds, local book crops and failure logs remain ignored and separate from these results.

The pinned OMPython environment passed all 34 existing unittest discovery tests. The default Python lacked OMPython, so the regression suite was run with the existing sollab-trial-2026-12-05 Python environment. The new scripts use the local result DLL, SciPy and the existing viewer scene packer. No change to the installed viewer was needed.

## Physical tests and independent controls

- Heat exchange follows a single exponential with effective heat capacity 120 J/K. Calorimetry conserves the water and ice energy ledger, with 94.3114% liquid at a 40 C start and complete melting at 50 C. The animated and unanimated ice enthalpies agree at the same timestamps.
- The moving piston satisfies the adiabatic invariant and total energy including atmospheric and constant-load work. The exported fill length equals V/A. The pressure law describes spatially uniform reversible gas compression.
- Communicating tanks satisfy the native normalized example's 0.5 + 0.4 exp(-4t) donor law, volume and thermal balances. Drainage with loss coefficients 0 and 3 agrees with the integrated head law within 1 micrometre over the 30 s interval. This tests the configured outlet law only.
- The capillary energy ledger includes entrance kinetic energy, gravitational potential, viscous loss and pickup. The default peak is 22.941 mm. Reversible exchange without wall losses reaches twice equilibrium. The narrow-tube rise settles to 75 mm with and without animation. Both this rise and default rise have matched no-view controls.
- The hollow cylinder (B59) reverses power ordering at 162.144 s and cumulative ordering at 269.852 s with 24 cells. At 48 cells these become 161.970 and 269.771 s against continuum references near 161.912 and 269.744 s. A changed outer radius also passes the steady resistance checks.
- The branched rod (B54) has crossover times 2.47078 and 3.62889 on the refined normalized time scale. The integral balance includes every branch. These numbers use the problem's arc approximation. Fixed-temperature receivers are appropriate only through each melt threshold.
- The spherical coating has maximum steady loss at b = 2k/h = 20 mm. Below and Above test 18 and 22 mm. Constant convection and no radiation are assumed. The radiation extension of B63 is not claimed.
- Water hammer (B61) matches a sum of reflected ramp histories at all 20 right endpoints. The 5, 40 and 60 ms closures give residual amplitudes of 50, effectively zero and 16.667 kPa. The common scale represents pressure perturbation about the operating point.
- The independent HeatingRod recipe in the guide was extracted and built as written. The final cell at 360 s reached 362.08966 K against 362.10040 K from the fixed-temperature / insulated-end sine expansion. The native scene contained 24 cells.

## Additional source checks

The local Sardana 04_wave_therm.pdf was checked against the catalogue SHA-256 before inspecting mapped question regions. These are additional applications outside the primary B54/B59/B61/B65 development cases. Source pages and crops stay local.

| Catalogue prefix and PDF page | Test and interpretation |
|---|---|
| ed65504d, 405 | IIT-JEE 2010. Of 420 J, melting 1 g needs 336 J. The remaining 84 J warms 8 g through 5 K. The forward model for 8 g gives 12.5% melted. The 42 W rate for 10 s is a chosen delivery history. |
| dd8cf8ce, 192 | Opposing tangents give a 30 degree wetting angle under the symmetric rising-meniscus interpretation. Using the printed density 667 kg/m3 gives 86.559 mm. The 60 s model reaches 86.559 mm. Viscosity and entrance length are illustrative and do not qualify a measured rise time. |
| 019417e7, 200 | JEE Advanced 2019. The uniform lower sections at 0 and 60 degrees settle to 75 and 37.5 mm, below the respective 80 and 50 mm joints for those two controls. Only these subcases were checked. The material junction, pinning and meniscus-weight correction require additional physics. |

## Review trail and scope

Independent science and visual reviews identified an inherited pipe name conflict, a discrete clipping variable, fixed vessel bounds, duplicated shell dimensions, the piston datum and calorimetry range. The implementation now uses a continuous signed clip residual, separate pipe geometry, energy-bounded height for unloaded rise, shared shell parameters, gas length from volume and an explicit liquid validity interval. The reviewers also requested clear colour limits, right-end pressure sampling and shared latent gauges.

A separate numerical reviewer read the initial successful q2/c MAT files with SciPy and confirmed row totals and native hashes. The reviewer identified missing control-source provenance and a misleading above-critical case name. Both were fixed before the finalA rebuild. The final independent reviewer accepted the corrected offline capture within the stated scope.

## Final integration qualification

The integratedA build exposes radius, sigma, gravity, theta, viscosity, pickup and density at the top level of Rise. The original six controls came from the isolated viewer trial. Density supports the non-water catalogue case. The verifier now checks the parameter bindings at the tube, including the default entrance length, against the effective top-level values.

The fresh build passed all 29 cases, three expected refusals and the 34 repository regression tests. Both the metrics file and the decoded 1,650-frame review film matched the previous baseline byte for byte. The [live acceptance](LIVE-ACCEPTANCE.md) covers the local WebGL viewer. OMEdit playback, remote connectivity and sustained performance are outside this qualification.
