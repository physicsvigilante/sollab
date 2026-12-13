# B7 | Molecular effusion

[One-way rate function](../../Sollab/Fluids/molecularFlux.mo) · [Native examples](../../Sollab/Examples/Effusion.mo) · [Regression values](release.json)

## Choosing the model

Use this law for a locally equilibrated ideal gas at rest facing a sparse array of thin independent molecular pores. The membrane thickness must be small relative to each pore diameter, and the diameter small relative to the local mean free path. Bulk equilibration must be fast on the exchange timescale. The default 1e-8 m² is total open area. A single hole of that area would be about 113 micrometres in diameter and would violate the intended regime for the example gas.

    (j,e) = Sollab.Fluids.molecularFlux(c,T,area,molarMass,theta);

Supply the species concentration in mol/m³, absolute temperature in K, area in m² and molar mass in kg/mol. The optional final argument defaults to zero. It specifies the minimum **total** translational kinetic energy per mole divided by R, in kelvin. A planar potential step selecting normal kinetic energy requires a different law. Use the same threshold and area in both directions for passive exchange.

With x = theta/T the one-way rate is A c sqrt(R T/(2 pi M)) (1+x) exp(-x). The power is j R T (1+x+1/(1+x)). These are the first two integrated moments of the incident flux spectrum proportional to energy times a Boltzmann factor. At zero cutoff, molecules crossing carry 2RT per mole on average. Internal excitation is excluded. For each species subtract the opposing molar rates and opposing powers separately. Net molar rate alone cannot determine energy transfer. The function accepts zero donor concentration at specified positive T. A finite empty receiver has no defined temperature and is outside both examples.

## Try the experiments

**Sollab.Examples.Effusion.Pair** uses helium initially at 1200 K on the left and 300 K on the right. The upper strips indicate chamber temperatures. Below them the first row shows molar flows (1 m per 10 µmol/s), and the second shows power (1 m per 0.15 W). Orange extends rightward from zero and blue leftward. The chamber lengths scale with volume. Pin the default, then set ratio=0.375. Plot Jn and Je separately and inspect sigma in W/K.

- At ratio=0.5 the initial molar rates cancel. Energy still travels right at 47.133 mW.
- At 0.375 molecules move left overall while 31.422 mW travels right.
- Return to 0.5 and try theta=1109.0355 K. Blocking a band with net leftward energy transport increases the initial rightward power. The optimal cutoff depends on the initial state and the objective.

**Sollab.Examples.Effusion.Mixture** starts with equal pressure and temperature in two 10 cm³ cells. The left cell is 80% helium, the right 20%, with argon making up the rest. Bars below each cell show helium and argon inventories on the same scale (1 m per 10 µmol). The gold marker moves toward the warmer cell. Its displacement is 0.02 m/K times deltaT = right temperature minus left. The grey tick marks zero. Plot deltaT with its own axis. Pin theta=0 and try theta=900 K.

The helium-rich cell first cools because it loses more fast molecules. With the bath disconnected, the initial temperature ordering reverses at about 4.845 s or 36.293 s respectively. A short observation can miss the reversal. Try fraction=0.2 to swap sides, 0.5 for equilibrium, or bathG=0.002 W/K to suppress temperature differences. Sgen includes the entropy change of the 300 K bath. For the unfiltered insulated case the reversal follows from the balance for each cell. The time derivative of 3 ln(T/T0) − ln(N/N0) has the sign of the other temperature minus the local temperature. The expression returns to zero at equilibrium, so a nonzero difference must take both signs.

## Boundary and energy accounting

Two native MSL mass sources per species and cell preserve gross inflow and outflow. Each ClosedVolume holds a monatomic ideal gas. In Mixture the partial pressures add and both gases occupy the entire geometric cell, sharing temperature through heat ports. The medium transport constants are unused placeholders. The ideal gas enthalpy datum is zero at 0 K. Each correction supplies the desired inward kinetic power minus the inward bulk enthalpy flow. Corrections cancel across cells. They are bookkeeping terms, excluded from the physical bath heat q. The test-only Shifted changes the enthalpy reference to 298.15 K and translates the resulting stored energies back before comparison.

Use top-level controls only. The examples require positive inventories and 50–2500 K gas, with a cutoff between 0 and 3600 K. Guards are necessary conditions. They do not guarantee applicability at extreme ratios, tiny inventories, or very large cutoffs where exponential tails can underflow. Color saturates outside 200–1300 K for Pair and 200–400 K for Mixture. The marker stops at -50 and +50 K. offScale reports the excess magnitude in K. Plot deltaT for the full signed result. Extreme vessel and rate ratios can exceed the framing. No wall dynamics, pore collisions, transition flow, moving boundaries, or molecular trajectories are represented.

## Qualification

Use the pinned OpenModelica 1.28 dev 2213 profile with Modelica 4.1.0, PlanarMechanics 1.7.0, Python 3.10, NumPy and SciPy. From this directory use a new build label in place of fresh. Each run directory must be new.

    python -B build_b7.py fresh
    foreach ($level in 'base','tight') {
        $tol = if ($level -eq 'base') {'1e-11'} else {'1e-12'}
        foreach ($suite in 'pair','mixture','datum','guards') {
            python -B "$suite.py" fresh "$suite$level" $tol
            if ($LASTEXITCODE) {throw $suite}
        }
    }
    python -B transient.py fresh low 1e-11
    python -B transient.py fresh high 1e-12
    python -B visual.py fresh packets 1e-11

The optional binary scene check requires the sibling workspace live-pilot and shared modules. For exact archived results use python -B replay.py final. Raw results and the browser records are outside Git. Replay checks file digests and saved controls. Fresh solver runs are judged by scientific tolerances.

The two tolerance levels each cover 14 pure-gas cases, 8 mixture cases, 4 reference-energy runs and 18 initialization refusals and two transient refusals. The independent reduced ODEs use incomplete gamma moments and DOP853. Across these runs maximum temperature discrepancy was below 2.64e-7 K, species or total amount drift below 5.54e-15 mol, and entropy discrepancy below 2.26e-13 J/K. The small-area override warning is checked against the effective MAT parameter. Separate browser checks matched all 130 sampled values including both reversal brackets and retained the pinned runs. The evidence concerns idealized models, without experimental calibration.

## Independent controls

Run the independent suite against the same binaries and a new pair of output folders.

    python -B independent.py fresh qa 1e-11
    python -B independent.py fresh qb 1e-12

For the preserved build run `python -B replay_audit.py final`. This recomputes [the independent checks](audit.py) from 36,100 stored rows and compares both runs with [the recorded values](release-audit.json). Exact replay assumes the captured Python numerical environment.

Seven velocity-space quadratures cover the unfiltered law, zero concentration, mass scaling, small cutoffs and the tail through theta/T = 20. Five spectral integrations bracket the predicted power maximum for the initial Pair state. At theta = 400 ln(16) K the filter boosts initial net power by 14.88% and reduces entropy production by 25%. Three mixture cases check a first-law integral, label exchange and the temperature reversal. The 900 K filter amplifies the sampled peak by 2.82 times and delays reversal by a factor of 7.49. These comparisons apply to the stated initial conditions.


## Release checks

The reusable API is one-way. Callers own bilateral symmetry, incoming and outgoing energy accounting, and any reservoir or bath. The protected example helpers assume monatomic gases and use no transport-property correlations. The Shifted control defines its own helium datum. Runtime temperature guards are checked at solver evaluations, with no exact cutoff-time claim.

Starting both vessels at 50.1 or 2499 K with concentration ratio 2 crosses the lower or upper bound respectively and triggers a native assertion. With fraction 0.99 or 0.01 and theta 900 K, the marker saturates in opposite directions while offScale reaches 9.204 K. Six packed scenes passed. Original two-build evidence is preserved separately in the B7Qualified archive and in evidence.json and independent.json. Use the release records for the current sources.
